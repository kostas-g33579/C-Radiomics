/* Definitions: IBSI reference manual, grey level run length features (TP0I). */
#include "radc/glrlm.h"
#include "directions.h"
#include "error.h"
#include "slice_mean.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define N_FEATURES (sizeof(radc_glrlm) / sizeof(double))
_Static_assert(sizeof(radc_glrlm) == 16 * sizeof(double), "radc_glrlm has padding");

/* Grey level at (x, y, z), 0 outside the grid; unsigned wrap covers steps below 0. */
static int level_at(const int *volume, const size_t dim[3], size_t x, size_t y, size_t z)
{
    if (x >= dim[0] || y >= dim[1] || z >= dim[2])
        return 0;
    return volume[(z * dim[1] + y) * dim[0] + x];
}

/* Adds the runs along direction d to count[(level - 1) * nr + length - 1]. */
static void accumulate(const int *volume, const size_t dim[3], const int d[3],
                       size_t z_from, size_t z_to, size_t nr, double *count)
{
    size_t dx = (size_t)d[0], dy = (size_t)d[1], dz = (size_t)d[2];
    for (size_t z = z_from; z < z_to; z++)
        for (size_t y = 0; y < dim[1]; y++)
            for (size_t x = 0; x < dim[0]; x++) {
                int level = level_at(volume, dim, x, y, z);
                /* A run starts where the previous voxel does not continue it. */
                if (level == 0 || level_at(volume, dim, x - dx, y - dy, z - dz) == level)
                    continue;
                size_t length = 1;
                while (level_at(volume, dim, x + length * dx, y + length * dy,
                                z + length * dz) == level)
                    length++;
                count[(size_t)(level - 1) * nr + length - 1] += 1.0;
            }
}

static void set_all_nan(radc_glrlm *f)
{
    double v[N_FEATURES];
    for (size_t k = 0; k < N_FEATURES; k++)
        v[k] = NAN;
    memcpy(f, v, sizeof v);
}

/*
 * Features of one run count matrix. 'nv' is the number of ROI voxels behind it,
 * summed over the merged directions. 'work' has ng + nr elements.
 */
static void features(const double *count, size_t ng, size_t nr, double nv,
                     double *work, radc_glrlm *f)
{
    double *by_level = work;       /* r_i. */
    double *by_length = work + ng; /* r_.j */
    memset(work, 0, (ng + nr) * sizeof *work);
    memset(f, 0, sizeof *f);

    double ns = 0.0, mu_i = 0.0, mu_j = 0.0;
    for (size_t a = 0; a < ng; a++)
        for (size_t b = 0; b < nr; b++) {
            double r = count[a * nr + b];
            if (r == 0.0)
                continue;
            double i = (double)a + 1, j = (double)b + 1;
            by_level[a] += r;
            by_length[b] += r;
            ns += r;
            mu_i += i * r;
            mu_j += j * r;
            f->short_run_low_grey_level_emphasis += r / (i * i * j * j);
            f->short_run_high_grey_level_emphasis += r * i * i / (j * j);
            f->long_run_low_grey_level_emphasis += r * j * j / (i * i);
            f->long_run_high_grey_level_emphasis += r * i * i * j * j;
        }
    if (ns == 0.0) {
        set_all_nan(f);
        return;
    }
    mu_i /= ns;
    mu_j /= ns;

    for (size_t a = 0; a < ng; a++) {
        double r = by_level[a], i = (double)a + 1;
        f->low_grey_level_run_emphasis += r / (i * i);
        f->high_grey_level_run_emphasis += r * i * i;
        f->grey_level_non_uniformity += r * r;
    }
    for (size_t b = 0; b < nr; b++) {
        double r = by_length[b], j = (double)b + 1;
        f->short_runs_emphasis += r / (j * j);
        f->long_runs_emphasis += r * j * j;
        f->run_length_non_uniformity += r * r;
    }
    for (size_t a = 0; a < ng; a++)
        for (size_t b = 0; b < nr; b++) {
            if (count[a * nr + b] == 0.0)
                continue;
            double p = count[a * nr + b] / ns;
            double di = (double)a + 1 - mu_i, dj = (double)b + 1 - mu_j;
            f->grey_level_variance += di * di * p;
            f->run_length_variance += dj * dj * p;
            f->run_entropy -= p * log2(p);
        }

    f->short_runs_emphasis /= ns;
    f->long_runs_emphasis /= ns;
    f->low_grey_level_run_emphasis /= ns;
    f->high_grey_level_run_emphasis /= ns;
    f->short_run_low_grey_level_emphasis /= ns;
    f->short_run_high_grey_level_emphasis /= ns;
    f->long_run_low_grey_level_emphasis /= ns;
    f->long_run_high_grey_level_emphasis /= ns;
    f->grey_level_non_uniformity /= ns;
    f->run_length_non_uniformity /= ns;
    f->normalised_grey_level_non_uniformity = f->grey_level_non_uniformity / ns;
    f->normalised_run_length_non_uniformity = f->run_length_non_uniformity / ns;
    f->run_percentage = ns / nv;
}

int radc_glrlm_compute_counted(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_glrlm_method method, radc_glrlm *out,
    radc_glrlm *left_out,
                       char *err, size_t errlen)
{
    if (ng < 1)
        return radc_fail(err, errlen, "glrlm: invalid number of grey levels %d", ng);
    if (ng > max_levels)
        return radc_fail(err, errlen, "glrlm: %d grey levels, the limit is %d",
                         ng, max_levels);
    size_t voxels = nx * ny * nz;
    for (size_t i = 0; i < voxels; i++) {
        if (volume[i] < 0 || volume[i] > ng)
            return radc_fail(err, errlen, "glrlm: grey level %d outside 0..%d",
                             volume[i], ng);
    }

    /* No run is longer than the largest image dimension. */
    const size_t dim[3] = {nx, ny, nz};
    size_t n = (size_t)ng;
    size_t nr = nx > ny ? nx : ny;
    nr = nz > nr ? nz : nr;
    if (nr == 0 || n > SIZE_MAX / sizeof(double) / nr)
        return radc_fail(err, errlen, "glrlm: image size is not supported");
    double *count = calloc(n * nr, sizeof *count);
    double *work = malloc((n + nr) * sizeof *work);
    if (!count || !work) {
        free(count);
        free(work);
        return radc_fail(err, errlen, "glrlm: out of memory for %d grey levels", ng);
    }

    /* A matrix is filled per group of directions and slices, then its features are
       taken. Splitting by direction, by slice, both or neither gives the methods. */
    int in_plane = method != RADC_GLRLM_3D_AVERAGED && method != RADC_GLRLM_3D_MERGED;
    int split_directions = method == RADC_GLRLM_3D_AVERAGED ||
                           method == RADC_GLRLM_2D_AVERAGED ||
                           method == RADC_GLRLM_25D_DIRECTION_MERGED;
    int split_slices = method == RADC_GLRLM_2D_AVERAGED ||
                       method == RADC_GLRLM_2D_SLICE_MERGED;
    size_t directions = in_plane ? 4 : 13;
    size_t direction_groups = split_directions ? directions : 1;
    size_t slice_groups = split_slices ? nz : 1;
    radc_mean mean;
    memset(&mean, 0, sizeof mean);
    if (left_out)
        memset(left_out, 0, sizeof *left_out);

    for (size_t slices = 0; slices < slice_groups; slices++) {
        size_t z_from = split_slices ? slices : 0, z_to = split_slices ? slices + 1 : nz;
        double in_group = 0.0; /* ROI voxels of these slices */
        for (size_t i = z_from * nx * ny; i < z_to * nx * ny; i++)
            in_group += volume[i] != 0;
        if (in_group == 0.0)
            continue;
        for (size_t group = 0; group < direction_groups; group++) {
            size_t first = split_directions ? group : 0;
            size_t end = split_directions ? group + 1 : directions;
            memset(count, 0, n * nr * sizeof *count);
            for (size_t k = first; k < end; k++)
                accumulate(volume, dim,
                           radc_directions[in_plane ? radc_plane_directions[k] : (int)k],
                           z_from, z_to, nr, count);
            radc_glrlm one;
            double v[N_FEATURES];
            /* Merging directions adds their voxel counts too (N_v). */
            features(count, n, nr, (double)(end - first) * in_group, work, &one);
            memcpy(v, &one, sizeof v);
            radc_mean_add(&mean, N_FEATURES, v);
        }
    }
    /* With no matrix at all, every mean is NaN and nothing was left out. */
    double result[N_FEATURES], skipped[N_FEATURES];
    radc_mean_finish(&mean, N_FEATURES, result, skipped);
    memcpy(out, result, sizeof result);
    if (left_out)
        memcpy(left_out, skipped, sizeof skipped);

    free(count);
    free(work);
    return 0;
}

int radc_glrlm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_glrlm_method method, radc_glrlm *out,
                       char *err, size_t errlen)
{
    return radc_glrlm_compute_counted(volume, nx, ny, nz, ng, max_levels, method, out, NULL,
                                      err, errlen);
}
