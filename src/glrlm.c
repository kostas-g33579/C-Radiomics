/* Definitions: IBSI reference manual, grey level run length features (TP0I). */
#include "radc/glrlm.h"
#include "directions.h"
#include "error.h"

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
                       size_t nr, double *count)
{
    size_t dx = (size_t)d[0], dy = (size_t)d[1], dz = (size_t)d[2];
    for (size_t z = 0; z < dim[2]; z++)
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

int radc_glrlm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_glrlm_method method, radc_glrlm *out,
                       char *err, size_t errlen)
{
    if (ng < 1)
        return radc_fail(err, errlen, "glrlm: invalid number of grey levels %d", ng);
    if (ng > max_levels)
        return radc_fail(err, errlen, "glrlm: %d grey levels, the limit is %d",
                         ng, max_levels);
    size_t voxels = nx * ny * nz;
    double nv = 0.0;
    for (size_t i = 0; i < voxels; i++) {
        if (volume[i] < 0 || volume[i] > ng)
            return radc_fail(err, errlen, "glrlm: grey level %d outside 0..%d",
                             volume[i], ng);
        nv += volume[i] != 0;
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

    /* With a non-empty ROI every direction has runs, so all 13 take part. */
    if (method == RADC_GLRLM_3D_MERGED) {
        for (int m = 0; m < 13; m++)
            accumulate(volume, dim, radc_directions[m], nr, count);
        features(count, n, nr, 13.0 * nv, work, out);
    } else {
        double sum[N_FEATURES] = {0};
        for (int m = 0; m < 13; m++) {
            radc_glrlm one;
            double v[N_FEATURES];
            memset(count, 0, n * nr * sizeof *count);
            accumulate(volume, dim, radc_directions[m], nr, count);
            features(count, n, nr, nv, work, &one);
            memcpy(v, &one, sizeof v);
            for (size_t k = 0; k < N_FEATURES; k++)
                sum[k] += v[k];
        }
        for (size_t k = 0; k < N_FEATURES; k++)
            sum[k] /= 13.0;
        memcpy(out, sum, sizeof sum);
    }

    free(count);
    free(work);
    return 0;
}
