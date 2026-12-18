/* Definitions: IBSI reference manual, grey level co-occurrence features (LFYI). */
#include "radc/glcm.h"
#include "directions.h"
#include "error.h"
#include "slice_mean.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define N_FEATURES (sizeof(radc_glcm) / sizeof(double))
_Static_assert(sizeof(radc_glcm) == 25 * sizeof(double), "radc_glcm has padding");

/* Adds the co-occurrences along direction d and its opposite; returns their number. */
static double accumulate(const int *volume, const size_t dim[3], const int d[3],
                         size_t z_from, size_t z_to, size_t ng, double *count)
{
    double added = 0.0;
    size_t index = z_from * dim[0] * dim[1];
    for (size_t z = z_from; z < z_to; z++)
        for (size_t y = 0; y < dim[1]; y++)
            for (size_t x = 0; x < dim[0]; x++, index++) {
                /* Unsigned wrap-around makes a step below 0 fail the bound test. */
                size_t xn = x + (size_t)d[0];
                size_t yn = y + (size_t)d[1];
                size_t zn = z + (size_t)d[2];
                if (volume[index] == 0 || xn >= dim[0] || yn >= dim[1] || zn >= dim[2])
                    continue;
                int other = volume[(zn * dim[1] + yn) * dim[0] + xn];
                if (other == 0)
                    continue;
                size_t i = (size_t)volume[index] - 1, j = (size_t)other - 1;
                count[i * ng + j] += 1.0;
                count[j * ng + i] += 1.0;
                added += 2.0;
            }
    return added;
}

static double plogp(double p)
{
    return p > 0.0 ? -p * log2(p) : 0.0;
}

/*
 * Features of one symmetric count matrix with sum 'total' > 0. 'work' has 4 * ng
 * elements. Grey levels are i = a + 1 and j = b + 1.
 */
static void features(const double *count, size_t ng, double total, double *work,
                     radc_glcm *f)
{
    double *px = work;        /* marginal probability */
    double *pd = work + ng;   /* p_{i-j,k}, k = |i - j| */
    double *ps = pd + ng;     /* p_{i+j,k}, at index a + b = k - 2 */
    memset(work, 0, 4 * ng * sizeof *work);
    memset(f, 0, sizeof *f);

    for (size_t a = 0; a < ng; a++)
        for (size_t b = 0; b < ng; b++) {
            double p = count[a * ng + b] / total;
            if (p == 0.0)
                continue;
            double i = (double)a + 1, j = (double)b + 1;
            px[a] += p;
            pd[a > b ? a - b : b - a] += p;
            ps[a + b] += p;
            f->joint_maximum = fmax(f->joint_maximum, p);
            f->joint_entropy += plogp(p);
            f->angular_second_moment += p * p;
            f->autocorrelation += i * j * p;
        }

    double mu = 0.0, hx = 0.0;
    for (size_t a = 0; a < ng; a++) {
        mu += ((double)a + 1) * px[a];
        hx += plogp(px[a]);
    }
    f->joint_average = mu;

    double variance = 0.0; /* of the marginal distribution */
    for (size_t a = 0; a < ng; a++) {
        double d = (double)a + 1 - mu;
        variance += d * d * px[a];
    }
    f->joint_variance = variance;

    double covariance = 0.0;
    for (size_t a = 0; a < ng; a++)
        for (size_t b = 0; b < ng; b++)
            covariance += ((double)a + 1 - mu) * ((double)b + 1 - mu) *
                          (count[a * ng + b] / total);
    f->correlation = variance > 0.0 ? covariance / variance : NAN;

    for (size_t k = 0; k < ng; k++) {
        double p = pd[k], d = (double)k, n = (double)ng;
        f->difference_average += d * p;
        f->difference_entropy += plogp(p);
        f->contrast += d * d * p;
        f->inverse_difference += p / (1.0 + d);
        f->normalised_inverse_difference += p / (1.0 + d / n);
        f->inverse_difference_moment += p / (1.0 + d * d);
        f->normalised_inverse_difference_moment += p / (1.0 + (d / n) * (d / n));
        if (k > 0)
            f->inverse_variance += p / (d * d);
    }
    f->dissimilarity = f->difference_average;
    for (size_t k = 0; k < ng; k++) {
        double d = (double)k - f->difference_average;
        f->difference_variance += d * d * pd[k];
    }

    for (size_t s = 0; s + 1 < 2 * ng; s++) {
        f->sum_average += ((double)s + 2) * ps[s];
        f->sum_entropy += plogp(ps[s]);
    }
    for (size_t s = 0; s + 1 < 2 * ng; s++) {
        double k = (double)s + 2, p = ps[s];
        double d = k - f->sum_average;
        double c = k - 2.0 * mu;
        f->sum_variance += d * d * p;
        f->cluster_tendency += c * c * p;
        f->cluster_shade += c * c * c * p;
        f->cluster_prominence += c * c * c * c * p;
    }

    /* For a symmetric matrix HXY1 and HXY2 both equal 2 HX. */
    double hxy = f->joint_entropy;
    f->information_correlation_1 = hx > 0.0 ? (hxy - 2.0 * hx) / hx : NAN;
    f->information_correlation_2 = sqrt(fmax(0.0, 1.0 - exp(-2.0 * (2.0 * hx - hxy))));
}

int radc_glcm_compute_counted(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                      int max_levels, radc_glcm_method method, radc_glcm *out,
    radc_glcm *left_out,
                      char *err, size_t errlen)
{
    if (ng < 1)
        return radc_fail(err, errlen, "glcm: invalid number of grey levels %d", ng);
    if (ng > max_levels)
        return radc_fail(err, errlen, "glcm: %d grey levels, the limit is %d",
                         ng, max_levels);
    size_t voxels = nx * ny * nz;
    for (size_t i = 0; i < voxels; i++)
        if (volume[i] < 0 || volume[i] > ng)
            return radc_fail(err, errlen, "glcm: grey level %d outside 0..%d", volume[i], ng);

    size_t n = (size_t)ng;
    double *work = n <= SIZE_MAX / sizeof(double) / n
        ? malloc(4 * n * sizeof *work) : NULL;
    const size_t dim[3] = {nx, ny, nz};
    /* A matrix is filled per group of directions and slices, then its features are
       taken. Splitting by direction, by slice, both or neither gives the methods. */
    int in_plane = method != RADC_GLCM_3D_AVERAGED && method != RADC_GLCM_3D_MERGED;
    int split_directions = method == RADC_GLCM_3D_AVERAGED ||
                           method == RADC_GLCM_2D_AVERAGED ||
                           method == RADC_GLCM_25D_DIRECTION_MERGED;
    int split_slices = method == RADC_GLCM_2D_AVERAGED ||
                       method == RADC_GLCM_2D_SLICE_MERGED;
    size_t directions = in_plane ? 4 : 13;
    size_t direction_groups = split_directions ? directions : 1;
    size_t slice_groups = split_slices ? nz : 1;
    radc_mean mean;
    memset(&mean, 0, sizeof mean);
    if (left_out)
        memset(left_out, 0, sizeof *left_out);

    if (!work)
        return radc_fail(err, errlen, "glcm: out of memory for %d grey levels", ng);
    for (size_t slices = 0; slices < slice_groups; slices++)
        for (size_t group = 0; group < direction_groups; group++) {
            /* One matrix per group, freed before the next one. */
            double *count = calloc(n * n, sizeof *count);
            if (!count) {
                free(work);
                return radc_fail(err, errlen, "glcm: out of memory for %d grey levels", ng);
            }
            double total = 0.0;
            for (size_t k = split_directions ? group : 0;
                 k < (split_directions ? group + 1 : directions); k++)
                total += accumulate(volume, dim,
                                    radc_directions[in_plane ? radc_plane_directions[k]
                                                             : (int)k],
                                    split_slices ? slices : 0,
                                    split_slices ? slices + 1 : nz, n, count);
            /* A group without any pair has no matrix and is left out of the mean. */
            if (total > 0.0) {
                radc_glcm one;
                double v[N_FEATURES];
                features(count, n, total, work, &one);
                memcpy(v, &one, sizeof v);
                radc_mean_add(&mean, N_FEATURES, v);
            }
            free(count);
        }
    free(work);

    /* With no matrix at all, every mean is NaN and nothing was left out. */
    double result[N_FEATURES], skipped[N_FEATURES];
    radc_mean_finish(&mean, N_FEATURES, result, skipped);
    memcpy(out, result, sizeof result);
    if (left_out)
        memcpy(left_out, skipped, sizeof skipped);
    return 0;
}

int radc_glcm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                      int max_levels, radc_glcm_method method, radc_glcm *out,
                      char *err, size_t errlen)
{
    return radc_glcm_compute_counted(volume, nx, ny, nz, ng, max_levels, method, out, NULL,
                                     err, errlen);
}
