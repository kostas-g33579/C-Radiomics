/* Definitions: IBSI reference manual, NGTDM features (IPET). */
#include "radc/ngtdm.h"
#include "error.h"
#include "slice_mean.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define MAX_COARSENESS 1e6

/*
 * Adds |i - mean of the neighbours in the ROI| to s[i - 1] and counts the voxel in
 * n[i - 1]. Voxels without a neighbour in the ROI are left out.
 */
static void accumulate(const int *volume, const size_t dim[3], int in_plane, size_t *n,
                       double *s)
{
    size_t reach = in_plane ? 0 : 1;
    size_t index = 0;
    for (size_t z = 0; z < dim[2]; z++)
        for (size_t y = 0; y < dim[1]; y++)
            for (size_t x = 0; x < dim[0]; x++, index++) {
                int level = volume[index];
                if (level == 0)
                    continue;
                int64_t sum = 0, w = 0;
                for (size_t zn = z >= reach ? z - reach : 0; zn <= z + reach && zn < dim[2]; zn++)
                    for (size_t yn = y ? y - 1 : 0; yn <= y + 1 && yn < dim[1]; yn++)
                        for (size_t xn = x ? x - 1 : 0; xn <= x + 1 && xn < dim[0]; xn++) {
                            size_t other = (zn * dim[1] + yn) * dim[0] + xn;
                            if (other == index || volume[other] == 0)
                                continue;
                            sum += volume[other];
                            w++;
                        }
                if (w == 0)
                    continue;
                /* |i * W - sum| / W is exact up to the one division. */
                s[level - 1] += (double)llabs(level * w - sum) / (double)w;
                n[level - 1]++;
            }
}

/*
 * Features from the ngp levels present: level[k], its voxel count n[k] > 0 and its
 * summed difference s[k]. nvc is the sum of n.
 */
static void features(const double *level, const double *n, const double *s, size_t ngp,
                     double nvc, radc_ngtdm *f)
{
    double sum_s = 0.0, sum_ps = 0.0;
    for (size_t a = 0; a < ngp; a++) {
        sum_s += s[a];
        sum_ps += n[a] / nvc * s[a];
    }

    double range = 0.0, busy = 0.0, complexity = 0.0, strength = 0.0;
    for (size_t a = 0; a < ngp; a++) {
        double i = level[a], p = n[a] / nvc;
        for (size_t b = 0; b < ngp; b++) {
            double j = level[b], q = n[b] / nvc;
            range += p * q * (i - j) * (i - j);
            /* i * n is an integer, so a zero denominator is found exactly. */
            busy += fabs(i * n[a] - j * n[b]) / nvc;
            complexity += fabs(i - j) * (p * s[a] + q * s[b]) / (p + q);
            strength += (p + q) * (i - j) * (i - j);
        }
    }

    double g = (double)ngp;
    f->coarseness = sum_ps > 0.0 ? fmin(1.0 / sum_ps, MAX_COARSENESS) : MAX_COARSENESS;
    f->contrast = ngp > 1 ? range / (g * (g - 1)) * (sum_s / nvc) : 0.0;
    f->busyness = ngp > 1 ? (busy > 0.0 ? sum_ps / busy : NAN) : 0.0;
    f->complexity = complexity / nvc;
    f->strength = sum_s > 0.0 ? strength / sum_s : 0.0;
}

/*
 * The features of one matrix over 'volume'. Returns 0, 1 if no voxel has a neighbour
 * (all NaN), or -1 if out of memory.
 */
static int one_matrix(const int *volume, const size_t dim[3], int ng, int in_plane,
                      radc_ngtdm *out)
{
    size_t *n = calloc((size_t)ng, sizeof *n);
    double *s = calloc((size_t)ng, sizeof *s);
    /* The levels present, packed: value, count and difference sum. */
    double *present = malloc(3 * (size_t)ng * sizeof *present);
    if (!n || !s || !present) {
        free(n);
        free(s);
        free(present);
        return -1;
    }

    accumulate(volume, dim, in_plane, n, s);

    double *level = present, *count = present + ng, *diff = present + 2 * (size_t)ng;
    size_t ngp = 0;
    double nvc = 0.0;
    for (int i = 0; i < ng; i++) {
        if (n[i] == 0)
            continue;
        level[ngp] = i + 1;
        count[ngp] = (double)n[i];
        diff[ngp] = s[i];
        nvc += count[ngp];
        ngp++;
    }
    if (ngp == 0)
        out->coarseness = out->contrast = out->busyness = out->complexity =
            out->strength = NAN;
    else
        features(level, count, diff, ngp, nvc, out);

    free(n);
    free(s);
    free(present);
    return ngp == 0;
}

typedef struct {
    const int *volume;
    size_t dim[3];
    int ng;
} job;

#define N_FEATURES (sizeof(radc_ngtdm) / sizeof(double))
_Static_assert(sizeof(radc_ngtdm) == 5 * sizeof(double), "radc_ngtdm has padding");

static int one_slice(size_t z, void *context, double *v)
{
    const job *j = context;
    size_t area = j->dim[0] * j->dim[1];
    const size_t dim[3] = {j->dim[0], j->dim[1], 1};
    radc_ngtdm one;
    int status = one_matrix(j->volume + z * area, dim, j->ng, 1, &one);
    if (status == 0)
        memcpy(v, &one, sizeof one);
    return status;
}

int radc_ngtdm_compute_by(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                          int max_levels, radc_slices slices, radc_ngtdm *out,
    radc_ngtdm *left_out,
                          char *err, size_t errlen)
{
    if (ng < 1)
        return radc_fail(err, errlen, "ngtdm: invalid number of grey levels %d", ng);
    if (ng > max_levels)
        return radc_fail(err, errlen, "ngtdm: %d grey levels, the limit is %d",
                         ng, max_levels);
    size_t voxels = nx * ny * nz;
    for (size_t i = 0; i < voxels; i++)
        if (volume[i] < 0 || volume[i] > ng)
            return radc_fail(err, errlen, "ngtdm: grey level %d outside 0..%d",
                             volume[i], ng);

    double skipped[N_FEATURES] = {0};
    if (left_out)
        memset(left_out, 0, sizeof *left_out);
    job j = {volume, {nx, ny, nz}, ng};
    int status;
    if (slices == RADC_SLICES_AVERAGED) {
        double v[N_FEATURES];
        status = radc_slice_mean(nz, N_FEATURES, one_slice, &j, v, skipped);
        if (status == 0)
            memcpy(out, v, sizeof v);
    } else {
        status = one_matrix(volume, j.dim, ng, slices == RADC_SLICES_MERGED, out) < 0 ? -1 : 0;
    }
    if (status != 0)
        return radc_fail(err, errlen, "ngtdm: out of memory");
    if (left_out)
        memcpy(left_out, skipped, sizeof skipped);
    return 0;
}

int radc_ngtdm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_ngtdm *out, char *err, size_t errlen)
{
    return radc_ngtdm_compute_by(volume, nx, ny, nz, ng, max_levels, RADC_VOLUME, out,
                                 NULL, err, errlen);
}
