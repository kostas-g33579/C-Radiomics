/*
 * Definitions: IBSI reference manual, NGLDM features (REK0). All but the energy
 * have the GLSZM form, with the dependence count as the second index.
 */
#include "radc/ngldm.h"
#include "error.h"
#include "slice_mean.h"
#include "zones.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(radc_ngldm) == (RADC_ZONE_FEATURES + 1) * sizeof(double),
               "radc_ngldm has padding");

/* 1 (the voxel itself) plus the ROI neighbours with the same grey level. */
static size_t dependence(const int *volume, const size_t dim[3], int in_plane, size_t x,
                         size_t y, size_t z)
{
    size_t reach = in_plane ? 0 : 1;
    int level = volume[(z * dim[1] + y) * dim[0] + x];
    size_t count = 0;
    for (size_t zn = z >= reach ? z - reach : 0; zn <= z + reach && zn < dim[2]; zn++)
        for (size_t yn = y ? y - 1 : 0; yn <= y + 1 && yn < dim[1]; yn++)
            for (size_t xn = x ? x - 1 : 0; xn <= x + 1 && xn < dim[0]; xn++)
                count += volume[(zn * dim[1] + yn) * dim[0] + xn] == level;
    return count;
}

#define N_FEATURES (RADC_ZONE_FEATURES + 1)

/* The features of one matrix over the nv ROI voxels of 'volume'. */
static int one_matrix(const int *volume, const size_t dim[3], size_t nv, int ng,
                      int in_plane, double *v)
{
    /* One (grey level, dependence) entry per ROI voxel. */
    radc_zone *entries = malloc((nv + 1) * sizeof *entries);
    if (!entries)
        return -1;

    size_t ns = 0, index = 0;
    for (size_t z = 0; z < dim[2]; z++)
        for (size_t y = 0; y < dim[1]; y++)
            for (size_t x = 0; x < dim[0]; x++, index++) {
                if (volume[index] == 0)
                    continue;
                entries[ns].level = volume[index];
                entries[ns].j = dependence(volume, dim, in_plane, x, y, z);
                ns++;
            }

    if (radc_zone_features(entries, ns, nv, ng, v) != 0) {
        free(entries);
        return -1;
    }

    /* The entries are now sorted: each run of equal ones is one s_ij. */
    double energy = 0.0;
    size_t count = 0;
    for (size_t k = 0; k < ns; k++) {
        count++;
        if (k + 1 == ns || entries[k].level != entries[k + 1].level ||
            entries[k].j != entries[k + 1].j) {
            double p = (double)count / (double)ns;
            energy += p * p;
            count = 0;
        }
    }
    v[RADC_ZONE_FEATURES] = ns ? energy : NAN;
    free(entries);
    return 0;
}

static size_t roi_voxels(const int *volume, size_t n)
{
    size_t nv = 0;
    for (size_t i = 0; i < n; i++)
        nv += volume[i] != 0;
    return nv;
}

typedef struct {
    const int *volume;
    size_t dim[3];
    int ng;
} job;

static int one_slice(size_t z, void *context, double *v)
{
    const job *j = context;
    size_t area = j->dim[0] * j->dim[1];
    const size_t dim[3] = {j->dim[0], j->dim[1], 1};
    size_t nv = roi_voxels(j->volume + z * area, area);
    return nv ? one_matrix(j->volume + z * area, dim, nv, j->ng, 1, v) : 1;
}

int radc_ngldm_compute_by(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                          int max_levels, radc_slices slices, radc_ngldm *out,
    radc_ngldm *left_out,
                          char *err, size_t errlen)
{
    if (ng < 1)
        return radc_fail(err, errlen, "ngldm: invalid number of grey levels %d", ng);
    if (ng > max_levels)
        return radc_fail(err, errlen, "ngldm: %d grey levels, the limit is %d",
                         ng, max_levels);
    size_t voxels = nx * ny * nz;
    for (size_t i = 0; i < voxels; i++)
        if (volume[i] < 0 || volume[i] > ng)
            return radc_fail(err, errlen, "ngldm: grey level %d outside 0..%d",
                             volume[i], ng);
    if (voxels > SIZE_MAX / sizeof(radc_zone))
        return radc_fail(err, errlen, "ngldm: image is too large");

    double skipped[N_FEATURES] = {0};
    if (left_out)
        memset(left_out, 0, sizeof *left_out);
    job j = {volume, {nx, ny, nz}, ng};
    double v[N_FEATURES];
    int status = slices == RADC_SLICES_AVERAGED
        ? radc_slice_mean(nz, N_FEATURES, one_slice, &j, v, skipped)
        : one_matrix(volume, j.dim, roi_voxels(volume, voxels), ng,
                     slices == RADC_SLICES_MERGED, v);
    if (status != 0)
        return radc_fail(err, errlen, "ngldm: out of memory");
    memcpy(out, v, sizeof v);
    if (left_out)
        memcpy(left_out, skipped, sizeof skipped);
    return 0;
}

int radc_ngldm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_ngldm *out, char *err, size_t errlen)
{
    return radc_ngldm_compute_by(volume, nx, ny, nz, ng, max_levels, RADC_VOLUME, out,
                                 NULL, err, errlen);
}
