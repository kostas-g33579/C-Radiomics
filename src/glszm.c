/* Definitions: IBSI reference manual, grey level size zone features (9SAK). */
#include "radc/glszm.h"
#include "error.h"
#include "slice_mean.h"
#include "zones.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(radc_glszm) == RADC_ZONE_FEATURES * sizeof(double),
               "radc_glszm has padding");

/* The features of one matrix of all zones of the nv ROI voxels of 'volume'. */
static int one_matrix(const int *volume, const size_t dim[3], size_t nv, int ng,
                      int in_plane, double *v)
{
    size_t voxels = dim[0] * dim[1] * dim[2];
    /* There are at most nv zones, and a zone has at most nv voxels. */
    int *open = malloc(voxels * sizeof *open);
    size_t *stack = malloc((nv + 1) * sizeof *stack);
    radc_zone *zones = malloc((nv + 1) * sizeof *zones);
    int status = -1;

    if (open && stack && zones) {
        memcpy(open, volume, voxels * sizeof *open);
        size_t ns = 0;
        for (size_t i = 0; i < voxels; i++) {
            if (open[i] == 0)
                continue;
            zones[ns].level = open[i];
            zones[ns].j = radc_fill_zone(open, dim, in_plane, i, stack, NULL, NULL);
            ns++;
        }
        status = radc_zone_features(zones, ns, nv, ng, v);
    }

    free(open);
    free(stack);
    free(zones);
    return status;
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

int radc_glszm_compute_by(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                          int max_levels, radc_slices slices, radc_glszm *out,
    radc_glszm *left_out,
                          char *err, size_t errlen)
{
    if (ng < 1)
        return radc_fail(err, errlen, "glszm: invalid number of grey levels %d", ng);
    if (ng > max_levels)
        return radc_fail(err, errlen, "glszm: %d grey levels, the limit is %d",
                         ng, max_levels);
    size_t voxels = nx * ny * nz;
    for (size_t i = 0; i < voxels; i++)
        if (volume[i] < 0 || volume[i] > ng)
            return radc_fail(err, errlen, "glszm: grey level %d outside 0..%d",
                             volume[i], ng);
    if (voxels > SIZE_MAX / sizeof(radc_zone))
        return radc_fail(err, errlen, "glszm: image is too large");

    double skipped[RADC_ZONE_FEATURES] = {0};
    if (left_out)
        memset(left_out, 0, sizeof *left_out);
    job j = {volume, {nx, ny, nz}, ng};
    double v[RADC_ZONE_FEATURES];
    int status = slices == RADC_SLICES_AVERAGED
        ? radc_slice_mean(nz, RADC_ZONE_FEATURES, one_slice, &j, v, skipped)
        : one_matrix(volume, j.dim, roi_voxels(volume, voxels), ng,
                     slices == RADC_SLICES_MERGED, v);
    if (status != 0)
        return radc_fail(err, errlen, "glszm: out of memory");
    memcpy(out, v, sizeof v);
    if (left_out)
        memcpy(left_out, skipped, sizeof skipped);
    return 0;
}

int radc_glszm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_glszm *out, char *err, size_t errlen)
{
    return radc_glszm_compute_by(volume, nx, ny, nz, ng, max_levels, RADC_VOLUME, out,
                                 NULL, err, errlen);
}
