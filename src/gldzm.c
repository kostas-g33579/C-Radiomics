/* Definitions: IBSI reference manual, grey level distance zone features (VMDZ). */
#include "radc/gldzm.h"
#include "error.h"
#include "slice_mean.h"
#include "zones.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(radc_gldzm) == RADC_ZONE_FEATURES * sizeof(double),
               "radc_gldzm has padding");

/*
 * Distance of every morphological mask voxel to the ROI edge: 1 if a face
 * neighbour is outside the mask or the image, then growing by 6-connected steps.
 * A breadth-first search gives the same map as the manual's repeated erosion.
 * In plane, only the 4 neighbours within the slice count (2D and 2.5D).
 * 'queue' has one entry per voxel.
 */
static void distance_map(const int *morph, const size_t dim[3], int in_plane,
                         size_t *dist, size_t *queue)
{
    int axes = in_plane ? 2 : 3;
    const size_t step[3] = {1, dim[0], dim[0] * dim[1]};
    size_t voxels = step[2] * dim[2];
    size_t head = 0, tail = 0;

    for (size_t i = 0; i < voxels; i++) {
        dist[i] = 0;
        if (morph[i] == 0)
            continue;
        for (int a = 0; a < axes; a++) {
            size_t c = i / step[a] % dim[a];
            if (c == 0 || c == dim[a] - 1 || morph[i - step[a]] == 0 ||
                morph[i + step[a]] == 0) {
                dist[i] = 1;
                queue[tail++] = i;
                break;
            }
        }
    }
    while (head < tail) {
        size_t i = queue[head++];
        for (int a = 0; a < axes; a++) {
            size_t c = i / step[a] % dim[a];
            for (int up = 0; up < 2; up++) {
                if (up ? c + 1 >= dim[a] : c == 0)
                    continue;
                size_t other = up ? i + step[a] : i - step[a];
                if (morph[other] != 0 && dist[other] == 0) {
                    dist[other] = dist[i] + 1;
                    queue[tail++] = other;
                }
            }
        }
    }
}

/* The features of one matrix of all zones of the nv ROI voxels of 'volume'. */
static int one_matrix(const int *volume, const int *morph, const size_t dim[3], size_t nv,
                      int ng, int in_plane, double *v)
{
    size_t voxels = dim[0] * dim[1] * dim[2];
    int *open = malloc((voxels + 1) * sizeof *open);
    size_t *dist = malloc((voxels + 1) * sizeof *dist);
    size_t *work = malloc((voxels + 1) * sizeof *work); /* queue, then fill stack */
    radc_zone *zones = malloc((nv + 1) * sizeof *zones);
    int status = -1;

    if (open && dist && work && zones) {
        distance_map(morph, dim, in_plane, dist, work);
        memcpy(open, volume, voxels * sizeof *open);
        size_t ns = 0;
        for (size_t i = 0; i < voxels; i++) {
            if (open[i] == 0)
                continue;
            zones[ns].level = open[i];
            radc_fill_zone(open, dim, in_plane, i, work, dist, &zones[ns].j);
            ns++;
        }
        status = radc_zone_features(zones, ns, nv, ng, v);
    }

    free(open);
    free(dist);
    free(work);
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
    const int *volume, *morph;
    size_t dim[3];
    int ng;
} job;

static int one_slice(size_t z, void *context, double *v)
{
    const job *j = context;
    size_t area = j->dim[0] * j->dim[1];
    const size_t dim[3] = {j->dim[0], j->dim[1], 1};
    size_t nv = roi_voxels(j->volume + z * area, area);
    return nv ? one_matrix(j->volume + z * area, j->morph + z * area, dim, nv, j->ng, 1, v)
              : 1;
}

int radc_gldzm_compute_by(const int *volume, const int *morph, size_t nx, size_t ny,
                          size_t nz, int ng, int max_levels, radc_slices slices,
                          radc_gldzm *out,
    radc_gldzm *left_out, char *err, size_t errlen)
{
    if (ng < 1)
        return radc_fail(err, errlen, "gldzm: invalid number of grey levels %d", ng);
    if (ng > max_levels)
        return radc_fail(err, errlen, "gldzm: %d grey levels, the limit is %d",
                         ng, max_levels);
    size_t voxels = nx * ny * nz;
    for (size_t i = 0; i < voxels; i++) {
        if (volume[i] < 0 || volume[i] > ng)
            return radc_fail(err, errlen, "gldzm: grey level %d outside 0..%d",
                             volume[i], ng);
        if (volume[i] != 0 && morph[i] == 0)
            return radc_fail(err, errlen,
                             "gldzm: the morphological mask does not cover the ROI");
    }
    if (voxels > SIZE_MAX / sizeof(radc_zone))
        return radc_fail(err, errlen, "gldzm: image is too large");

    double skipped[RADC_ZONE_FEATURES] = {0};
    if (left_out)
        memset(left_out, 0, sizeof *left_out);
    job j = {volume, morph, {nx, ny, nz}, ng};
    double v[RADC_ZONE_FEATURES];
    int status = slices == RADC_SLICES_AVERAGED
        ? radc_slice_mean(nz, RADC_ZONE_FEATURES, one_slice, &j, v, skipped)
        : one_matrix(volume, morph, j.dim, roi_voxels(volume, voxels), ng,
                     slices == RADC_SLICES_MERGED, v);
    if (status != 0)
        return radc_fail(err, errlen, "gldzm: out of memory");
    memcpy(out, v, sizeof v);
    if (left_out)
        memcpy(left_out, skipped, sizeof skipped);
    return 0;
}

int radc_gldzm_compute(const int *volume, const int *morph, size_t nx, size_t ny,
                       size_t nz, int ng, int max_levels, radc_gldzm *out,
                       char *err, size_t errlen)
{
    return radc_gldzm_compute_by(volume, morph, nx, ny, nz, ng, max_levels, RADC_VOLUME,
                                 out, NULL, err, errlen);
}
