/* Definitions: IBSI reference manual, grey level size zone features (9SAK). */
#include "radc/glszm.h"
#include "error.h"
#include "zones.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(radc_glszm) == RADC_ZONE_FEATURES * sizeof(double),
               "radc_glszm has padding");

int radc_glszm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_glszm *out, char *err, size_t errlen)
{
    if (ng < 1)
        return radc_fail(err, errlen, "glszm: invalid number of grey levels %d", ng);
    if (ng > max_levels)
        return radc_fail(err, errlen, "glszm: %d grey levels, the limit is %d",
                         ng, max_levels);
    size_t voxels = nx * ny * nz;
    size_t nv = 0;
    for (size_t i = 0; i < voxels; i++) {
        if (volume[i] < 0 || volume[i] > ng)
            return radc_fail(err, errlen, "glszm: grey level %d outside 0..%d",
                             volume[i], ng);
        nv += volume[i] != 0;
    }
    if (voxels > SIZE_MAX / sizeof(radc_zone))
        return radc_fail(err, errlen, "glszm: image is too large");

    /* There are at most nv zones, and a zone has at most nv voxels. */
    const size_t dim[3] = {nx, ny, nz};
    int *open = malloc(voxels * sizeof *open);
    size_t *stack = malloc((nv + 1) * sizeof *stack);
    radc_zone *zones = malloc((nv + 1) * sizeof *zones);
    double v[RADC_ZONE_FEATURES];
    int status = -1;

    if (open && stack && zones) {
        memcpy(open, volume, voxels * sizeof *open);
        size_t ns = 0;
        for (size_t i = 0; i < voxels; i++) {
            if (open[i] == 0)
                continue;
            zones[ns].level = open[i];
            zones[ns].j = radc_fill_zone(open, dim, i, stack, NULL, NULL);
            ns++;
        }
        status = radc_zone_features(zones, ns, nv, ng, v);
    }

    free(open);
    free(stack);
    free(zones);
    if (status != 0)
        return radc_fail(err, errlen, "glszm: out of memory");
    memcpy(out, v, sizeof v);
    return 0;
}
