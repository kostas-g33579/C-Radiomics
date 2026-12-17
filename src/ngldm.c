/*
 * Definitions: IBSI reference manual, NGLDM features (REK0). All but the energy
 * have the GLSZM form, with the dependence count as the second index.
 */
#include "radc/ngldm.h"
#include "error.h"
#include "zones.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

_Static_assert(sizeof(radc_ngldm) == (RADC_ZONE_FEATURES + 1) * sizeof(double),
               "radc_ngldm has padding");

/* 1 (the voxel itself) plus the ROI neighbours with the same grey level. */
static size_t dependence(const int *volume, const size_t dim[3], size_t x, size_t y,
                         size_t z)
{
    int level = volume[(z * dim[1] + y) * dim[0] + x];
    size_t count = 0;
    for (size_t zn = z ? z - 1 : 0; zn <= z + 1 && zn < dim[2]; zn++)
        for (size_t yn = y ? y - 1 : 0; yn <= y + 1 && yn < dim[1]; yn++)
            for (size_t xn = x ? x - 1 : 0; xn <= x + 1 && xn < dim[0]; xn++)
                count += volume[(zn * dim[1] + yn) * dim[0] + xn] == level;
    return count;
}

int radc_ngldm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_ngldm *out, char *err, size_t errlen)
{
    if (ng < 1)
        return radc_fail(err, errlen, "ngldm: invalid number of grey levels %d", ng);
    if (ng > max_levels)
        return radc_fail(err, errlen, "ngldm: %d grey levels, the limit is %d",
                         ng, max_levels);
    size_t voxels = nx * ny * nz;
    size_t nv = 0;
    for (size_t i = 0; i < voxels; i++) {
        if (volume[i] < 0 || volume[i] > ng)
            return radc_fail(err, errlen, "ngldm: grey level %d outside 0..%d",
                             volume[i], ng);
        nv += volume[i] != 0;
    }
    if (voxels > SIZE_MAX / sizeof(radc_zone))
        return radc_fail(err, errlen, "ngldm: image is too large");

    /* One (grey level, dependence) entry per ROI voxel. */
    radc_zone *entries = malloc((nv + 1) * sizeof *entries);
    if (!entries)
        return radc_fail(err, errlen, "ngldm: out of memory");

    const size_t dim[3] = {nx, ny, nz};
    size_t ns = 0, index = 0;
    for (size_t z = 0; z < nz; z++)
        for (size_t y = 0; y < ny; y++)
            for (size_t x = 0; x < nx; x++, index++) {
                if (volume[index] == 0)
                    continue;
                entries[ns].level = volume[index];
                entries[ns].j = dependence(volume, dim, x, y, z);
                ns++;
            }

    double v[RADC_ZONE_FEATURES + 1];
    if (radc_zone_features(entries, ns, nv, ng, v) != 0) {
        free(entries);
        return radc_fail(err, errlen, "ngldm: out of memory");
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
    memcpy(out, v, sizeof v);
    free(entries);
    return 0;
}
