/* Definitions: IBSI reference manual, grey level size zone features (9SAK). */
#include "radc/glszm.h"
#include "error.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int level;
    size_t size;
} zone;

static int compare_zones(const void *a, const void *b)
{
    const zone *x = a, *y = b;
    if (x->level != y->level)
        return x->level < y->level ? -1 : 1;
    return (x->size > y->size) - (x->size < y->size);
}

/*
 * Flood fill over the 26 neighbours from 'seed'. Visited voxels are cleared in
 * 'open'; 'stack' holds one entry per voxel at most. Returns the zone size.
 */
static size_t fill_zone(int *open, const size_t dim[3], size_t seed, size_t *stack)
{
    int level = open[seed];
    size_t size = 0, top = 0;
    open[seed] = 0;
    stack[top++] = seed;
    while (top > 0) {
        size_t index = stack[--top];
        size_t x = index % dim[0];
        size_t y = index / dim[0] % dim[1];
        size_t z = index / dim[0] / dim[1];
        size++;
        for (size_t zn = z ? z - 1 : 0; zn <= z + 1 && zn < dim[2]; zn++)
            for (size_t yn = y ? y - 1 : 0; yn <= y + 1 && yn < dim[1]; yn++)
                for (size_t xn = x ? x - 1 : 0; xn <= x + 1 && xn < dim[0]; xn++) {
                    size_t other = (zn * dim[1] + yn) * dim[0] + xn;
                    if (open[other] != level)
                        continue;
                    open[other] = 0;
                    stack[top++] = other;
                }
    }
    return size;
}

static void set_all_nan(radc_glszm *f)
{
    double *v[] = {
        &f->small_zone_emphasis, &f->large_zone_emphasis,
        &f->low_grey_level_zone_emphasis, &f->high_grey_level_zone_emphasis,
        &f->small_zone_low_grey_level_emphasis, &f->small_zone_high_grey_level_emphasis,
        &f->large_zone_low_grey_level_emphasis, &f->large_zone_high_grey_level_emphasis,
        &f->grey_level_non_uniformity, &f->normalised_grey_level_non_uniformity,
        &f->zone_size_non_uniformity, &f->normalised_zone_size_non_uniformity,
        &f->zone_percentage, &f->grey_level_variance, &f->zone_size_variance,
        &f->zone_size_entropy
    };
    for (size_t k = 0; k < sizeof v / sizeof v[0]; k++)
        *v[k] = NAN;
}

/*
 * Features from the ns > 0 zones, sorted by level and size. 'by_level' has ng
 * zeros and 'by_size' nv + 1 zeros.
 */
static void features(const zone *zones, size_t ns, size_t nv, double *by_level,
                     double *by_size, radc_glszm *f)
{
    double n = (double)ns, mu_i = 0.0, mu_j = 0.0;
    memset(f, 0, sizeof *f);

    for (size_t k = 0; k < ns; k++) {
        double i = zones[k].level, j = (double)zones[k].size;
        by_level[zones[k].level - 1] += 1.0;
        by_size[zones[k].size] += 1.0;
        mu_i += i / n;
        mu_j += j / n;
        f->small_zone_emphasis += 1.0 / (j * j);
        f->large_zone_emphasis += j * j;
        f->low_grey_level_zone_emphasis += 1.0 / (i * i);
        f->high_grey_level_zone_emphasis += i * i;
        f->small_zone_low_grey_level_emphasis += 1.0 / (i * i * j * j);
        f->small_zone_high_grey_level_emphasis += i * i / (j * j);
        f->large_zone_low_grey_level_emphasis += j * j / (i * i);
        f->large_zone_high_grey_level_emphasis += i * i * j * j;
    }

    /* Equal zones are adjacent after sorting: each run of them is one s_ij. */
    size_t count = 0;
    for (size_t k = 0; k < ns; k++) {
        double di = zones[k].level - mu_i, dj = (double)zones[k].size - mu_j;
        f->grey_level_variance += di * di / n;
        f->zone_size_variance += dj * dj / n;
        count++;
        if (k + 1 == ns || compare_zones(&zones[k], &zones[k + 1]) != 0) {
            double p = (double)count / n;
            f->zone_size_entropy -= p * log2(p);
            count = 0;
        }
    }

    /* s_i. and s_.j, each taken once: the entry is cleared after use. */
    for (size_t k = 0; k < ns; k++) {
        double *level = &by_level[zones[k].level - 1];
        double *size = &by_size[zones[k].size];
        f->grey_level_non_uniformity += *level * *level;
        f->zone_size_non_uniformity += *size * *size;
        *level = 0.0;
        *size = 0.0;
    }

    f->small_zone_emphasis /= n;
    f->large_zone_emphasis /= n;
    f->low_grey_level_zone_emphasis /= n;
    f->high_grey_level_zone_emphasis /= n;
    f->small_zone_low_grey_level_emphasis /= n;
    f->small_zone_high_grey_level_emphasis /= n;
    f->large_zone_low_grey_level_emphasis /= n;
    f->large_zone_high_grey_level_emphasis /= n;
    f->grey_level_non_uniformity /= n;
    f->zone_size_non_uniformity /= n;
    f->normalised_grey_level_non_uniformity = f->grey_level_non_uniformity / n;
    f->normalised_zone_size_non_uniformity = f->zone_size_non_uniformity / n;
    f->zone_percentage = n / (double)nv;
}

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
    if (nv == 0) {
        set_all_nan(out);
        return 0;
    }
    if (voxels > SIZE_MAX / sizeof(zone))
        return radc_fail(err, errlen, "glszm: image is too large");

    /* There are at most nv zones, and a zone has at most nv voxels. */
    const size_t dim[3] = {nx, ny, nz};
    int *open = malloc(voxels * sizeof *open);
    size_t *stack = malloc(nv * sizeof *stack);
    zone *zones = malloc(nv * sizeof *zones);
    double *by_level = calloc((size_t)ng, sizeof *by_level);
    double *by_size = calloc(nv + 1, sizeof *by_size);
    int status = 0;

    if (!open || !stack || !zones || !by_level || !by_size) {
        status = radc_fail(err, errlen, "glszm: out of memory");
    } else {
        memcpy(open, volume, voxels * sizeof *open);
        size_t ns = 0;
        for (size_t i = 0; i < voxels; i++) {
            if (open[i] == 0)
                continue;
            zones[ns].level = open[i];
            zones[ns].size = fill_zone(open, dim, i, stack);
            ns++;
        }
        qsort(zones, ns, sizeof *zones, compare_zones);
        features(zones, ns, nv, by_level, by_size, out);
    }

    free(open);
    free(stack);
    free(zones);
    free(by_level);
    free(by_size);
    return status;
}
