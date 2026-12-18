/* Definitions: IBSI reference manual, GLSZM (9SAK) and GLDZM (VMDZ) features. */
#include "zones.h"

#include <math.h>
#include <stdlib.h>

enum { SMALL, LARGE, LOW, HIGH, SMALL_LOW, SMALL_HIGH, LARGE_LOW, LARGE_HIGH,
       GLNU, GLNU_NORM, JNU, JNU_NORM, PERCENTAGE, GL_VAR, J_VAR, ENTROPY };

static int compare_zones(const void *a, const void *b)
{
    const radc_zone *x = a, *y = b;
    if (x->level != y->level)
        return x->level < y->level ? -1 : 1;
    return (x->j > y->j) - (x->j < y->j);
}

size_t radc_fill_zone(int *open, const size_t dim[3], int in_plane, size_t seed, size_t *stack,
                      const size_t *dist, size_t *nearest)
{
    int level = open[seed];
    size_t size = 0, top = 0;
    open[seed] = 0;
    stack[top++] = seed;
    if (dist)
        *nearest = dist[seed];
    while (top > 0) {
        size_t index = stack[--top];
        size_t x = index % dim[0];
        size_t y = index / dim[0] % dim[1];
        size_t z = index / dim[0] / dim[1];
        size++;
        if (dist && dist[index] < *nearest)
            *nearest = dist[index];
        size_t reach = in_plane ? 0 : 1;
        for (size_t zn = z >= reach ? z - reach : 0; zn <= z + reach && zn < dim[2]; zn++)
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

int radc_zone_features(radc_zone *zones, size_t ns, size_t nv, int ng,
                       double out[RADC_ZONE_FEATURES])
{
    if (ns == 0) {
        for (int k = 0; k < RADC_ZONE_FEATURES; k++)
            out[k] = NAN;
        return 0;
    }
    qsort(zones, ns, sizeof *zones, compare_zones);

    size_t max_j = 0;
    for (size_t k = 0; k < ns; k++)
        if (zones[k].j > max_j)
            max_j = zones[k].j;
    double *by_level = calloc((size_t)ng, sizeof *by_level); /* s_i. */
    double *by_j = calloc(max_j + 1, sizeof *by_j);          /* s_.j */
    if (!by_level || !by_j) {
        free(by_level);
        free(by_j);
        return -1;
    }

    double n = (double)ns, mu_i = 0.0, mu_j = 0.0;
    for (int k = 0; k < RADC_ZONE_FEATURES; k++)
        out[k] = 0.0;
    for (size_t k = 0; k < ns; k++) {
        double i = zones[k].level, j = (double)zones[k].j;
        by_level[zones[k].level - 1] += 1.0;
        by_j[zones[k].j] += 1.0;
        mu_i += i / n;
        mu_j += j / n;
        out[SMALL] += 1.0 / (j * j);
        out[LARGE] += j * j;
        out[LOW] += 1.0 / (i * i);
        out[HIGH] += i * i;
        out[SMALL_LOW] += 1.0 / (i * i * j * j);
        out[SMALL_HIGH] += i * i / (j * j);
        out[LARGE_LOW] += j * j / (i * i);
        out[LARGE_HIGH] += i * i * j * j;
    }

    /* Equal zones are adjacent after sorting: each run of them is one s_ij. */
    size_t count = 0;
    for (size_t k = 0; k < ns; k++) {
        double di = zones[k].level - mu_i, dj = (double)zones[k].j - mu_j;
        out[GL_VAR] += di * di / n;
        out[J_VAR] += dj * dj / n;
        count++;
        if (k + 1 == ns || compare_zones(&zones[k], &zones[k + 1]) != 0) {
            double p = (double)count / n;
            out[ENTROPY] -= p * log2(p);
            count = 0;
        }
    }

    /* Each marginal sum is taken once: the entry is cleared after use. */
    for (size_t k = 0; k < ns; k++) {
        double *level = &by_level[zones[k].level - 1];
        double *j = &by_j[zones[k].j];
        out[GLNU] += *level * *level;
        out[JNU] += *j * *j;
        *level = 0.0;
        *j = 0.0;
    }

    for (int k = SMALL; k <= LARGE_HIGH; k++)
        out[k] /= n;
    out[GLNU] /= n;
    out[JNU] /= n;
    out[GLNU_NORM] = out[GLNU] / n;
    out[JNU_NORM] = out[JNU] / n;
    out[PERCENTAGE] = n / (double)nv;

    free(by_level);
    free(by_j);
    return 0;
}
