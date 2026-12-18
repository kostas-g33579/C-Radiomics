#ifndef RADC_ZONES_H
#define RADC_ZONES_H

#include <stddef.h>

/*
 * Shared by GLSZM, GLDZM and NGLDM: the same 16 formulas over (grey level, j)
 * entries, j being the zone size, the zone distance or the dependence count.
 */
typedef struct {
    int level; /* grey level i, from 1 */
    size_t j;  /* zone size or distance, from 1 */
} radc_zone;

#define RADC_ZONE_FEATURES 16

/*
 * Flood fill over the 26 neighbours from 'seed', or the 8 in its slice if
 * 'in_plane'. Visited voxels are cleared in 'open'; 'stack' holds one entry per ROI
 * voxel at most. Returns the zone size.
 * If 'dist' is not NULL, '*nearest' receives the smallest dist of the zone.
 */
size_t radc_fill_zone(int *open, const size_t dim[3], int in_plane, size_t seed, size_t *stack,
                      const size_t *dist, size_t *nearest);

/*
 * Sorts the ns zones and writes the features in the order of the IBSI manual, which
 * is also the field order of radc_glszm, radc_gldzm and radc_ngldm. nv is the number of ROI
 * voxels. All are NaN if ns is 0. Returns -1 if out of memory.
 */
int radc_zone_features(radc_zone *zones, size_t ns, size_t nv, int ng,
                       double out[RADC_ZONE_FEATURES]);

#endif
