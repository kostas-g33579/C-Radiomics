#ifndef RADC_HULL_H
#define RADC_HULL_H

#include <stddef.h>
#include <stdint.h>

/*
 * 3D convex hull of n integer points p[i] = (x, y, z) with |coordinate| below 2^19,
 * so that the orientation test is exact in 64 bits. On success '*faces' holds
 * '*n_faces' triangles as point indices, counter-clockwise seen from outside; the
 * caller frees it. Returns 0, -1 if out of memory, or 1 if the points are degenerate:
 * fewer than 4 distinct ones, or all on one line or in one plane.
 */
int radc_hull(const int32_t (*p)[3], size_t n, size_t (**faces)[3], size_t *n_faces);

/*
 * Area, volume and largest corner distance of the hull, with coordinate k of every
 * point multiplied by scale[k]. Same return values; all three are NaN unless 0.
 */
int radc_hull_measure(const int32_t (*p)[3], size_t n, const double scale[3],
                      double *area, double *volume, double *diameter);

#endif
