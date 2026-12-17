#ifndef RADC_HULL_H
#define RADC_HULL_H

#include <stddef.h>
#include <stdint.h>

/*
 * 3D convex hull of n integer points p[i] = (x, y, z) with |coordinate| below 2^19,
 * so that the orientation test is exact in 64 bits. On success '*faces' holds
 * '*n_faces' triangles as point indices, counter-clockwise seen from outside; the
 * caller frees it. Returns -1 if out of memory or if the points lie in one plane.
 */
int radc_hull(const int32_t (*p)[3], size_t n, size_t (**faces)[3], size_t *n_faces);

#endif
