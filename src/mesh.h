#ifndef RADC_MESH_H
#define RADC_MESH_H

#include <stddef.h>
#include <stdint.h>

/*
 * Surface mesh of the voxels with mask > 0.5 by marching cubes at level 0.5. The
 * mask is padded with zeros, so the mesh is always closed. dim and spacing are in
 * x, y, z order.
 */

/* Area and enclosed volume of the mesh, in the units of 'spacing'. */
void radc_mesh_area_volume(const double *mask, const size_t dim[3],
                           const double spacing[3], double *area, double *volume);

/*
 * The mesh vertices: the midpoints between a mask voxel and a face neighbour
 * outside the mask, each once, in half-voxel units (voxel centre = 2 * index). The
 * caller frees '*vertices'. Returns -1 if out of memory.
 */
int radc_mesh_vertices(const double *mask, const size_t dim[3],
                       int32_t (**vertices)[3], size_t *n);

#endif
