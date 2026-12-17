#ifndef RADC_IMAGE_H
#define RADC_IMAGE_H

#include <stddef.h>

typedef struct {
    size_t nx, ny, nz;
    double spacing[3]; /* voxel size along x, y, z as stored in pixdim */
    double *data;      /* nx * ny * nz values, x fastest */
} radc_image;

/* Frees the voxel data and zeroes the struct. */
void radc_image_free(radc_image *img);

#endif
