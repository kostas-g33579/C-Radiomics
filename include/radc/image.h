#ifndef RADC_IMAGE_H
#define RADC_IMAGE_H

#include <stddef.h>

typedef struct {
    size_t nx, ny, nz;
    double spacing[3]; /* voxel size along x, y, z as stored in pixdim */
    double *data;      /* nx * ny * nz values, x fastest */
} radc_image;

/* Reads a single-file NIfTI-1 image (.nii or .nii.gz) and applies its scaling. */
int radc_image_read(const char *path, radc_image *img, char *err, size_t errlen);

/* Frees the voxel data and zeroes the struct. */
void radc_image_free(radc_image *img);

/* Collects the image values where mask > 0.5. The caller frees *values. */
int radc_roi_extract(const radc_image *img, const radc_image *mask,
                     double **values, size_t *n, char *err, size_t errlen);

#endif
