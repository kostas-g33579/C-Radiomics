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

/* Rounds every value to the nearest integer, halves away from zero. */
void radc_image_round(radc_image *img);

/*
 * Range re-segmentation: 'out' gets the geometry of 'mask', with 1 where mask > 0.5
 * and min <= image <= max, else 0. An open bound is -INFINITY or INFINITY. Fails if
 * no voxel is left. The caller frees 'out' with radc_image_free.
 */
int radc_resegment(const radc_image *img, const radc_image *mask, double min, double max,
                   radc_image *out, char *err, size_t errlen);

/*
 * Bounds of intensity outlier filtering (IBSI 7ACA): mean +/- sigmas standard
 * deviations of the voxels with mask > 0.5.
 */
int radc_outlier_bounds(const radc_image *img, const radc_image *mask, double sigmas,
                        double *min, double *max, char *err, size_t errlen);

/*
 * Cuts both, in place, to the bounding box of the voxels with mask > 0.5, widened by
 * 'margin' voxels per axis as far as the image reaches. Only the local intensity
 * features look beyond the box; the margin is theirs. Nothing changes if the sizes
 * differ or the mask is empty.
 */
void radc_image_crop(radc_image *img, radc_image *mask, const size_t margin[3]);

/* Collects the image values where mask > 0.5. The caller frees *values. */
int radc_roi_extract(const radc_image *img, const radc_image *mask,
                     double **values, size_t *n, char *err, size_t errlen);

/*
 * Places the n ROI grey levels back on the mask grid, in the order of
 * radc_roi_extract. 'volume' has nx * ny * nz elements and is 0 outside the ROI.
 */
int radc_roi_volume(const radc_image *mask, const int *levels, size_t n,
                    int *volume, char *err, size_t errlen);

#endif
