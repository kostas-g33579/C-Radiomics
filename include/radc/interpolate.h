#ifndef RADC_INTERPOLATE_H
#define RADC_INTERPOLATE_H

#include "radc/image.h"

typedef enum {
    RADC_LINEAR,      /* trilinear (bilinear if one axis keeps its spacing) */
    RADC_CUBIC_SPLINE /* cubic B-spline through the voxel values */
} radc_interpolation;

/*
 * Resamples 'in' to the voxel spacing 'spacing' (x, y, z, all above 0) on a grid
 * aligned with the centre of the original one (IBSI 3WE3, QCY4), with
 * ceil(n * old / new) points per axis. Values outside the original grid repeat the
 * edge voxels. An axis whose spacing does not change keeps its points. The caller
 * frees 'out' with radc_image_free.
 */
int radc_interpolate(const radc_image *in, const double spacing[3],
                     radc_interpolation method, radc_image *out,
                     char *err, size_t errlen);

/*
 * Turns an interpolated mask into 0 and 1 (IBSI E8H9): 1 where the value is at least
 * 0.5, allowing for rounding in double arithmetic.
 */
void radc_mask_threshold(radc_image *mask);

#endif
