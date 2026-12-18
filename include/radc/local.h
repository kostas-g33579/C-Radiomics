#ifndef RADC_LOCAL_H
#define RADC_LOCAL_H

#include "radc/image.h"

/* Local intensity features (9ST6), with their IBSI codes. */
typedef struct {
    double local_intensity_peak;  /* VJGA */
    double global_intensity_peak; /* 0F91 */
} radc_local;

/*
 * 'intensity' is the intensity mask (above 0.5): it gives the possible centres. The
 * mean around a centre takes every voxel of 'img' within 1 cm3 spherical reach,
 * inside the ROI or not; voxels beyond the image or with no finite value are left
 * out. Spacing is taken from 'img', in mm.
 */
int radc_local_compute(const radc_image *img, const radc_image *intensity,
                       radc_local *out, char *err, size_t errlen);

/*
 * Voxels the sphere reaches along each axis: how much of the surroundings of the ROI
 * a crop has to keep. 0 for an axis without a valid spacing.
 */
void radc_local_reach(const double spacing[3], size_t reach[3]);

#endif
