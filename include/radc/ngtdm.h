#ifndef RADC_NGTDM_H
#define RADC_NGTDM_H

#include "radc/slices.h"

#include <stddef.h>

/*
 * Neighbourhood grey tone difference features (IPET) from one 3D matrix (KOBO),
 * with their IBSI codes. All fields are NaN if no ROI voxel has a neighbour.
 */
typedef struct {
    double coarseness; /* QCDE, at most 1e6 */
    double contrast;   /* 65HE */
    double busyness;   /* NQ30, NaN if its denominator is 0 with several levels */
    double complexity; /* HDEZ */
    double strength;   /* 1X9X */
} radc_ngtdm;

/*
 * 'volume' holds nx * ny * nz grey levels in 1..ng, x fastest, and 0 outside the
 * ROI. Neighbourhood of Chebyshev distance 1. Fails if ng is above 'max_levels'.
 */
int radc_ngtdm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_ngtdm *out, char *err, size_t errlen);

/*
 * As radc_ngtdm_compute above, which is the RADC_VOLUME case, with a choice of how slices are
 * treated (radc/slices.h). If 'left_out' is not NULL, each of its fields receives
 * the number of slices whose value of that feature was undefined and therefore not
 * part of the 2D mean.
 */
int radc_ngtdm_compute_by(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                          int max_levels, radc_slices slices, radc_ngtdm *out,
    radc_ngtdm *left_out,
                          char *err, size_t errlen);

#endif
