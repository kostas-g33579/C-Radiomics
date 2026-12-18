#ifndef RADC_NGLDM_H
#define RADC_NGLDM_H

#include "radc/slices.h"

#include <stddef.h>

/*
 * Neighbouring grey level dependence features (REK0) from one 3D matrix (KOBO),
 * with their IBSI codes. All fields are NaN if the ROI is empty.
 */
typedef struct {
    double low_dependence_emphasis;                   /* SODN */
    double high_dependence_emphasis;                  /* IMOQ */
    double low_grey_level_count_emphasis;             /* TL9H */
    double high_grey_level_count_emphasis;            /* OAE7 */
    double low_dependence_low_grey_level_emphasis;    /* EQ3F */
    double low_dependence_high_grey_level_emphasis;   /* JA6D */
    double high_dependence_low_grey_level_emphasis;   /* NBZI */
    double high_dependence_high_grey_level_emphasis;  /* 9QMG */
    double grey_level_non_uniformity;                 /* FP8K */
    double normalised_grey_level_non_uniformity;      /* 5SPA */
    double dependence_count_non_uniformity;           /* Z87G */
    double normalised_dependence_count_non_uniformity; /* OKJI */
    double dependence_count_percentage;               /* 6XV8, always 1 */
    double grey_level_variance;                       /* 1PFV */
    double dependence_count_variance;                 /* DNX2 */
    double dependence_count_entropy;                  /* FCBV */
    double dependence_count_energy;                   /* CAS9 */
} radc_ngldm;

/*
 * 'volume' holds nx * ny * nz grey levels in 1..ng, x fastest, and 0 outside the
 * ROI. Neighbourhood of Chebyshev distance 1, coarseness parameter alpha 0. Fails
 * if ng is above 'max_levels'.
 */
int radc_ngldm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_ngldm *out, char *err, size_t errlen);

/*
 * As radc_ngldm_compute above, which is the RADC_VOLUME case, with a choice of how slices are
 * treated (radc/slices.h). If 'left_out' is not NULL, each of its fields receives
 * the number of slices whose value of that feature was undefined and therefore not
 * part of the 2D mean.
 */
int radc_ngldm_compute_by(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                          int max_levels, radc_slices slices, radc_ngldm *out,
    radc_ngldm *left_out,
                          char *err, size_t errlen);

#endif
