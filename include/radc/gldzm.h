#ifndef RADC_GLDZM_H
#define RADC_GLDZM_H

#include "radc/slices.h"

#include <stddef.h>

/*
 * Grey level distance zone features (VMDZ) from one 3D matrix (KOBO), with their
 * IBSI codes. All fields are NaN if the ROI is empty.
 */
typedef struct {
    double small_distance_emphasis;                  /* 0GBI */
    double large_distance_emphasis;                  /* MB4I */
    double low_grey_level_zone_emphasis;             /* S1RA */
    double high_grey_level_zone_emphasis;            /* K26C */
    double small_distance_low_grey_level_emphasis;   /* RUVG */
    double small_distance_high_grey_level_emphasis;  /* DKNJ */
    double large_distance_low_grey_level_emphasis;   /* A7WM */
    double large_distance_high_grey_level_emphasis;  /* KLTH */
    double grey_level_non_uniformity;                /* VFT7 */
    double normalised_grey_level_non_uniformity;     /* 7HP3 */
    double zone_distance_non_uniformity;             /* V294 */
    double normalised_zone_distance_non_uniformity;  /* IATH */
    double zone_percentage;                          /* VIWW */
    double grey_level_variance;                      /* QK93 */
    double zone_distance_variance;                   /* 7WT1 */
    double zone_distance_entropy;                    /* GBDU */
} radc_gldzm;

/*
 * 'volume' holds nx * ny * nz grey levels in 1..ng, x fastest, and 0 outside the
 * intensity mask: it defines the zones. 'morph' is non-zero inside the
 * morphological mask: it defines the distances. It must cover the intensity mask,
 * and may be 'volume' itself if the two masks are the same. Fails if ng is above
 * 'max_levels'.
 */
int radc_gldzm_compute(const int *volume, const int *morph, size_t nx, size_t ny,
                       size_t nz, int ng, int max_levels, radc_gldzm *out,
                       char *err, size_t errlen);

/*
 * As radc_gldzm_compute above, which is the RADC_VOLUME case, with a choice of how slices are
 * treated (radc/slices.h). If 'left_out' is not NULL, each of its fields receives
 * the number of slices whose value of that feature was undefined and therefore not
 * part of the 2D mean.
 */
int radc_gldzm_compute_by(const int *volume, const int *morph, size_t nx, size_t ny,
                          size_t nz, int ng, int max_levels, radc_slices slices,
                          radc_gldzm *out,
    radc_gldzm *left_out, char *err, size_t errlen);

#endif
