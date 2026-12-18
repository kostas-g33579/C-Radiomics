#ifndef RADC_GLSZM_H
#define RADC_GLSZM_H

#include "radc/slices.h"

#include <stddef.h>

/*
 * Grey level size zone features (9SAK) from one 3D matrix (KOBO), with their IBSI
 * codes. All fields are NaN if the ROI is empty.
 */
typedef struct {
    double small_zone_emphasis;                  /* 5QRC */
    double large_zone_emphasis;                  /* 48P8 */
    double low_grey_level_zone_emphasis;         /* XMSY */
    double high_grey_level_zone_emphasis;        /* 5GN9 */
    double small_zone_low_grey_level_emphasis;   /* 5RAI */
    double small_zone_high_grey_level_emphasis;  /* HW1V */
    double large_zone_low_grey_level_emphasis;   /* YH51 */
    double large_zone_high_grey_level_emphasis;  /* J17V */
    double grey_level_non_uniformity;            /* JNSA */
    double normalised_grey_level_non_uniformity; /* Y1RO */
    double zone_size_non_uniformity;             /* 4JP3 */
    double normalised_zone_size_non_uniformity;  /* VB3A */
    double zone_percentage;                      /* P30P */
    double grey_level_variance;                  /* BYLV */
    double zone_size_variance;                   /* 3NSA */
    double zone_size_entropy;                    /* GU8N */
} radc_glszm;

/*
 * 'volume' holds nx * ny * nz grey levels in 1..ng, x fastest, and 0 outside the
 * ROI. Zones are 26-connected. Fails if ng is above 'max_levels'.
 */
int radc_glszm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_glszm *out, char *err, size_t errlen);

/*
 * As radc_glszm_compute above, which is the RADC_VOLUME case, with a choice of how slices are
 * treated (radc/slices.h). If 'left_out' is not NULL, each of its fields receives
 * the number of slices whose value of that feature was undefined and therefore not
 * part of the 2D mean.
 */
int radc_glszm_compute_by(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                          int max_levels, radc_slices slices, radc_glszm *out,
    radc_glszm *left_out,
                          char *err, size_t errlen);

#endif
