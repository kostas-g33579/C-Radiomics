#ifndef RADC_GLRLM_H
#define RADC_GLRLM_H

#include <stddef.h>

typedef enum {
    RADC_GLRLM_3D_AVERAGED,           /* ITBB: features per direction, then their mean */
    RADC_GLRLM_3D_MERGED,             /* IAZD: one matrix from all directions */
    RADC_GLRLM_2D_AVERAGED,           /* BTW3: per slice and direction, then the mean */
    RADC_GLRLM_2D_SLICE_MERGED,       /* SUJT: per slice, then the mean over slices */
    RADC_GLRLM_25D_DIRECTION_MERGED,  /* JJUI: per direction, then their mean */
    RADC_GLRLM_25D_MERGED             /* ZW7Z: one matrix from all slices */
} radc_glrlm_method;

/*
 * Grey level run length features (TP0I), with their IBSI codes. All fields are
 * NaN if the ROI is empty.
 */
typedef struct {
    double short_runs_emphasis;                  /* 22OV */
    double long_runs_emphasis;                   /* W4KF */
    double low_grey_level_run_emphasis;          /* V3SW */
    double high_grey_level_run_emphasis;         /* G3QZ */
    double short_run_low_grey_level_emphasis;    /* HTZT */
    double short_run_high_grey_level_emphasis;   /* GD3A */
    double long_run_low_grey_level_emphasis;     /* IVPO */
    double long_run_high_grey_level_emphasis;    /* 3KUM */
    double grey_level_non_uniformity;            /* R5YN */
    double normalised_grey_level_non_uniformity; /* OVBL */
    double run_length_non_uniformity;            /* W92Y */
    double normalised_run_length_non_uniformity; /* IC23 */
    double run_percentage;                       /* 9ZK5 */
    double grey_level_variance;                  /* 8CE5 */
    double run_length_variance;                  /* SXLW */
    double run_entropy;                          /* HJ9O */
} radc_glrlm;

/*
 * 'volume' holds nx * ny * nz grey levels in 1..ng, x fastest, and 0 outside the
 * ROI. Runs along 13 directions, or the 4 in-plane ones for 2D and 2.5D; a voxel
 * outside the ROI ends a run. A slice without ROI voxels is left out of a mean. Fails if ng
 * is above 'max_levels'.
 */
int radc_glrlm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_glrlm_method method, radc_glrlm *out,
                       char *err, size_t errlen);

/*
 * As radc_glrlm_compute. If 'left_out' is not NULL, each of its fields receives the
 * number of matrices whose value of that feature was undefined and therefore not
 * part of the mean.
 */
int radc_glrlm_compute_counted(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                       int max_levels, radc_glrlm_method method, radc_glrlm *out,
    radc_glrlm *left_out,
                       char *err, size_t errlen);

#endif
