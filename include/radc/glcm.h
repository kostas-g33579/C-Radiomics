#ifndef RADC_GLCM_H
#define RADC_GLCM_H

#include <stddef.h>

/* Default limit on grey levels, to catch configuration errors. */
#define RADC_GLCM_MAX_LEVELS 4096

typedef enum {
    RADC_GLCM_3D_AVERAGED,           /* ITBB: features per direction, then their mean */
    RADC_GLCM_3D_MERGED,             /* IAZD: one matrix from all directions */
    RADC_GLCM_2D_AVERAGED,           /* BTW3: per slice and direction, then the mean */
    RADC_GLCM_2D_SLICE_MERGED,       /* SUJT: per slice, then the mean over slices */
    RADC_GLCM_25D_DIRECTION_MERGED,  /* JJUI: per direction, then their mean */
    RADC_GLCM_25D_MERGED             /* ZW7Z: one matrix from all slices */
} radc_glcm_method;

/*
 * Grey level co-occurrence features (LFYI), with their IBSI codes. All fields are
 * NaN if the ROI has no neighbouring voxels.
 */
typedef struct {
    double joint_maximum;                        /* GYBY */
    double joint_average;                        /* 60VM */
    double joint_variance;                       /* UR99 */
    double joint_entropy;                        /* TU9B */
    double difference_average;                   /* TF7R */
    double difference_variance;                  /* D3YU */
    double difference_entropy;                   /* NTRS */
    double sum_average;                          /* ZGXS */
    double sum_variance;                         /* OEEB */
    double sum_entropy;                          /* P6QZ */
    double angular_second_moment;                /* 8ZQL */
    double contrast;                             /* ACUI */
    double dissimilarity;                        /* 8S9J */
    double inverse_difference;                   /* IB1Z */
    double normalised_inverse_difference;        /* NDRX */
    double inverse_difference_moment;            /* WF0Z */
    double normalised_inverse_difference_moment; /* 1QCO */
    double inverse_variance;                     /* E8JP */
    double correlation;                          /* NI2N, NaN if one grey level */
    double autocorrelation;                      /* QWB0 */
    double cluster_tendency;                     /* DG8W */
    double cluster_shade;                        /* 7NFM */
    double cluster_prominence;                   /* AE86 */
    double information_correlation_1;            /* R8DG, NaN if one grey level */
    double information_correlation_2;            /* JN9H */
} radc_glcm;

/*
 * 'volume' holds nx * ny * nz grey levels in 1..ng, x fastest, and 0 outside the
 * ROI. Symmetric matrices, distance 1; 13 directions, or the 4 in-plane ones for 2D
 * and 2.5D. A matrix without any pair is left out of a mean. Fails if ng is above
 * 'max_levels'.
 */
int radc_glcm_compute(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                      int max_levels, radc_glcm_method method, radc_glcm *out, char *err, size_t errlen);

/*
 * As radc_glcm_compute. If 'left_out' is not NULL, each of its fields receives the
 * number of matrices whose value of that feature was undefined and therefore not
 * part of the mean.
 */
int radc_glcm_compute_counted(const int *volume, size_t nx, size_t ny, size_t nz, int ng,
                      int max_levels, radc_glcm_method method, radc_glcm *out,
    radc_glcm *left_out, char *err, size_t errlen);

#endif
