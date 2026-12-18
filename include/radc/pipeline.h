#ifndef RADC_PIPELINE_H
#define RADC_PIPELINE_H

#include "radc/image.h"

/* What to compute and how; see docs/cli.md for the meaning of each setting. */
typedef struct {
    const char *family;          /* one family only, or NULL */
    const char *texture;         /* "3d" (also if NULL), "2d", "2.5d" or "all" */
    int bins;                    /* fixed bin number, 0 if not given */
    double width, minimum;       /* fixed bin size and its lower bound, or NaN */
    double ivh_width;            /* intensity-volume histogram bin size, or NaN */
    int ivh_bins;                /* its bin number, 0 if not given */
    int roi_minimum;             /* the lower bound is the ROI minimum */
    int max_levels;              /* grey level limit of the texture matrices */
    size_t max_pair_voxels;      /* voxel limit of Moran's I and Geary's C */
    int round;                   /* round intensities to integers */
    double reseg_min, reseg_max; /* NaN if not given */
    double reseg_sigma;          /* outlier filtering, or NaN */
    double spacing;              /* interpolation spacing in mm, or NaN */
    int in_plane;                /* interpolate x and y only */
    const char *interpolation;   /* "linear", "cubic-spline" or NULL */
    const char *filter;          /* image filter, "mean", "log", "laws", "gabor", "wavelet",
                                    "simoncelli" or NULL */
    int mean_support;            /* voxels per axis of the mean filter, 0 if not given */
    double log_sigma;            /* LoG scale in mm, or NaN */
    double log_cutoff;           /* LoG truncation in multiples of sigma, or NaN */
    const char *wavelet_family;  /* "haar", "db2", "db3", "coif1" or "coif3" */
    const char *wavelet_subband; /* L or H per filtered axis, such as "LHL" */
    int wavelet_level;           /* decomposition level, 0 if not given */
    const char *laws_kernels;    /* one Laws kernel per filtered axis, such as "E5L5S5" */
    int laws_energy;             /* energy map distance in voxels, or -1 for none */
    double gabor_sigma;          /* Gabor scale in mm, or NaN */
    double gabor_lambda;         /* Gabor wavelength in mm, or NaN */
    double gabor_gamma;          /* Gabor spatial aspect ratio, or NaN */
    double gabor_theta;          /* one orientation in radians, or NaN */
    double gabor_theta_step;     /* step between pooled orientations, or NaN */
    int simoncelli_level;        /* decomposition level, 0 if not given */
    const char *riesz_order;     /* one order per filtered axis, such as "1,0,0" */
    int rotation_invariant;      /* pool over rotations or orientations */
    const char *pooling;         /* "average", "max" or "min" */
    const char *filter_dims;     /* "2d" or "3d" */
    const char *boundary;        /* "zero", "nearest", "periodic" or "mirror" */
    const char *response_path;   /* where to write the filtered image, or NULL */
    int response_float64;        /* write it as double instead of float32 */
} radc_settings;

/* Number of rows of all families together is below this. */
#define RADC_MAX_ROWS 640
/* Enough for all notes of one run. */
#define RADC_LOG_SIZE 8192

/*
 * One feature. 'family' of a texture family ends in the IBSI code of its aggregation
 * method, for example "glcm_3d_averaged/ITBB". The three strings have static storage
 * in the library: they stay valid while it is loaded and must not be freed.
 */
typedef struct {
    const char *family, *name, *code;
    double value;
} radc_row;

typedef struct {
    size_t count;
    radc_row row[RADC_MAX_ROWS];
} radc_table;

/* No discretisation, no preparation, default limits. */
void radc_settings_default(radc_settings *settings);

/* Returns -1 with the reason if the settings are invalid or contradict each other. */
int radc_settings_check(const radc_settings *settings, char *err, size_t errlen);

int radc_is_family(const char *name);

/*
 * Prepares the ROI and computes the features. 'img' and 'mask' are changed by
 * rounding, interpolation, filtering and cropping to the ROI. With a filter, the
 * features are those of the filtered image, while re-segmentation uses the
 * unfiltered one (IBSI 2). Notes on the settings used and on anything skipped go
 * to 'log' as lines starting with "radc: ". '*partial' is set if a family or
 * feature was left out because of a failure or a limit.
 */
int radc_run(radc_image *img, radc_image *mask, const radc_settings *settings,
             radc_table *table, int *partial, char *log, size_t loglen,
             char *err, size_t errlen);

#endif
