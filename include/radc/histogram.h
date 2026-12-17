#ifndef RADC_HISTOGRAM_H
#define RADC_HISTOGRAM_H

#include <stddef.h>

/* Intensity histogram features (ZVCW), with their IBSI codes. */
typedef struct {
    double mean;                                 /* X6K6 */
    double variance;                             /* CH89 */
    double skewness;                             /* 88K1 */
    double excess_kurtosis;                      /* C3I7 */
    double median;                               /* WIFQ */
    double minimum;                              /* 1PR8 */
    double p10;                                  /* GPMT */
    double p90;                                  /* OZ0C */
    double maximum;                              /* 3NCY */
    double mode;                                 /* AMMC */
    double interquartile_range;                  /* WR0O */
    double range;                                /* 5Z3W */
    double mean_absolute_deviation;              /* D2ZX */
    double robust_mean_absolute_deviation;       /* WRZB */
    double median_absolute_deviation;            /* 4RNL */
    double coefficient_of_variation;             /* CWYJ */
    double quartile_coefficient_of_dispersion;   /* SLWD */
    double entropy;                              /* TLU2 */
    double uniformity;                           /* BJ5W */
    double maximum_histogram_gradient;           /* 12CE, NaN if ng is 1 */
    double maximum_histogram_gradient_intensity; /* 8E6O, NaN if ng is 1 */
    double minimum_histogram_gradient;           /* VQB3, NaN if ng is 1 */
    double minimum_histogram_gradient_intensity; /* RHQZ, NaN if ng is 1 */
} radc_histogram;

/* 'levels' are n discretised intensities in 1..ng, see radc/discretise.h. */
int radc_histogram_compute(const int *levels, size_t n, int ng, radc_histogram *out,
                           char *err, size_t errlen);

#endif
