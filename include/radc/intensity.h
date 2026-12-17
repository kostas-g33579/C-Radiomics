#ifndef RADC_INTENSITY_H
#define RADC_INTENSITY_H

#include <stddef.h>

/* Intensity-based statistical features (UHIW), with their IBSI codes. */
typedef struct {
    double mean;                               /* Q4LE */
    double variance;                           /* ECT3 */
    double skewness;                           /* KE2A */
    double excess_kurtosis;                    /* IPH6 */
    double median;                             /* Y12H */
    double minimum;                            /* 1GSF */
    double p10;                                /* QG58 */
    double p90;                                /* 8DWT */
    double maximum;                            /* 84IY */
    double interquartile_range;                /* SALO */
    double range;                              /* 2OJQ */
    double mean_absolute_deviation;            /* 4FUA */
    double robust_mean_absolute_deviation;     /* 1128 */
    double median_absolute_deviation;          /* N72L */
    double coefficient_of_variation;           /* 7TET, NaN if mean is 0 */
    double quartile_coefficient_of_dispersion; /* 9S40, NaN if P25 + P75 is 0 */
    double energy;                             /* N8CA */
    double root_mean_square;                   /* 5ZWQ */
} radc_intensity;

/*
 * Percentile p (0 to 100) of n >= 1 ascending values, by linear interpolation
 * between order statistics (Hyndman and Fan type 7, the NumPy default).
 * IBSI does not prescribe a method.
 */
double radc_percentile(const double *sorted, size_t n, double p);

int radc_intensity_compute(const double *values, size_t n, radc_intensity *out,
                           char *err, size_t errlen);

#endif
