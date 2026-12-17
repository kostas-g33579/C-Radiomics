/* Definitions: IBSI reference manual, intensity histogram features (ZVCW). */
#include "radc/histogram.h"
#include "radc/discretise.h"
#include "radc/intensity.h"
#include "error.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

/* Features that share their formula with the intensity statistics. */
static int from_levels(const int *levels, size_t n, radc_histogram *out,
                       char *err, size_t errlen)
{
    double *x = malloc(n * sizeof *x);
    if (!x)
        return radc_fail(err, errlen, "histogram: out of memory");
    for (size_t i = 0; i < n; i++)
        x[i] = levels[i];

    radc_intensity s;
    int status = radc_intensity_compute(x, n, &s, err, errlen);
    free(x);
    if (status != 0)
        return -1;

    out->mean = s.mean;
    out->variance = s.variance;
    out->skewness = s.skewness;
    out->excess_kurtosis = s.excess_kurtosis;
    out->median = s.median;
    out->minimum = s.minimum;
    out->p10 = s.p10;
    out->p90 = s.p90;
    out->maximum = s.maximum;
    out->interquartile_range = s.interquartile_range;
    out->range = s.range;
    out->mean_absolute_deviation = s.mean_absolute_deviation;
    out->robust_mean_absolute_deviation = s.robust_mean_absolute_deviation;
    out->median_absolute_deviation = s.median_absolute_deviation;
    out->coefficient_of_variation = s.coefficient_of_variation;
    out->quartile_coefficient_of_dispersion = s.quartile_coefficient_of_dispersion;
    return 0;
}

/* Extremes of the histogram gradient (12CE to RHQZ). Empty bins are kept. */
static void gradient(const size_t *count, int ng, radc_histogram *out)
{
    double max = NAN, min = NAN, max_level = NAN, min_level = NAN;
    for (int i = 0; ng > 1 && i < ng; i++) {
        double g;
        if (i == 0)
            g = (double)count[1] - (double)count[0];
        else if (i == ng - 1)
            g = (double)count[i] - (double)count[i - 1];
        else
            g = ((double)count[i + 1] - (double)count[i - 1]) / 2.0;
        /* IBSI gives no tie rule (8E6O, RHQZ): strict > and < keep the lowest grey level. */
        if (i == 0 || g > max) {
            max = g;
            max_level = i + 1;
        }
        if (i == 0 || g < min) {
            min = g;
            min_level = i + 1;
        }
    }
    out->maximum_histogram_gradient = max;
    out->maximum_histogram_gradient_intensity = max_level;
    out->minimum_histogram_gradient = min;
    out->minimum_histogram_gradient_intensity = min_level;
}

int radc_histogram_compute(const int *levels, size_t n, int ng, radc_histogram *out,
                           char *err, size_t errlen)
{
    if (n == 0 || n > SIZE_MAX / sizeof(double) || ng < 1 || ng > RADC_MAX_LEVELS)
        return radc_fail(err, errlen, "histogram: invalid number of values or bins");
    for (size_t i = 0; i < n; i++)
        if (levels[i] < 1 || levels[i] > ng)
            return radc_fail(err, errlen, "histogram: grey level %d outside 1..%d",
                             levels[i], ng);

    if (from_levels(levels, n, out, err, errlen) != 0)
        return -1;

    size_t *count = calloc((size_t)ng, sizeof *count);
    if (!count)
        return radc_fail(err, errlen, "histogram: out of memory");
    for (size_t i = 0; i < n; i++)
        count[levels[i] - 1]++;

    /* Mode (AMMC): among tied bins the one nearest the mean, then the lower one. */
    int mode = 0;
    double entropy = 0.0, uniformity = 0.0;
    for (int i = 0; i < ng; i++) {
        if (count[i] == 0)
            continue;
        double p = (double)count[i] / (double)n;
        entropy -= p * log2(p);
        uniformity += p * p;
        if (count[i] > count[mode] ||
            (count[i] == count[mode] &&
             fabs(i + 1 - out->mean) < fabs(mode + 1 - out->mean)))
            mode = i;
    }
    out->mode = mode + 1;
    out->entropy = entropy;
    out->uniformity = uniformity;
    gradient(count, ng, out);

    free(count);
    return 0;
}
