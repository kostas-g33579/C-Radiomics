/* Definitions: IBSI reference manual, intensity-based statistical features. */
#include "radc/intensity.h"
#include "error.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int compare(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

double radc_percentile(const double *sorted, size_t n, double p)
{
    double h = (double)(n - 1) * p / 100.0;
    size_t lo = (size_t)h;
    if (lo + 1 >= n)
        return sorted[n - 1];
    return sorted[lo] + (h - (double)lo) * (sorted[lo + 1] - sorted[lo]);
}

static double mean_of(const double *x, size_t n)
{
    double sum = 0.0;
    for (size_t i = 0; i < n; i++)
        sum += x[i];
    return sum / (double)n;
}

static double mean_abs_dev(const double *x, size_t n, double centre)
{
    double sum = 0.0;
    for (size_t i = 0; i < n; i++)
        sum += fabs(x[i] - centre);
    return sum / (double)n;
}

int radc_intensity_compute(const double *values, size_t n, radc_intensity *out,
                           char *err, size_t errlen)
{
    if (n == 0 || n > SIZE_MAX / sizeof(double))
        return radc_fail(err, errlen, "intensity: invalid number of values");
    double *x = malloc(n * sizeof *x);
    if (!x)
        return radc_fail(err, errlen, "intensity: out of memory");
    memcpy(x, values, n * sizeof *x);
    qsort(x, n, sizeof *x, compare);

    double mean = mean_of(x, n);
    double m2 = 0.0, m3 = 0.0, m4 = 0.0, energy = 0.0;
    for (size_t i = 0; i < n; i++) {
        double d = x[i] - mean;
        m2 += d * d;
        m3 += d * d * d;
        m4 += d * d * d * d;
        energy += x[i] * x[i];
    }
    /* Biased moments (divide by N). A constant ROI is tested on the values,
       because rounding in the mean can leave m2 slightly above zero. */
    int constant = x[0] == x[n - 1];
    m2 = constant ? 0.0 : m2 / (double)n;
    m3 /= (double)n;
    m4 /= (double)n;

    double p10 = radc_percentile(x, n, 10.0);
    double p25 = radc_percentile(x, n, 25.0);
    double median = radc_percentile(x, n, 50.0);
    double p75 = radc_percentile(x, n, 75.0);
    double p90 = radc_percentile(x, n, 90.0);

    /* Robust MAD: the sorted values within [P10, P90] are contiguous. */
    size_t first = 0, end = n;
    while (first < n && x[first] < p10)
        first++;
    while (end > first && x[end - 1] > p90)
        end--;
    /* Interpolated limits can enclose no value when n is very small. */
    double rmad = NAN;
    if (end > first)
        rmad = mean_abs_dev(x + first, end - first, mean_of(x + first, end - first));

    out->mean = mean;
    out->variance = m2;
    out->skewness = m2 > 0.0 ? m3 / (m2 * sqrt(m2)) : 0.0;
    out->excess_kurtosis = m2 > 0.0 ? m4 / (m2 * m2) - 3.0 : 0.0;
    out->median = median;
    out->minimum = x[0];
    out->p10 = p10;
    out->p90 = p90;
    out->maximum = x[n - 1];
    out->interquartile_range = p75 - p25;
    out->range = x[n - 1] - x[0];
    out->mean_absolute_deviation = mean_abs_dev(x, n, mean);
    out->robust_mean_absolute_deviation = rmad;
    out->median_absolute_deviation = mean_abs_dev(x, n, median);
    out->coefficient_of_variation = mean != 0.0 ? sqrt(m2) / mean : NAN;
    out->quartile_coefficient_of_dispersion =
        p75 + p25 != 0.0 ? (p75 - p25) / (p75 + p25) : NAN;
    out->energy = energy;
    out->root_mean_square = sqrt(energy / (double)n);

    free(x);
    return 0;
}
