/* Definitions: IBSI reference manual, intensity-volume histogram features (P88C). */
#include "radc/ivh.h"
#include "radc/discretise.h"
#include "error.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

/* Allowance for rounding where a value is meant to lie on a grid point. */
#define SLACK 1e-9

static int compare(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Fraction of the ascending x that is at least 'level'. */
static double volume_from(const double *x, size_t n, double level)
{
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (x[mid] < level)
            lo = mid + 1;
        else
            hi = mid;
    }
    return (double)(n - lo) / (double)n;
}

/* V_x: the volume fraction from the first grid intensity of fraction x or more. */
static double volume_at(const double *x, size_t n, const radc_ivh_range *g, double fraction)
{
    if (!(g->high > g->low))
        return NAN;
    double steps = ceil(fraction * (g->high - g->low) / g->step - SLACK);
    return volume_from(x, n, g->low + steps * g->step - SLACK * g->step);
}

/* I_x: the lowest grid intensity held by at most a fraction x of the voxels. */
static double intensity_at(const double *x, size_t n, const radc_ivh_range *g, double fraction)
{
    size_t allowed = (size_t)floor(fraction * (double)n + SLACK);
    if (allowed >= n)
        return g->low;
    /* The intensity must exceed the (allowed + 1)th largest value. */
    double limit = x[n - 1 - allowed];
    double level = g->low + (floor((limit - g->low) / g->step + SLACK) + 1) * g->step;
    if (level < g->low)
        level = g->low;
    return level <= g->high + SLACK * g->step ? level : NAN;
}

/* Sorts x and computes the features over the range g. */
static void features(double *x, size_t n, const radc_ivh_range *g, radc_ivh *out)
{
    qsort(x, n, sizeof *x, compare);
    out->volume_at_intensity_fraction_10 = volume_at(x, n, g, 0.10);
    out->volume_at_intensity_fraction_90 = volume_at(x, n, g, 0.90);
    out->intensity_at_volume_fraction_10 = intensity_at(x, n, g, 0.10);
    out->intensity_at_volume_fraction_90 = intensity_at(x, n, g, 0.90);
    out->volume_fraction_difference =
        out->volume_at_intensity_fraction_10 - out->volume_at_intensity_fraction_90;
    out->intensity_fraction_difference =
        out->intensity_at_volume_fraction_10 - out->intensity_at_volume_fraction_90;
}

/* A copy of the values, their minimum and maximum; NULL with a message on error. */
static double *copy_values(const double *values, size_t n, double *min, double *max,
                           char *err, size_t errlen)
{
    if (n == 0 || n > SIZE_MAX / sizeof(double)) {
        radc_fail(err, errlen, "intensity-volume histogram: invalid number of values");
        return NULL;
    }
    double *x = malloc(n * sizeof *x);
    if (!x) {
        radc_fail(err, errlen, "intensity-volume histogram: out of memory");
        return NULL;
    }
    *min = *max = values[0];
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(values[i])) {
            free(x);
            radc_fail(err, errlen, "intensity-volume histogram: NaN or infinite value");
            return NULL;
        }
        x[i] = values[i];
        *min = fmin(*min, values[i]);
        *max = fmax(*max, values[i]);
    }
    return x;
}

int radc_ivh_discrete(const double *values, size_t n, double low, double high,
                      radc_ivh *out, radc_ivh_range *used, char *err, size_t errlen)
{
    double min, max;
    double *x = copy_values(values, n, &min, &max, err, errlen);
    if (!x)
        return -1;
    for (size_t i = 0; i < n; i++)
        if (x[i] != floor(x[i])) {
            free(x);
            return radc_fail(err, errlen, "non-integer intensities need --ivh-bin-size or "
                                          "--ivh-bin-number");
        }
    /* A bound between two integers admits the integers inside it. */
    radc_ivh_range g = {isnan(low) ? min : ceil(low), isnan(high) ? max : floor(high), 1};
    features(x, n, &g, out);
    *used = g;
    free(x);
    return 0;
}

int radc_ivh_fbs(const double *values, size_t n, double width, double low, double high,
                 radc_ivh *out, radc_ivh_range *used, char *err, size_t errlen)
{
    double min, max;
    if (!(width > 0.0) || !isfinite(width))
        return radc_fail(err, errlen, "intensity-volume histogram: bin size must be positive");
    double *x = copy_values(values, n, &min, &max, err, errlen);
    if (!x)
        return -1;
    if (isnan(low))
        low = min;
    if (isnan(high))
        high = max;
    double bins = ceil((high - low) / width - SLACK);
    if (bins < 1)
        bins = 1;
    if (min < low || max > high || !(bins <= 1e12)) {
        free(x);
        return radc_fail(err, errlen, "intensity-volume histogram: values outside the range, "
                                      "or too many bins");
    }
    for (size_t i = 0; i < n; i++) {
        /* A value on the upper bound belongs to the last bin. */
        double level = fmin(floor((x[i] - low) / width) + 1, bins);
        x[i] = low + (level - 0.5) * width;
    }
    radc_ivh_range g = {low + 0.5 * width, low + (bins - 0.5) * width, width};
    features(x, n, &g, out);
    *used = g;
    free(x);
    return 0;
}

int radc_ivh_fbn(const double *values, size_t n, int bins, radc_ivh *out,
                 radc_ivh_range *used, char *err, size_t errlen)
{
    double min, max;
    double *x = copy_values(values, n, &min, &max, err, errlen);
    if (!x)
        return -1;
    int *levels = n <= SIZE_MAX / sizeof *levels ? malloc(n * sizeof *levels) : NULL;
    int ng = 0;
    if (!levels) {
        free(x);
        return radc_fail(err, errlen, "intensity-volume histogram: out of memory");
    }
    if (radc_discretise_fbn(values, n, bins, levels, &ng, err, errlen) != 0) {
        free(x);
        free(levels);
        return -1;
    }
    for (size_t i = 0; i < n; i++)
        x[i] = levels[i];
    radc_ivh_range g = {1, ng, 1};
    features(x, n, &g, out);
    *used = g;
    free(x);
    free(levels);
    return 0;
}
