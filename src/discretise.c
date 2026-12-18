/* Definitions: IBSI reference manual, intensity discretisation (4R0B). */
#include "radc/discretise.h"
#include "error.h"

#include <math.h>

static int value_range(const double *values, size_t n, double *min, double *max,
                       char *err, size_t errlen)
{
    if (n == 0)
        return radc_fail(err, errlen, "discretise: no values");
    *min = *max = values[0];
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(values[i]))
            return radc_fail(err, errlen, "discretise: NaN or infinite value");
        if (values[i] < *min)
            *min = values[i];
        if (values[i] > *max)
            *max = values[i];
    }
    return 0;
}

int radc_discretise_fbn(const double *values, size_t n, int bins,
                        int *levels, int *ng, char *err, size_t errlen)
{
    double min = 0.0, max = 0.0; /* set by value_range; GCC 11 cannot tell */
    if (bins < 1 || bins > RADC_MAX_LEVELS)
        return radc_fail(err, errlen, "discretise: invalid number of bins %d", bins);
    if (value_range(values, n, &min, &max, err, errlen) != 0)
        return -1;
    if (!isfinite(bins * (max - min)))
        return radc_fail(err, errlen, "discretise: intensity range is too large");

    /* The maximum belongs to the last bin, also when max == min. */
    for (size_t i = 0; i < n; i++) {
        int level = values[i] < max
            ? (int)floor(bins * (values[i] - min) / (max - min)) + 1
            : bins;
        /* Below max the quotient can still round up to 'bins'. */
        levels[i] = level < bins ? level : bins;
    }
    *ng = bins;
    return 0;
}

int radc_discretise_fbs(const double *values, size_t n, double width, double minimum,
                        int *levels, int *ng, char *err, size_t errlen)
{
    double min = 0.0, max = 0.0; /* set by value_range; GCC 11 cannot tell */
    if (!(width > 0.0) || !isfinite(width))
        return radc_fail(err, errlen, "discretise: bin size must be positive");
    if (value_range(values, n, &min, &max, err, errlen) != 0)
        return -1;
    if (isnan(minimum))
        minimum = min;
    if (!isfinite(minimum) || min < minimum)
        return radc_fail(err, errlen, "discretise: value %g is below the bin minimum %g",
                         min, minimum);
    if (!(floor((max - minimum) / width) < RADC_MAX_LEVELS))
        return radc_fail(err, errlen, "discretise: bin size %g gives too many bins", width);

    for (size_t i = 0; i < n; i++)
        levels[i] = (int)floor((values[i] - minimum) / width) + 1;
    *ng = (int)floor((max - minimum) / width) + 1;
    return 0;
}
