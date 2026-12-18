#ifndef RADC_SLICE_MEAN_H
#define RADC_SLICE_MEAN_H

#include <math.h>
#include <stddef.h>

/* Features of slice z into 'v': 0 done, 1 the slice takes no part, -1 failed. */
typedef int (*radc_slice_features)(size_t z, void *context, double *v);

/* Largest number of features of a family averaged over slices. */
#define RADC_SLICE_VALUES 32

/*
 * The mean of 'n' <= RADC_SLICE_VALUES features over the slices that take part; all
 * NaN if none does. Returns -1 if a slice failed.
 */
static inline int radc_slice_mean(size_t nz, size_t n, radc_slice_features compute,
                                  void *context, double *out)
{
    double sum[RADC_SLICE_VALUES] = {0}, v[RADC_SLICE_VALUES];
    size_t used = 0;
    for (size_t z = 0; z < nz; z++) {
        int status = compute(z, context, v);
        if (status < 0)
            return -1;
        if (status > 0)
            continue;
        for (size_t k = 0; k < n; k++)
            sum[k] += v[k];
        used++;
    }
    for (size_t k = 0; k < n; k++)
        out[k] = used ? sum[k] / (double)used : NAN;
    return 0;
}

#endif
