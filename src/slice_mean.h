#ifndef RADC_SLICE_MEAN_H
#define RADC_SLICE_MEAN_H

#include <math.h>
#include <stddef.h>
#include <string.h>

/* Largest number of features of a family that is averaged. */
#define RADC_MEAN_VALUES 32

/*
 * The mean of feature vectors, one per matrix (a direction, a slice or both). A
 * feature that is NaN for a matrix is left out of its own mean only, and counted.
 */
typedef struct {
    double sum[RADC_MEAN_VALUES];
    size_t used[RADC_MEAN_VALUES], undefined[RADC_MEAN_VALUES];
} radc_mean;

static inline void radc_mean_add(radc_mean *m, size_t n, const double *v)
{
    for (size_t k = 0; k < n; k++) {
        if (isnan(v[k])) {
            m->undefined[k]++;
        } else {
            m->sum[k] += v[k];
            m->used[k]++;
        }
    }
}

/*
 * Writes the n means, NaN where no matrix had a value. If 'left_out' is not NULL it
 * receives how many values of each feature were undefined.
 */
static inline void radc_mean_finish(const radc_mean *m, size_t n, double *out,
                                    double *left_out)
{
    for (size_t k = 0; k < n; k++) {
        out[k] = m->used[k] ? m->sum[k] / (double)m->used[k] : NAN;
        if (left_out)
            left_out[k] = (double)m->undefined[k];
    }
}

/* Features of slice z into 'v': 0 done, 1 the slice has no matrix, -1 failed. */
typedef int (*radc_slice_features)(size_t z, void *context, double *v);

/*
 * The mean of 'n' <= RADC_MEAN_VALUES features over the slices, as above. Returns -1
 * if a slice failed.
 */
static inline int radc_slice_mean(size_t nz, size_t n, radc_slice_features compute,
                                  void *context, double *out, double *left_out)
{
    radc_mean m;
    double v[RADC_MEAN_VALUES];
    memset(&m, 0, sizeof m);
    for (size_t z = 0; z < nz; z++) {
        int status = compute(z, context, v);
        if (status < 0)
            return -1;
        if (status == 0)
            radc_mean_add(&m, n, v);
    }
    radc_mean_finish(&m, n, out, left_out);
    return 0;
}

#endif
