/* Definitions: IBSI 2 reference manual, arXiv:2006.05470. */
#include "radc/filter.h"
#include "error.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* The index inside 0 .. n-1 that position i stands for, or -1 for a zero. */
static long pad_index(long i, long n, radc_padding padding)
{
    if (i >= 0 && i < n)
        return i;
    switch (padding) {
    case RADC_PAD_NEAREST:
        return i < 0 ? 0 : n - 1;
    case RADC_PAD_PERIODIC:
        return ((i % n) + n) % n;
    case RADC_PAD_MIRROR: {
        long period = 2 * n, k = ((i % period) + period) % period;
        return k < n ? k : period - 1 - k;
    }
    default:
        return -1;
    }
}

/*
 * Convolves every line along 'axis' with the kernel of odd length m, in place.
 * Applying a separable filter axis by axis with padding equals padding in all
 * dimensions at once, for each of the four paddings. 'line' holds n + m - 1 values.
 */
static void convolve_axis(double *data, const size_t dim[3], int axis, const double *kernel,
                          long m, radc_padding padding, double *line)
{
    size_t stride = 1;
    for (int a = 0; a < axis; a++)
        stride *= dim[a];
    long n = (long)dim[axis], half = m / 2;
    size_t lines = dim[0] * dim[1] * dim[2] / dim[axis];

    for (size_t l = 0; l < lines; l++) {
        double *start = data + l / stride * stride * dim[axis] + l % stride;
        for (long i = 0; i < n + m - 1; i++) {
            long from = pad_index(i - half, n, padding);
            line[i] = from < 0 ? 0.0 : start[(size_t)from * stride];
        }
        for (long i = 0; i < n; i++) {
            double sum = 0.0;
            /* Convolution: the kernel is read backwards. */
            for (long k = 0; k < m; k++)
                sum += kernel[m - 1 - k] * line[i + k];
            start[(size_t)i * stride] = sum;
        }
    }
}

/* A copy of 'in' to filter in place. */
static int copy_image(const radc_image *in, radc_image *out)
{
    size_t total = in->nx * in->ny * in->nz;
    *out = *in;
    out->data = malloc(total * sizeof *out->data);
    if (!out->data)
        return -1;
    memcpy(out->data, in->data, total * sizeof *out->data);
    return 0;
}

int radc_filter_mean(const radc_image *in, int support, int in_plane,
                     radc_padding padding, radc_image *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    /* The largest support a NIfTI side could use. */
    if (support < 1 || support > INT16_MAX || support % 2 == 0)
        return radc_fail(err, errlen, "mean filter: the support must be an odd number");

    const size_t dim[3] = {in->nx, in->ny, in->nz};
    size_t longest = dim[0] > dim[1] ? dim[0] : dim[1];
    longest = dim[2] > longest ? dim[2] : longest;
    double *kernel = malloc((size_t)support * sizeof *kernel);
    double *line = malloc((longest + (size_t)support) * sizeof *line);
    if (!kernel || !line || copy_image(in, out) != 0) {
        free(kernel);
        free(line);
        return radc_fail(err, errlen, "mean filter: out of memory");
    }
    for (int k = 0; k < support; k++)
        kernel[k] = 1.0 / support;
    for (int axis = 0; axis < (in_plane ? 2 : 3); axis++)
        convolve_axis(out->data, dim, axis, kernel, support, padding, line);
    free(kernel);
    free(line);
    return 0;
}
