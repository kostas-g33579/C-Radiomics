/* Definitions: IBSI reference manual, interpolation (VTM2). */
#include "radc/interpolate.h"
#include "error.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Edge voxels repeated on each side before the spline coefficients are computed. */
#define PAD 12

/*
 * Cubic B-spline coefficients of a line of length n >= 2, in place (Unser, Aldroubi
 * and Eden, IEEE Trans. Signal Processing 41, 1993), mirrored at both ends.
 */
static void spline_coefficients(double *c, size_t n)
{
    const double pole = sqrt(3.0) - 2.0;
    for (size_t i = 0; i < n; i++)
        c[i] *= 6.0; /* (1 - pole) * (1 - 1 / pole) */

    /* Start of the causal filter: exact sum over one period of the mirrored line. */
    double zn = pow(pole, (double)(n - 1));
    double sum = c[0] + zn * c[n - 1];
    double forward = pole, backward = zn * zn / pole;
    for (size_t i = 1; i + 1 < n; i++) {
        sum += (forward + backward) * c[i];
        forward *= pole;
        backward /= pole;
    }
    c[0] = sum / (1.0 - zn * zn);
    for (size_t i = 1; i < n; i++)
        c[i] += pole * c[i - 1];

    c[n - 1] = pole / (pole * pole - 1.0) * (c[n - 1] + pole * c[n - 2]);
    for (size_t i = n - 1; i-- > 0;)
        c[i] = pole * (c[i + 1] - c[i]);
}

/* Value at position x of a line of n values: linear, edges repeated. */
static double linear_at(const double *line, size_t n, double x)
{
    if (x <= 0.0)
        return line[0];
    if (x >= (double)(n - 1))
        return line[n - 1];
    size_t i = (size_t)x;
    double f = x - (double)i;
    return (1.0 - f) * line[i] + f * line[i + 1];
}

/* Value at position x from the coefficients 'c' of the padded line. */
static double spline_at(const double *c, size_t n, double x)
{
    /* Keep the four taps inside the padding; beyond it the line is constant. */
    x = fmin(fmax(x, -(PAD - 2.0)), (double)n - 1 + PAD - 2);
    double shifted = x + PAD;
    size_t i = (size_t)shifted;
    double f = shifted - (double)i, g = 1.0 - f;
    return (g * g * g * c[i - 1] + (4.0 - 6.0 * f * f + 3.0 * f * f * f) * c[i] +
            (4.0 - 6.0 * g * g + 3.0 * g * g * g) * c[i + 1] + f * f * f * c[i + 2]) / 6.0;
}

/*
 * Resamples one axis from dim[axis] to n_out points at first + k * step (in voxel
 * units). Returns the new array, or NULL if out of memory.
 */
static double *resample(const double *data, size_t dim[3], int axis, size_t n_out,
                        double first, double step, radc_interpolation method)
{
    size_t n = dim[axis], stride = 1;
    for (int a = 0; a < axis; a++)
        stride *= dim[a];
    size_t total = dim[0] * dim[1] * dim[2], lines = total / n;

    double *out = malloc(lines * n_out * sizeof *out);
    double *line = malloc((n + 2 * PAD) * sizeof *line);
    if (!out || !line) {
        free(out);
        free(line);
        return NULL;
    }
    for (size_t l = 0; l < lines; l++) {
        /* 'low' counts the axes before this one, 'high' those after it. */
        size_t low = l % stride, high = l / stride;
        const double *source = data + high * stride * n + low;
        double *target = out + high * stride * n_out + low;
        for (size_t i = 0; i < n + 2 * PAD; i++) {
            size_t from = i < PAD ? 0 : i - PAD < n ? i - PAD : n - 1;
            line[i] = source[from * stride];
        }
        if (method == RADC_CUBIC_SPLINE)
            spline_coefficients(line, n + 2 * PAD);
        for (size_t k = 0; k < n_out; k++) {
            double x = first + (double)k * step;
            target[k * stride] = method == RADC_CUBIC_SPLINE
                ? spline_at(line, n, x) : linear_at(line + PAD, n, x);
        }
    }
    free(line);
    dim[axis] = n_out;
    return out;
}

int radc_interpolate(const radc_image *in, const double spacing[3],
                     radc_interpolation method, radc_image *out,
                     char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    size_t dim[3] = {in->nx, in->ny, in->nz};
    size_t n_out[3];
    double first[3], step[3];
    double total = 1.0;

    for (int a = 0; a < 3; a++) {
        double old = fabs(in->spacing[a]);
        if (!(old > 0.0) || !isfinite(old) || !(spacing[a] > 0.0) || !isfinite(spacing[a]))
            return radc_fail(err, errlen, "interpolation: voxel spacing must be above 0");
        step[a] = spacing[a] / old;
        /* The factor keeps a rounding error from adding a point. */
        double points = ceil((double)dim[a] * old / spacing[a] * (1.0 - 1e-12));
        if (!(points >= 1.0 && points <= 1 << 20))
            return radc_fail(err, errlen, "interpolation: %g grid points on one axis", points);
        n_out[a] = (size_t)points;
        first[a] = 0.5 * ((double)(dim[a] - 1) - step[a] * (double)(n_out[a] - 1));
        if (step[a] == 1.0) {
            n_out[a] = dim[a];
            first[a] = 0.0;
        }
        total *= (double)n_out[a] > (double)dim[a] ? (double)n_out[a] : (double)dim[a];
    }
    if (total > (double)(SIZE_MAX / sizeof(double)) || total > 2e9)
        return radc_fail(err, errlen, "interpolation: the grid is too large");

    size_t voxels = dim[0] * dim[1] * dim[2];
    double *data = malloc(voxels * sizeof *data);
    if (data)
        memcpy(data, in->data, voxels * sizeof *data);
    for (int a = 0; a < 3 && data; a++) {
        if (n_out[a] == dim[a] && step[a] == 1.0)
            continue;
        double *next = resample(data, dim, a, n_out[a], first[a], step[a], method);
        free(data);
        data = next;
    }
    if (!data)
        return radc_fail(err, errlen, "interpolation: out of memory");

    out->nx = dim[0];
    out->ny = dim[1];
    out->nz = dim[2];
    for (int a = 0; a < 3; a++)
        out->spacing[a] = spacing[a];
    out->data = data;
    out->geometry = in->geometry;
    radc_geometry_regrid(&out->geometry, in->spacing, first, step);
    return 0;
}

void radc_mask_threshold(radc_image *mask)
{
    size_t total = mask->nx * mask->ny * mask->nz;
    for (size_t i = 0; i < total; i++)
        mask->data[i] = mask->data[i] >= 0.5 - 1e-9;
}
