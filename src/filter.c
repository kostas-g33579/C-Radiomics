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

/*
 * A kernel counts in voxels, so the filtered axes must have the same spacing. This is
 * a rule of this library, not of IBSI; see docs/features.md.
 */
static int check_spacing(const radc_image *in, int in_plane, char *err, size_t errlen)
{
    int axes = in_plane ? 2 : 3;
    double low = fabs(in->spacing[0]), high = low;
    for (int a = 0; a < axes; a++) {
        double s = fabs(in->spacing[a]);
        if (!(s > 0.0) || !isfinite(s))
            return radc_fail(err, errlen, "the image has no valid voxel spacing");
        low = s < low ? s : low;
        high = s > high ? s : high;
    }
    if (high - low <= 1e-5 * high)
        return 0;
    if (in_plane)
        return radc_fail(err, errlen, "2D filtering needs equal in-plane voxel spacing, "
                         "here %.7g x %.7g mm: interpolate to isotropic voxels "
                         "(--interpolate-2d)", in->spacing[0], in->spacing[1]);
    return radc_fail(err, errlen, "3D filtering needs equal voxel spacing on all three "
                     "axes, here %.7g x %.7g x %.7g mm: interpolate to isotropic voxels, "
                     "or use --filter-dims 2d", in->spacing[0], in->spacing[1],
                     in->spacing[2]);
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
    if (check_spacing(in, in_plane, err, errlen) != 0)
        return -1;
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

#define PI 3.14159265358979323846
/* Largest half width of a kernel axis, and largest dense kernel. */
#define MAX_HALF 16000
#define MAX_KERNEL 10000000

/* Sigma in voxels and half width per axis of the LoG; the z axis is 0 in 2D. */
static int log_axes(const radc_image *in, double sigma, double cutoff, int in_plane,
                    double voxels[3], long half[3], char *err, size_t errlen)
{
    if (!(sigma > 0.0) || !isfinite(sigma) || !(cutoff > 0.0) || !isfinite(cutoff))
        return radc_fail(err, errlen, "LoG: sigma and cutoff must be above 0");
    if (check_spacing(in, in_plane, err, errlen) != 0)
        return -1;
    for (int a = 0; a < 3; a++) {
        voxels[a] = 0.0;
        half[a] = 0;
        if (a == 2 && in_plane)
            continue;
        double spacing = fabs(in->spacing[a]);
        voxels[a] = sigma / spacing;
        double width = floor(cutoff * voxels[a] + 0.5);
        if (!(width <= MAX_HALF))
            return radc_fail(err, errlen, "LoG: the kernel is too large");
        half[a] = (long)width;
    }
    return 0;
}

int radc_filter_log_direct(const radc_image *in, double sigma, double cutoff,
                           int in_plane, radc_padding padding, radc_image *out,
                           size_t size[3], char *err, size_t errlen)
{
    double s[3];
    long half[3];
    memset(out, 0, sizeof *out);
    if (log_axes(in, sigma, cutoff, in_plane, s, half, err, errlen) != 0)
        return -1;
    const long m[3] = {2 * half[0] + 1, 2 * half[1] + 1, 2 * half[2] + 1};
    if ((double)m[0] * m[1] * m[2] > MAX_KERNEL)
        return radc_fail(err, errlen, "LoG: the kernel is too large");
    int axes = in_plane ? 2 : 3;

    double *kernel = malloc((size_t)(m[0] * m[1] * m[2]) * sizeof *kernel);
    long *from[3] = {NULL, NULL, NULL};
    const long dim[3] = {(long)in->nx, (long)in->ny, (long)in->nz};
    int status = kernel && copy_image(in, out) == 0 ? 0 : -1;
    for (int a = 0; a < 3; a++) {
        from[a] = malloc((size_t)(dim[a] + 2 * half[a]) * sizeof *from[a]);
        if (!from[a])
            status = -1;
        else
            for (long i = 0; i < dim[a] + 2 * half[a]; i++)
                from[a][i] = pad_index(i - half[a], dim[a], padding);
    }

    if (status == 0) {
        size_t w = 0;
        for (long kz = -half[2]; kz <= half[2]; kz++)
            for (long ky = -half[1]; ky <= half[1]; ky++)
                for (long kx = -half[0]; kx <= half[0]; kx++) {
                    const long k[3] = {kx, ky, kz};
                    double norm = 1.0, bracket = 0.0, exponent = 0.0;
                    for (int a = 0; a < axes; a++) {
                        double r = (double)k[a] * (double)k[a] / (s[a] * s[a]);
                        norm /= sqrt(2.0 * PI) * s[a];
                        bracket += (1.0 - r) / (s[a] * s[a]);
                        exponent += r / 2.0;
                    }
                    kernel[w++] = -norm * bracket * exp(-exponent);
                }

        size_t at = 0;
        for (long z = 0; z < dim[2]; z++)
            for (long y = 0; y < dim[1]; y++)
                for (long x = 0; x < dim[0]; x++, at++) {
                    double sum = 0.0;
                    for (long kz = 0; kz < m[2]; kz++) {
                        /* Convolution: offsets are taken backwards. */
                        long zz = from[2][z + 2 * half[2] - kz];
                        for (long ky = 0; zz >= 0 && ky < m[1]; ky++) {
                            long yy = from[1][y + 2 * half[1] - ky];
                            if (yy < 0)
                                continue;
                            const double *row = in->data + (zz * dim[1] + yy) * dim[0];
                            const double *g = kernel + (kz * m[1] + ky) * m[0];
                            for (long kx = 0; kx < m[0]; kx++) {
                                long xx = from[0][x + 2 * half[0] - kx];
                                if (xx >= 0)
                                    sum += g[kx] * row[xx];
                            }
                        }
                    }
                    out->data[at] = sum;
                }
    }

    free(kernel);
    for (int a = 0; a < 3; a++)
        free(from[a]);
    if (status != 0) {
        radc_image_free(out);
        return radc_fail(err, errlen, "LoG: out of memory");
    }
    for (int a = 0; size && a < 3; a++)
        size[a] = (size_t)m[a];
    return 0;
}

/*
 * Equation 4.2 is a sum of one term per axis, -g_a''(k_a) times the Gaussians g_b of
 * the other axes, so each term is a separable convolution.
 */
int radc_filter_log(const radc_image *in, double sigma, double cutoff, int in_plane,
                    radc_padding padding, radc_image *out, size_t size[3],
                    char *err, size_t errlen)
{
    double s[3];
    long half[3], longest = 0, line_length = 0;
    memset(out, 0, sizeof *out);
    if (log_axes(in, sigma, cutoff, in_plane, s, half, err, errlen) != 0)
        return -1;
    int axes = in_plane ? 2 : 3;
    const size_t dim[3] = {in->nx, in->ny, in->nz};
    size_t total = in->nx * in->ny * in->nz;
    for (int a = 0; a < 3; a++) {
        long m = 2 * half[a] + 1;
        if (m > longest)
            longest = m;
        if ((long)dim[a] + m - 1 > line_length)
            line_length = (long)dim[a] + m - 1;
    }

    /* Per axis the Gaussian and its second derivative, 'longest' values apart. */
    double *kernels = calloc(6 * (size_t)longest, sizeof *kernels);
    double *line = malloc((size_t)line_length * sizeof *line);
    double *term = malloc(total * sizeof *term);
    double *sum = calloc(total, sizeof *sum);
    if (!kernels || !line || !term || !sum || copy_image(in, out) != 0) {
        free(kernels);
        free(line);
        free(term);
        free(sum);
        return radc_fail(err, errlen, "LoG: out of memory");
    }
    for (int a = 0; a < axes; a++) {
        double *g = kernels + 2 * a * longest, *g2 = g + longest;
        for (long k = -half[a]; k <= half[a]; k++) {
            double r = (double)k * (double)k / (s[a] * s[a]);
            g[k + half[a]] = exp(-r / 2.0) / (sqrt(2.0 * PI) * s[a]);
            g2[k + half[a]] = -(1.0 - r) / (s[a] * s[a]) * g[k + half[a]];
        }
    }

    for (int derived = 0; derived < axes; derived++) {
        memcpy(term, in->data, total * sizeof *term);
        for (int a = 0; a < axes; a++)
            convolve_axis(term, dim, a, kernels + (2 * a + (a == derived)) * longest,
                          2 * half[a] + 1, padding, line);
        /* g2 is the second derivative; equation 4.2 has the sum with this sign. */
        for (size_t i = 0; i < total; i++)
            sum[i] += term[i];
    }
    memcpy(out->data, sum, total * sizeof *sum);

    free(kernels);
    free(line);
    free(term);
    free(sum);
    for (int a = 0; size && a < 3; a++)
        size[a] = (size_t)(2 * half[a] + 1);
    return 0;
}
