#include "radc/fft.h"
#include "error.h"
#include "fft_convolve.h"
#include "padding.h"
#include "pocketfft.h"

#include <stdlib.h>
#include <string.h>

/* Transforms every line along 'axis'; 'line' holds 2 * dim[axis] doubles. */
static int fft_axis(double *data, const size_t dim[3], int axis, cfft_plan plan,
                    double *line, int inverse, double factor)
{
    size_t stride = 1, n = dim[axis];
    for (int a = 0; a < axis; a++)
        stride *= dim[a];
    size_t lines = dim[0] * dim[1] * dim[2] / n;

    for (size_t l = 0; l < lines; l++) {
        double *start = data + 2 * (l / stride * stride * n + l % stride);
        for (size_t i = 0; i < n; i++)
            memcpy(line + 2 * i, start + 2 * i * stride, 2 * sizeof *line);
        int status = inverse ? cfft_backward(plan, line, factor)
                             : cfft_forward(plan, line, factor);
        if (status != 0)
            return -1;
        for (size_t i = 0; i < n; i++)
            memcpy(start + 2 * i * stride, line + 2 * i, 2 * sizeof *line);
    }
    return 0;
}

int radc_fft3(double *data, size_t nx, size_t ny, size_t nz, int inverse, char *err,
              size_t errlen)
{
    const size_t dim[3] = {nx, ny, nz};
    if (!nx || !ny || !nz)
        return radc_fail(err, errlen, "FFT: empty array");
    for (int a = 0; a < 3; a++) {
        cfft_plan plan = make_cfft_plan(dim[a]);
        double *line = malloc(2 * dim[a] * sizeof *line);
        int status = plan && line
                         ? fft_axis(data, dim, a, plan, line, inverse,
                                    inverse ? 1.0 / (double)dim[a] : 1.0)
                         : -1;
        if (plan)
            destroy_cfft_plan(plan);
        free(line);
        if (status != 0)
            return radc_fail(err, errlen, "FFT: out of memory");
    }
    return 0;
}

struct radc_conv {
    size_t n1, n2, m1, m2, l1, l2;
    cfft_plan plan1, plan2;
    double *line;
};

/* The smallest size of the form 2^a 3^b 5^c that is at least n. */
static size_t good_size(size_t n)
{
    for (;; n++) {
        size_t rest = n;
        for (size_t p = 2; p <= 5; p++)
            while (rest % p == 0)
                rest /= p;
        if (rest == 1)
            return n;
    }
}

radc_conv *radc_conv_new(size_t n1, size_t n2, size_t m1, size_t m2)
{
    radc_conv *c = calloc(1, sizeof *c);
    if (!c)
        return NULL;
    c->n1 = n1;
    c->n2 = n2;
    c->m1 = m1;
    c->m2 = m2;
    c->l1 = good_size(n1 + m1 - 1);
    c->l2 = good_size(n2 + m2 - 1);
    c->plan1 = make_cfft_plan(c->l1);
    c->plan2 = make_cfft_plan(c->l2);
    c->line = malloc(2 * (c->l1 > c->l2 ? c->l1 : c->l2) * sizeof *c->line);
    if (!c->plan1 || !c->plan2 || !c->line) {
        radc_conv_free(c);
        return NULL;
    }
    return c;
}

void radc_conv_free(radc_conv *c)
{
    if (!c)
        return;
    if (c->plan1)
        destroy_cfft_plan(c->plan1);
    if (c->plan2)
        destroy_cfft_plan(c->plan2);
    free(c->line);
    free(c);
}

size_t radc_conv_length(const radc_conv *c) { return 2 * c->l1 * c->l2; }

static int transform(radc_conv *c, double *data, int inverse)
{
    const size_t dim[3] = {c->l1, c->l2, 1};
    if (fft_axis(data, dim, 0, c->plan1, c->line, inverse,
                 inverse ? 1.0 / (double)c->l1 : 1.0) != 0)
        return -1;
    return fft_axis(data, dim, 1, c->plan2, c->line, inverse,
                    inverse ? 1.0 / (double)c->l2 : 1.0);
}

int radc_conv_image(radc_conv *c, const double *plane, radc_padding padding,
                    double *spectrum)
{
    long half1 = (long)c->m1 / 2, half2 = (long)c->m2 / 2;
    memset(spectrum, 0, radc_conv_length(c) * sizeof *spectrum);
    for (size_t j = 0; j < c->n2 + c->m2 - 1; j++) {
        long y = radc_pad_index((long)j - half2, (long)c->n2, padding);
        if (y < 0)
            continue;
        for (size_t i = 0; i < c->n1 + c->m1 - 1; i++) {
            long x = radc_pad_index((long)i - half1, (long)c->n1, padding);
            if (x >= 0)
                spectrum[2 * (j * c->l1 + i)] = plane[(size_t)y * c->n1 + (size_t)x];
        }
    }
    return transform(c, spectrum, 0);
}

int radc_conv_kernel(radc_conv *c, const double *kernel, double *spectrum)
{
    memset(spectrum, 0, radc_conv_length(c) * sizeof *spectrum);
    for (size_t j = 0; j < c->m2; j++)
        memcpy(spectrum + 2 * j * c->l1, kernel + 2 * j * c->m1,
               2 * c->m1 * sizeof *spectrum);
    return transform(c, spectrum, 0);
}

int radc_conv_apply(radc_conv *c, const double *image, const double *kernel,
                    double *work, double *out)
{
    for (size_t i = 0; i < c->l1 * c->l2; i++) {
        double a = image[2 * i], b = image[2 * i + 1];
        double u = kernel[2 * i], v = kernel[2 * i + 1];
        work[2 * i] = a * u - b * v;
        work[2 * i + 1] = a * v + b * u;
    }
    if (transform(c, work, 1) != 0)
        return -1;
    /* The plane's own values start at index m - 1 of the convolution. */
    for (size_t j = 0; j < c->n2; j++)
        memcpy(out + 2 * j * c->n1, work + 2 * ((j + c->m2 - 1) * c->l1 + c->m1 - 1),
               2 * c->n1 * sizeof *out);
    return 0;
}
