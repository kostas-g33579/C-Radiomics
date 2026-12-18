/*
 * 2D convolution through the FFT, equal to direct convolution of the padded plane.
 *
 * The plane (n1 x n2, first index fastest) is extended by half the kernel width on
 * every side with the boundary mode, then zero-padded to at least that extended size,
 * L1 x L2. The circular wrap then only reaches values that are cropped away. Kernels
 * have odd sides m1 x m2 and are complex; images are real.
 */
#ifndef RADC_FFT_CONVOLVE_H
#define RADC_FFT_CONVOLVE_H

#include "radc/filter.h"

#include <stddef.h>

typedef struct radc_conv radc_conv;

/* NULL if out of memory. */
radc_conv *radc_conv_new(size_t n1, size_t n2, size_t m1, size_t m2);
void radc_conv_free(radc_conv *c);

/* Doubles in one spectrum: 2 * L1 * L2. */
size_t radc_conv_length(const radc_conv *c);

/* Spectrum of the padded plane, and of a kernel of m1 * m2 complex values. */
int radc_conv_image(radc_conv *c, const double *plane, radc_padding padding,
                    double *spectrum);
int radc_conv_kernel(radc_conv *c, const double *kernel, double *spectrum);

/* The convolution of the two, n1 * n2 complex values; 'work' is one spectrum long. */
int radc_conv_apply(radc_conv *c, const double *image, const double *kernel,
                    double *work, double *out);

#endif
