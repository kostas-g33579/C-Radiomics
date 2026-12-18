/* Discrete Fourier transform, computed with pocketfft (THIRD_PARTY_NOTICES.md). */
#ifndef RADC_FFT_H
#define RADC_FFT_H

#include <stddef.h>

/*
 * Transforms nx * ny * nz complex values in place, x fastest, each stored as a real
 * and an imaginary double. Any size works. The signs and scaling are NumPy's fftn
 * and, with 'inverse', ifftn (divided by the number of values). Returns 0 or -1.
 */
int radc_fft3(double *data, size_t nx, size_t ny, size_t nz, int inverse, char *err,
              size_t errlen);

#endif
