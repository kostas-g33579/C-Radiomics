#ifndef RADC_FILTER_H
#define RADC_FILTER_H

#include "radc/image.h"

/* Values assumed beyond the image border (IBSI 2, GBYQ). */
typedef enum {
    RADC_PAD_ZERO,     /* Z3VE */
    RADC_PAD_NEAREST,  /* SIJG: the border voxel repeated */
    RADC_PAD_PERIODIC, /* Z7YO: the image repeated */
    RADC_PAD_MIRROR    /* ZDTV: reflected, the border voxel included */
} radc_padding;

/*
 * Every filter needs equal voxel spacing (relative tolerance 1e-5) on the axes it
 * works on, x and y if 'in_plane' and all three otherwise.
 */

/*
 * Mean filter (S60F) over 'support' voxels per axis, odd; in the x-y plane only if
 * 'in_plane'. 'out' gets the size, spacing and geometry of 'in' and is freed by the
 * caller with radc_image_free.
 */
int radc_filter_mean(const radc_image *in, int support, int in_plane,
                     radc_padding padding, radc_image *out, char *err, size_t errlen);

/*
 * Laplacian of Gaussian (L6PA), IBSI 2 equation 4.2. 'sigma' is in mm and converted
 * to voxels per axis with that axis's spacing; 'cutoff' is d, the truncation in
 * multiples of sigma: the kernel has 1 + 2 floor(d sigma + 0.5) voxels along an axis.
 * In 2D ('in_plane') the two-dimensional formula is applied within each slice.
 * 'size', if not NULL, receives the kernel size per axis (1 along z in 2D). The
 * truncated kernel is not rescaled: the manual defines no normalisation.
 */
int radc_filter_log(const radc_image *in, double sigma, double cutoff, int in_plane,
                    radc_padding padding, radc_image *out, size_t size[3],
                    char *err, size_t errlen);

/*
 * The same filter as one dense convolution, straight from equation 4.2. Much slower;
 * it is the reference that radc_filter_log is tested against.
 */
int radc_filter_log_direct(const radc_image *in, double sigma, double cutoff,
                           int in_plane, radc_padding padding, radc_image *out,
                           size_t size[3], char *err, size_t errlen);

/*
 * The decomposition filters of a wavelet family, as PyWavelets dec_lo and dec_hi.
 * Returns their length, or 0 for an unknown family.
 */
int radc_wavelet_filters(const char *family, double low[18], double high[18]);

/* Pooling of the responses of the right-angle rotations of a filter (SVKW). */
typedef enum {
    RADC_POOL_NONE,    /* one orientation: not rotation invariant */
    RADC_POOL_AVERAGE,
    RADC_POOL_MAX,
    RADC_POOL_MIN
} radc_pooling;

/*
 * Separable wavelet (25BO), undecimated. 'family' is haar, db2, db3, coif1 or coif3;
 * 'subband' holds L or H for x, y and (3D only) z, such as "LHL"; 'level' is 1 or
 * more, and every level below it is low-pass on all axes. With pooling, the response
 * is pooled over the 4 (2D) or 24 (3D) right-angle rotations of the whole chain.
 */
int radc_filter_wavelet(const radc_image *in, const char *family, const char *subband,
                        int level, int in_plane, radc_padding padding,
                        radc_pooling pooling, radc_image *out, char *err, size_t errlen);

/*
 * Laws kernels (JTXT). 'kernels' names one 1D kernel each for x, y and (3D only) z,
 * such as "E5L5S5", out of L3 L5 E3 E5 S3 S5 W5 R5. With pooling, the response is
 * pooled over the right-angle rotations, as for wavelets. If 'energy' is 0 or more,
 * the result is the texture energy image: the mean of the absolute pooled response
 * within that Chebyshev distance in voxels (PQSD), with the same padding. A
 * negative 'energy' gives the response itself.
 */
int radc_filter_laws(const radc_image *in, const char *kernels, int energy,
                     int in_plane, radc_padding padding, radc_pooling pooling,
                     radc_image *out, char *err, size_t errlen);

/*
 * Simoncelli non-separable wavelet (PRT7), band-pass map of decomposition level
 * 'level' from 1: IBSI 2 equation 4.8 with the Nyquist frequency halved at every
 * level after the first. Within each axial slice if 'in_plane'.
 *
 * Fourier-domain filters (this one and the Riesz transform) are periodic. For any
 * other 'padding', every filtered axis of n voxels is first extended by n / 2 voxels
 * on both sides with that mode, and the response is cropped back; the manual gives no
 * width, so this is our rule. The frequency grid is that of the padded size.
 */
int radc_filter_simoncelli(const radc_image *in, int level, int in_plane,
                           radc_padding padding, radc_image *out, char *err,
                           size_t errlen);

/*
 * Riesz transform (AYRS, IBSI 2 equation 4.11) of the LoG or Simoncelli filter:
 * 'order' holds one order for x, y and z, their sum 1 to 10; in 2D order[2] is 0.
 * The transform is applied in the Fourier domain on the Simoncelli grid, with the
 * same padding rule.
 */
int radc_filter_riesz_log(const radc_image *in, const int order[3], double sigma,
                          double cutoff, int in_plane, radc_padding padding,
                          radc_image *out, char *err, size_t errlen);
int radc_filter_riesz_simoncelli(const radc_image *in, const int order[3], int level,
                                 int in_plane, radc_padding padding, radc_image *out,
                                 char *err, size_t errlen);

/* Settings of a Gabor filter (Q88H). */
typedef struct {
    double sigma, lambda;  /* scale and wavelength in mm */
    double gamma;          /* spatial aspect ratio */
    double theta;          /* orientation in radians, when 'orientations' is 0 */
    int orientations;      /* 0, or that many, evenly spaced over a full turn */
    radc_pooling pooling;  /* over the orientations; NONE when there is one */
    int direct;            /* convolve directly instead of through the FFT; for tests */
} radc_gabor;

/*
 * The modulus of the response to the complex 2D Gabor kernel (IBSI 2 equation 4.3),
 * not normalised, whose side along each axis is that of the image, plus one if even.
 * With 'in_plane' each axial slice is filtered; otherwise the filter is applied in the
 * three orthogonal planes (x y, x z, y z; the first is k1) and the results averaged.
 */
int radc_filter_gabor(const radc_image *in, const radc_gabor *gabor, int in_plane,
                      radc_padding padding, radc_image *out, char *err, size_t errlen);

#endif
