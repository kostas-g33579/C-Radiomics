#ifndef RADC_BINDINGS_H
#define RADC_BINDINGS_H

#include <stddef.h>

/*
 * The whole pipeline behind one flat function, for use from other languages: only
 * numbers, arrays and strings cross the boundary. python/radc.py wraps it.
 *
 * image, mask   nx * ny * nz values, x fastest; a mask voxel is inside above 0.5.
 *               Neither array is changed.
 * sx, sy, sz    voxel spacing in mm.
 * settings      as radc_settings in radc/pipeline.h. "Not given" is NaN for a
 *               double (also log_sigma, log_cutoff and the gabor_ values), 0 for bin_number, ivh_bin_number and max_levels (default limit), -1 for
 *               max_pair_voxels (default limit) and laws_energy (no energy map), NULL for family, texture, filter, filter_dims, wavelet_family, wavelet_subband, pooling, laws_kernels, riesz_order,
 *               boundary and interpolation.
 * values, families, names, codes
 *               arrays of 'capacity' elements; capacity RADC_MAX_ROWS is enough.
 *
 * String ownership: every pointer written to families, names and codes refers to a
 * string with static storage in the library. The caller owns the three arrays, not
 * the strings: do not free or change them. They stay valid while the library is
 * loaded, also after later calls. There is no radc_ free function because the
 * library hands out no memory. A texture family string ends in the IBSI code of its
 * aggregation method ("glcm_3d_merged/IAZD").
 * count         number of rows written.
 * partial       set if a family or feature was skipped (CLI exit status 3).
 * log           notes, as the CLI writes to stderr; may be NULL.
 *
 * Returns 0, or -1 with the reason in 'err'.
 */
int radc_features(const double *image, const double *mask,
                  size_t nx, size_t ny, size_t nz, double sx, double sy, double sz,
                  const char *family, const char *texture, const char *filter,
                  int mean_support, double log_sigma, double log_cutoff,
                  const char *filter_dims, const char *boundary,
                  const char *wavelet_family, const char *wavelet_subband,
                  int wavelet_level, int rotation_invariant, const char *pooling,
                  const char *laws_kernels, int laws_energy,
                  double gabor_sigma, double gabor_lambda, double gabor_gamma,
                  double gabor_theta, double gabor_theta_step,
                  int simoncelli_level, const char *riesz_order,
                  int bin_number, double bin_size, double bin_min,
                  int bin_min_roi, double ivh_bin_size, int ivh_bin_number,
                  int round_intensities, double reseg_min,
                  double reseg_max, double reseg_sigma, double interpolate_spacing,
                  int interpolate_2d, const char *interpolation, int max_levels,
                  long long max_pair_voxels, size_t capacity, double *values,
                  const char **families, const char **names, const char **codes,
                  size_t *count, int *partial, char *log, size_t loglen,
                  char *err, size_t errlen);

/*
 * The Gabor response map alone, for tests: it can force the direct convolution.
 * 'image' and 'response' hold nx * ny * nz values, x fastest. 'orientations' is 0 for
 * the single 'theta'; 'pooling' is then NULL, else "average", "max" or "min".
 * 'filter_dims' is "2d" or "3d" and 'boundary' as for --boundary. Returns 0 or -1.
 */
int radc_gabor_response(const double *image, size_t nx, size_t ny, size_t nz,
                        double sx, double sy, double sz, double sigma, double lambda,
                        double gamma, double theta, int orientations, const char *pooling,
                        const char *filter_dims, const char *boundary, int direct,
                        double *response, char *err, size_t errlen);

#endif
