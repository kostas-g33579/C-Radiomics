#include <stdio.h>
#include "radc/bindings.h"
#include "radc/filter.h"
#include "radc/pipeline.h"
#include "error.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Copies an array into an image the pipeline may change. */
static int copy_image(const double *data, size_t nx, size_t ny, size_t nz,
                      double sx, double sy, double sz, radc_image *out)
{
    size_t total = nx * ny * nz;
    out->data = malloc(total * sizeof *out->data);
    if (!out->data)
        return -1;
    memcpy(out->data, data, total * sizeof *out->data);
    out->nx = nx;
    out->ny = ny;
    out->nz = nz;
    out->spacing[0] = sx;
    out->spacing[1] = sy;
    out->spacing[2] = sz;
    return 0;
}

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
                  char *err, size_t errlen)
{
    if (!image || !mask || !values || !families || !names || !codes || !count || !partial)
        return radc_fail(err, errlen, "a required pointer is NULL");
    *count = 0;
    *partial = 0;
    if (log && loglen)
        log[0] = '\0';
    /* The same bound on a side as in a NIfTI file, so the product cannot overflow. */
    if (nx < 1 || ny < 1 || nz < 1 || nx > INT16_MAX || ny > INT16_MAX || nz > INT16_MAX ||
        nx * ny > SIZE_MAX / sizeof(double) / nz)
        return radc_fail(err, errlen, "invalid image size %zu x %zu x %zu", nx, ny, nz);

    radc_settings s;
    radc_settings_default(&s);
    s.family = family;
    s.texture = texture;
    s.filter = filter;
    s.mean_support = mean_support;
    s.log_sigma = log_sigma;
    s.log_cutoff = log_cutoff;
    s.filter_dims = filter_dims;
    s.wavelet_family = wavelet_family;
    s.wavelet_subband = wavelet_subband;
    s.wavelet_level = wavelet_level;
    s.rotation_invariant = rotation_invariant != 0;
    s.pooling = pooling;
    s.laws_kernels = laws_kernels;
    s.laws_energy = laws_energy;
    s.gabor_sigma = gabor_sigma;
    s.gabor_lambda = gabor_lambda;
    s.gabor_gamma = gabor_gamma;
    s.gabor_theta = gabor_theta;
    s.gabor_theta_step = gabor_theta_step;
    s.simoncelli_level = simoncelli_level;
    s.riesz_order = riesz_order;
    s.boundary = boundary;
    s.bins = bin_number;
    s.width = bin_size;
    s.minimum = bin_min;
    s.roi_minimum = bin_min_roi != 0;
    s.ivh_width = ivh_bin_size;
    s.ivh_bins = ivh_bin_number;
    s.round = round_intensities != 0;
    s.reseg_min = reseg_min;
    s.reseg_max = reseg_max;
    s.reseg_sigma = reseg_sigma;
    s.spacing = interpolate_spacing;
    s.in_plane = interpolate_2d != 0;
    s.interpolation = interpolation;
    if (max_levels != 0)
        s.max_levels = max_levels;
    if (max_pair_voxels >= 0)
        s.max_pair_voxels = (size_t)max_pair_voxels;

    radc_image img = {0}, roi = {0};
    radc_table *table = malloc(sizeof *table);
    int status = -1;
    if (!table || copy_image(image, nx, ny, nz, sx, sy, sz, &img) != 0 ||
        copy_image(mask, nx, ny, nz, sx, sy, sz, &roi) != 0) {
        radc_fail(err, errlen, "out of memory");
    } else if (radc_run(&img, &roi, &s, table, partial, log, loglen, err, errlen) == 0) {
        if (table->count > capacity) {
            radc_fail(err, errlen, "%zu features do not fit into %zu places",
                      table->count, capacity);
        } else {
            for (size_t i = 0; i < table->count; i++) {
                values[i] = table->row[i].value;
                families[i] = table->row[i].family;
                names[i] = table->row[i].name;
                codes[i] = table->row[i].code;
            }
            *count = table->count;
            status = 0;
        }
    }

    free(table);
    radc_image_free(&img);
    radc_image_free(&roi);
    return status;
}

int radc_gabor_response(const double *image, size_t nx, size_t ny, size_t nz,
                        double sx, double sy, double sz, double sigma, double lambda,
                        double gamma, double theta, int orientations, const char *pooling,
                        const char *filter_dims, const char *boundary, int direct,
                        double *response, char *err, size_t errlen)
{
    static const char *const PADDINGS[] = {"zero", "nearest", "periodic", "mirror"};
    static const char *const POOLINGS[] = {"average", "max", "min"};
    radc_gabor g = {sigma, lambda, gamma, theta, orientations, RADC_POOL_NONE, direct};
    int padding = 0;
    while (padding < 4 && strcmp(boundary, PADDINGS[padding]) != 0)
        padding++;
    for (int k = 0; pooling && k < 3; k++)
        if (strcmp(pooling, POOLINGS[k]) == 0)
            g.pooling = (radc_pooling)(RADC_POOL_AVERAGE + k);
    if (padding == 4) {
        snprintf(err, errlen, "unknown boundary mode");
        return -1;
    }
    radc_image in = {nx, ny, nz, {sx, sy, sz}, (double *)image, {0}}, out;
    if (radc_filter_gabor(&in, &g, strcmp(filter_dims, "2d") == 0, (radc_padding)padding,
                          &out, err, errlen) != 0)
        return -1;
    memcpy(response, out.data, nx * ny * nz * sizeof *response);
    radc_image_free(&out);
    return 0;
}
