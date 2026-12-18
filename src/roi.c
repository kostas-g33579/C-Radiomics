#include "radc/image.h"
#include "error.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

void radc_image_round(radc_image *img)
{
    size_t total = img->nx * img->ny * img->nz;
    for (size_t i = 0; i < total; i++)
        img->data[i] = round(img->data[i]);
}

int radc_resegment(const radc_image *img, const radc_image *mask, double min, double max,
                   radc_image *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    if (img->nx != mask->nx || img->ny != mask->ny || img->nz != mask->nz)
        return radc_fail(err, errlen, "image and mask differ in size");
    if (!(min <= max))
        return radc_fail(err, errlen, "re-segmentation range is empty");

    size_t total = img->nx * img->ny * img->nz;
    double *data = malloc((total + 1) * sizeof *data);
    if (!data)
        return radc_fail(err, errlen, "out of memory");
    size_t kept = 0;
    for (size_t i = 0; i < total; i++) {
        int inside = mask->data[i] > 0.5;
        if (inside && !isfinite(img->data[i])) {
            free(data);
            return radc_fail(err, errlen, "image has a NaN or infinite value in the ROI");
        }
        data[i] = inside && img->data[i] >= min && img->data[i] <= max;
        kept += data[i] > 0.5;
    }
    if (kept == 0) {
        free(data);
        return radc_fail(err, errlen, "no voxel is left after re-segmentation");
    }
    *out = *mask;
    out->data = data;
    return 0;
}

int radc_outlier_bounds(const radc_image *img, const radc_image *mask, double sigmas,
                        double *min, double *max, char *err, size_t errlen)
{
    if (img->nx != mask->nx || img->ny != mask->ny || img->nz != mask->nz)
        return radc_fail(err, errlen, "image and mask differ in size");
    size_t total = img->nx * img->ny * img->nz, n = 0;
    double mean = 0.0, sum = 0.0;
    for (size_t i = 0; i < total; i++)
        if (mask->data[i] > 0.5) {
            if (!isfinite(img->data[i]))
                return radc_fail(err, errlen, "image has a NaN or infinite value in the ROI");
            mean += img->data[i];
            n++;
        }
    if (n == 0)
        return radc_fail(err, errlen, "mask has no voxel above 0.5");
    mean /= (double)n;
    for (size_t i = 0; i < total; i++)
        if (mask->data[i] > 0.5)
            sum += (img->data[i] - mean) * (img->data[i] - mean);
    double deviation = sqrt(sum / (double)n);
    *min = mean - sigmas * deviation;
    *max = mean + sigmas * deviation;
    return 0;
}

/* Moves the box [low, low + size) of 'img' to the front of its data. */
static void keep_box(radc_image *img, const size_t low[3], const size_t size[3])
{
    size_t k = 0;
    for (size_t z = 0; z < size[2]; z++)
        for (size_t y = 0; y < size[1]; y++) {
            /* The target never lies behind the source, so a forward copy is safe. */
            size_t from = ((low[2] + z) * img->ny + low[1] + y) * img->nx + low[0];
            memmove(img->data + k, img->data + from, size[0] * sizeof *img->data);
            k += size[0];
        }
    img->nx = size[0];
    img->ny = size[1];
    img->nz = size[2];
}

void radc_image_crop(radc_image *img, radc_image *mask, const size_t margin[3])
{
    if (img->nx != mask->nx || img->ny != mask->ny || img->nz != mask->nz)
        return;
    size_t total = mask->nx * mask->ny * mask->nz;
    size_t low[3] = {mask->nx, mask->ny, mask->nz}, high[3] = {0, 0, 0};
    int found = 0;
    for (size_t i = 0; i < total; i++) {
        if (!(mask->data[i] > 0.5))
            continue;
        const size_t at[3] = {i % mask->nx, i / mask->nx % mask->ny,
                              i / mask->nx / mask->ny};
        for (int a = 0; a < 3; a++) {
            low[a] = at[a] < low[a] ? at[a] : low[a];
            high[a] = at[a] > high[a] ? at[a] : high[a];
        }
        found = 1;
    }
    if (!found)
        return;
    const size_t dim[3] = {mask->nx, mask->ny, mask->nz};
    size_t size[3];
    for (int a = 0; a < 3; a++) {
        low[a] = low[a] > margin[a] ? low[a] - margin[a] : 0;
        high[a] = dim[a] - 1 - high[a] > margin[a] ? high[a] + margin[a] : dim[a] - 1;
        size[a] = high[a] - low[a] + 1;
    }
    const double first[3] = {(double)low[0], (double)low[1], (double)low[2]};
    const double step[3] = {1, 1, 1};
    radc_geometry_regrid(&img->geometry, img->spacing, first, step);
    radc_geometry_regrid(&mask->geometry, mask->spacing, first, step);
    keep_box(img, low, size);
    keep_box(mask, low, size);
}

int radc_roi_extract(const radc_image *img, const radc_image *mask,
                     double **values, size_t *n, char *err, size_t errlen)
{
    *values = NULL;
    *n = 0;
    if (img->nx != mask->nx || img->ny != mask->ny || img->nz != mask->nz)
        return radc_fail(err, errlen, "image is %zux%zux%zu but mask is %zux%zux%zu",
                         img->nx, img->ny, img->nz, mask->nx, mask->ny, mask->nz);

    size_t total = img->nx * img->ny * img->nz;
    size_t count = 0;
    for (size_t i = 0; i < total; i++)
        count += mask->data[i] > 0.5;
    if (count == 0)
        return radc_fail(err, errlen, "mask has no voxel above 0.5");

    double *out = malloc(count * sizeof *out);
    if (!out)
        return radc_fail(err, errlen, "out of memory");

    size_t k = 0;
    for (size_t i = 0; i < total; i++) {
        if (!(mask->data[i] > 0.5))
            continue;
        if (!isfinite(img->data[i])) {
            free(out);
            return radc_fail(err, errlen, "image has a NaN or infinite value in the ROI");
        }
        out[k++] = img->data[i];
    }
    *values = out;
    *n = count;
    return 0;
}

int radc_roi_volume(const radc_image *mask, const int *levels, size_t n,
                    int *volume, char *err, size_t errlen)
{
    size_t total = mask->nx * mask->ny * mask->nz;
    size_t k = 0;
    for (size_t i = 0; i < total; i++) {
        if (!(mask->data[i] > 0.5)) {
            volume[i] = 0;
            continue;
        }
        if (k == n)
            return radc_fail(err, errlen, "mask has more voxels than there are grey levels");
        volume[i] = levels[k++];
    }
    if (k != n)
        return radc_fail(err, errlen, "mask has fewer voxels than there are grey levels");
    return 0;
}
