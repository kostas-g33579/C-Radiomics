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
