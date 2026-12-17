#include "radc/image.h"
#include "error.h"

#include <math.h>
#include <stdlib.h>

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
