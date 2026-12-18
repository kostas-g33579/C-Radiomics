/* Definitions: IBSI reference manual, local intensity features (9ST6). */
#include "radc/local.h"
#include "error.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

/* Radius in mm of the sphere of 1 cm3 (VJGA). */
#define RADIUS 6.2035049089940009
/* More voxels than this along an axis would make the sphere enormous. */
#define MAX_REACH 1000

void radc_local_reach(const double spacing[3], size_t reach[3])
{
    for (int a = 0; a < 3; a++) {
        double s = fabs(spacing[a]);
        double n = s > 0.0 && isfinite(s) ? floor(RADIUS / s + 1e-9) : 0.0;
        reach[a] = n < MAX_REACH ? (size_t)n : MAX_REACH;
    }
}

/* The x offsets -half..half of the sphere in the row at (dy, dz). */
typedef struct {
    long dy, dz, half;
} span;

int radc_local_compute(const radc_image *img, const radc_image *intensity,
                       radc_local *out, char *err, size_t errlen)
{
    size_t nx = img->nx, ny = img->ny, nz = img->nz, total = nx * ny * nz;
    if (intensity->nx != nx || intensity->ny != ny || intensity->nz != nz)
        return radc_fail(err, errlen, "local intensity: image and mask differ in size");
    double s[3];
    for (int a = 0; a < 3; a++) {
        s[a] = fabs(img->spacing[a]);
        if (!(s[a] >= RADIUS / MAX_REACH) || !isfinite(s[a]))
            return radc_fail(err, errlen, "local intensity: no usable voxel spacing");
    }
    size_t reach[3];
    radc_local_reach(img->spacing, reach);
    long ry = (long)reach[1], rz = (long)reach[2]; /* x has its own width per span */

    span *spans = malloc((2 * reach[1] + 1) * (2 * reach[2] + 1) * sizeof *spans);
    /* Running sums and counts along x, one extra entry per row. */
    double *sum = malloc((total + ny * nz) * sizeof *sum);
    size_t *count = malloc((total + ny * nz) * sizeof *count);
    if (!spans || !sum || !count) {
        free(spans);
        free(sum);
        free(count);
        return radc_fail(err, errlen, "local intensity: out of memory");
    }

    size_t n_spans = 0;
    for (long dz = -rz; dz <= rz; dz++)
        for (long dy = -ry; dy <= ry; dy++) {
            double y = (double)dy * s[1], z = (double)dz * s[2];
            double left = RADIUS * RADIUS * (1 + 1e-12) - y * y - z * z;
            if (left < 0.0)
                continue;
            spans[n_spans++] = (span){dy, dz, (long)floor(sqrt(left) / s[0] + 1e-9)};
        }

    for (size_t row = 0; row < ny * nz; row++) {
        double *rs = sum + row * (nx + 1);
        size_t *rc = count + row * (nx + 1);
        rs[0] = 0.0;
        rc[0] = 0;
        for (size_t x = 0; x < nx; x++) {
            double v = img->data[row * nx + x];
            rs[x + 1] = rs[x] + (isfinite(v) ? v : 0.0);
            rc[x + 1] = rc[x] + (isfinite(v) ? 1 : 0);
        }
    }

    double highest = -INFINITY, local = NAN, global = NAN;
    for (size_t i = 0; i < total; i++) {
        if (!(intensity->data[i] > 0.5))
            continue;
        long x = (long)(i % nx), y = (long)(i / nx % ny), z = (long)(i / nx / ny);
        double around = 0.0;
        size_t n = 0;
        for (size_t k = 0; k < n_spans; k++) {
            long yy = y + spans[k].dy, zz = z + spans[k].dz;
            if (yy < 0 || yy >= (long)ny || zz < 0 || zz >= (long)nz)
                continue;
            long first = x - spans[k].half < 0 ? 0 : x - spans[k].half;
            long last = x + spans[k].half < (long)nx - 1 ? x + spans[k].half : (long)nx - 1;
            size_t at = ((size_t)zz * ny + (size_t)yy) * (nx + 1);
            around += sum[at + (size_t)last + 1] - sum[at + (size_t)first];
            n += count[at + (size_t)last + 1] - count[at + (size_t)first];
        }
        double mean = n ? around / (double)n : NAN;
        global = fmax(global, mean); /* fmax ignores a NaN argument */
        /* Local peak: around the brightest ROI voxel; the highest mean of ties. */
        if (img->data[i] > highest) {
            highest = img->data[i];
            local = mean;
        } else if (img->data[i] == highest) {
            local = fmax(local, mean);
        }
    }

    out->local_intensity_peak = local;
    out->global_intensity_peak = global;
    free(spans);
    free(sum);
    free(count);
    return 0;
}
