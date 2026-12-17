/* NIfTI-1 single-file reader, https://nifti.nimh.nih.gov/nifti-1 */
#include "radc/image.h"
#include "error.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#define HDR_SIZE 348
#define CHUNK 65536 /* divisible by every supported element size */

enum { DT_UINT8 = 2, DT_INT16 = 4, DT_INT32 = 8, DT_FLOAT32 = 16,
       DT_FLOAT64 = 64, DT_INT8 = 256, DT_UINT16 = 512, DT_UINT32 = 768 };

/* Unsigned integer of 'size' bytes, byte-reversed if 'swap'. */
static uint64_t load(const unsigned char *p, size_t size, int swap)
{
    unsigned char b[8];
    for (size_t i = 0; i < size; i++)
        b[i] = p[swap ? size - 1 - i : i];
    if (size == 1)
        return b[0];
    if (size == 2) {
        uint16_t v;
        memcpy(&v, b, sizeof v);
        return v;
    }
    if (size == 4) {
        uint32_t v;
        memcpy(&v, b, sizeof v);
        return v;
    }
    uint64_t v;
    memcpy(&v, b, sizeof v);
    return v;
}

static int load_i16(const unsigned char *p, int swap)
{
    return (int16_t)load(p, 2, swap);
}

static double load_f32(const unsigned char *p, int swap)
{
    uint32_t bits = (uint32_t)load(p, 4, swap);
    float v;
    memcpy(&v, &bits, sizeof v);
    return v;
}

static size_t type_size(int datatype)
{
    switch (datatype) {
    case DT_UINT8: case DT_INT8: return 1;
    case DT_INT16: case DT_UINT16: return 2;
    case DT_INT32: case DT_UINT32: case DT_FLOAT32: return 4;
    case DT_FLOAT64: return 8;
    default: return 0;
    }
}

static double load_voxel(const unsigned char *p, int datatype, int swap)
{
    uint64_t bits = load(p, type_size(datatype), swap);
    switch (datatype) {
    case DT_UINT8: return (uint8_t)bits;
    case DT_INT8: return (int8_t)bits;
    case DT_INT16: return (int16_t)bits;
    case DT_UINT16: return (uint16_t)bits;
    case DT_INT32: return (int32_t)bits;
    case DT_UINT32: return (uint32_t)bits;
    case DT_FLOAT32: return load_f32(p, swap);
    default: {
        double v;
        memcpy(&v, &bits, sizeof v);
        return v;
    }
    }
}

static int read_exact(gzFile f, unsigned char *buf, size_t n)
{
    return gzread(f, buf, (unsigned)n) == (int)n ? 0 : -1;
}

static int read_stream(gzFile f, const char *path, radc_image *img,
                       char *err, size_t errlen)
{
    unsigned char hdr[HDR_SIZE];
    unsigned char buf[CHUNK];

    if (read_exact(f, hdr, HDR_SIZE) != 0)
        return radc_fail(err, errlen, "%s: file is shorter than a NIfTI-1 header", path);

    int swap = load(hdr, 4, 0) != HDR_SIZE;
    if (swap && load(hdr, 4, 1) != HDR_SIZE)
        return radc_fail(err, errlen, "%s: not a NIfTI-1 file", path);
    if (memcmp(hdr + 344, "n+1", 4) != 0)
        return radc_fail(err, errlen, "%s: not a single-file NIfTI-1 (magic n+1)", path);

    int ndim = load_i16(hdr + 40, swap);
    if (ndim < 1 || ndim > 7)
        return radc_fail(err, errlen, "%s: invalid number of dimensions %d", path, ndim);

    size_t dim[3] = {1, 1, 1};
    for (int i = 1; i <= ndim; i++) {
        int d = load_i16(hdr + 40 + 2 * i, swap);
        if (d < 1)
            return radc_fail(err, errlen, "%s: invalid dimension %d", path, d);
        if (i <= 3)
            dim[i - 1] = (size_t)d;
        else if (d > 1)
            return radc_fail(err, errlen, "%s: only 3D images are supported", path);
    }

    int datatype = load_i16(hdr + 70, swap);
    size_t size = type_size(datatype);
    if (size == 0)
        return radc_fail(err, errlen, "%s: unsupported datatype %d", path, datatype);

    /* Each dimension is below 2^15, so the product fits in 64 bits. */
    uint64_t count = (uint64_t)dim[0] * dim[1] * dim[2];
    if (count > SIZE_MAX / sizeof(double))
        return radc_fail(err, errlen, "%s: image is too large", path);

    double offset = load_f32(hdr + 108, swap);
    if (!(offset >= HDR_SIZE && offset <= 1e9))
        return radc_fail(err, errlen, "%s: invalid vox_offset", path);
    for (size_t skip = (size_t)offset - HDR_SIZE; skip > 0;) {
        size_t n = skip < CHUNK ? skip : CHUNK;
        if (read_exact(f, buf, n) != 0)
            return radc_fail(err, errlen, "%s: truncated before voxel data", path);
        skip -= n;
    }

    double slope = load_f32(hdr + 112, swap);
    double inter = load_f32(hdr + 116, swap);
    int scale = isfinite(slope) && slope != 0.0;
    if (!isfinite(inter))
        inter = 0.0;

    double *data = malloc((size_t)count * sizeof *data);
    if (!data)
        return radc_fail(err, errlen, "%s: out of memory", path);

    for (size_t done = 0; done < count;) {
        size_t n = count - done < CHUNK / size ? (size_t)count - done : CHUNK / size;
        if (read_exact(f, buf, n * size) != 0) {
            free(data);
            return radc_fail(err, errlen, "%s: truncated voxel data", path);
        }
        for (size_t i = 0; i < n; i++) {
            double v = load_voxel(buf + i * size, datatype, swap);
            data[done + i] = scale ? slope * v + inter : v;
        }
        done += n;
    }

    img->nx = dim[0];
    img->ny = dim[1];
    img->nz = dim[2];
    for (int i = 0; i < 3; i++)
        img->spacing[i] = load_f32(hdr + 80 + 4 * i, swap); /* pixdim[1..3] */
    img->data = data;
    return 0;
}

int radc_image_read(const char *path, radc_image *img, char *err, size_t errlen)
{
    memset(img, 0, sizeof *img);
    gzFile f = gzopen(path, "rb"); /* also reads uncompressed files */
    if (!f)
        return radc_fail(err, errlen, "%s: cannot open", path);
    int status = read_stream(f, path, img, err, errlen);
    gzclose(f);
    return status;
}

void radc_image_free(radc_image *img)
{
    free(img->data);
    memset(img, 0, sizeof *img);
}
