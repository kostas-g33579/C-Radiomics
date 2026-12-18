/* NIfTI-1 single-file reader, https://nifti.nimh.nih.gov/nifti-1 */
#include "radc/image.h"
#include "error.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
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
    radc_geometry *g = &img->geometry;
    g->units = hdr[123];
    g->qfac = load_f32(hdr + 76, swap);
    g->qform_code = load_i16(hdr + 252, swap);
    g->sform_code = load_i16(hdr + 254, swap);
    for (int i = 0; i < 3; i++) {
        g->quatern[i] = load_f32(hdr + 256 + 4 * i, swap);
        g->qoffset[i] = load_f32(hdr + 268 + 4 * i, swap);
        for (int j = 0; j < 4; j++)
            g->srow[i][j] = load_f32(hdr + 280 + 16 * i + 4 * j, swap);
    }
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

/* Stores 'size' bytes of v in the byte order of this machine. */
static void store(unsigned char *p, const void *v, size_t size)
{
    memcpy(p, v, size);
}

static void store_i16(unsigned char *p, int v)
{
    int16_t x = (int16_t)v;
    store(p, &x, sizeof x);
}

static void store_f32(unsigned char *p, double v)
{
    float x = (float)v;
    store(p, &x, sizeof x);
}

/* 'gz' or 'raw' is set, the other NULL. */
static int write_exact(gzFile gz, FILE *raw, const unsigned char *buf, size_t n)
{
    if (gz)
        return gzwrite(gz, buf, (unsigned)n) == (int)n ? 0 : -1;
    return fwrite(buf, 1, n, raw) == n ? 0 : -1;
}

int radc_image_write(const char *path, const radc_image *img, int float64,
                     char *err, size_t errlen)
{
    size_t dim[3] = {img->nx, img->ny, img->nz};
    for (int a = 0; a < 3; a++)
        if (dim[a] < 1 || dim[a] > INT16_MAX)
            return radc_fail(err, errlen, "%s: NIfTI-1 cannot hold this image size", path);

    unsigned char hdr[HDR_SIZE + 4] = {0}; /* 4 bytes: no extensions */
    int32_t header_size = HDR_SIZE;
    store(hdr, &header_size, 4);
    store_i16(hdr + 40, 3);
    for (int a = 0; a < 7; a++)
        store_i16(hdr + 42 + 2 * a, a < 3 ? (int)dim[a] : 1);
    store_i16(hdr + 70, float64 ? DT_FLOAT64 : DT_FLOAT32);
    store_i16(hdr + 72, float64 ? 64 : 32);
    const radc_geometry *g = &img->geometry;
    store_f32(hdr + 76, g->qfac);
    for (int a = 0; a < 3; a++)
        store_f32(hdr + 80 + 4 * a, img->spacing[a]);
    store_f32(hdr + 108, HDR_SIZE + 4); /* vox_offset */
    store_f32(hdr + 112, 1.0);          /* scl_slope */
    hdr[123] = (unsigned char)g->units;
    store_i16(hdr + 252, g->qform_code);
    store_i16(hdr + 254, g->sform_code);
    for (int a = 0; a < 3; a++) {
        store_f32(hdr + 256 + 4 * a, g->quatern[a]);
        store_f32(hdr + 268 + 4 * a, g->qoffset[a]);
        for (int j = 0; j < 4; j++)
            store_f32(hdr + 280 + 16 * a + 4 * j, g->srow[a][j]);
    }
    memcpy(hdr + 344, "n+1", 4);

    size_t length = strlen(path);
    int zipped = length > 3 && strcmp(path + length - 3, ".gz") == 0;
    gzFile gz = zipped ? gzopen(path, "wb") : NULL;
    FILE *raw = zipped ? NULL : fopen(path, "wb");
    if (!gz && !raw)
        return radc_fail(err, errlen, "%s: cannot write", path);

    unsigned char buf[CHUNK];
    size_t size = float64 ? 8 : 4;
    size_t count = dim[0] * dim[1] * dim[2];
    int status = write_exact(gz, raw, hdr, sizeof hdr);
    for (size_t done = 0; status == 0 && done < count;) {
        size_t n = count - done < CHUNK / size ? count - done : CHUNK / size;
        for (size_t i = 0; i < n; i++) {
            if (float64)
                store(buf + i * size, &img->data[done + i], size);
            else
                store_f32(buf + i * size, img->data[done + i]);
        }
        status = write_exact(gz, raw, buf, n * size);
        done += n;
    }
    if (gz ? gzclose(gz) != Z_OK : fclose(raw) != 0)
        status = -1;
    if (status != 0)
        return radc_fail(err, errlen, "%s: write failed", path);
    return 0;
}

void radc_geometry_regrid(radc_geometry *g, const double spacing[3],
                          const double first[3], const double step[3])
{
    /* Offset of the new first voxel along the old axes, in mm. */
    double b = g->quatern[0], c = g->quatern[1], d = g->quatern[2];
    double a = sqrt(fmax(0.0, 1.0 - b * b - c * c - d * d));
    const double r[3][3] = {
        {a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)},
        {2 * (b * c + a * d), a * a + c * c - b * b - d * d, 2 * (c * d - a * b)},
        {2 * (b * d - a * c), 2 * (c * d + a * b), a * a + d * d - b * b - c * c}};
    for (int row = 0; row < 3; row++) {
        for (int axis = 0; axis < 3; axis++) {
            double flip = axis == 2 && g->qfac < 0 ? -1.0 : 1.0;
            g->qoffset[row] += r[row][axis] * fabs(spacing[axis]) * flip * first[axis];
            g->srow[row][3] += g->srow[row][axis] * first[axis];
            g->srow[row][axis] *= step[axis];
        }
    }
}

void radc_image_free(radc_image *img)
{
    free(img->data);
    memset(img, 0, sizeof *img);
}
