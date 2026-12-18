/* Unit tests for what the digital phantom does not exercise. */
#include "fft_convolve.h"
#include "mesh.h"
#include "padding.h"
#include "radc/bindings.h"
#include "radc/discretise.h"
#include "radc/filter.h"
#include "radc/pipeline.h"
#include "radc/glcm.h"
#include "radc/gldzm.h"
#include "radc/glrlm.h"
#include "radc/glszm.h"
#include "radc/histogram.h"
#include "radc/image.h"
#include "radc/intensity.h"
#include "radc/ivh.h"
#include "radc/interpolate.h"
#include "radc/local.h"
#include "radc/morphology.h"
#include "radc/ngldm.h"
#include "radc/ngtdm.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures;

#define CHECK(cond)                                                   \
    do {                                                              \
        if (!(cond)) {                                                \
            printf("%s:%d: failed: %s\n", __FILE__, __LINE__, #cond); \
            failures++;                                               \
        }                                                             \
    } while (0)

static int near(double a, double b) { return fabs(a - b) < 1e-9; }

/* Stores 'size' bytes of v, reversed if 'swap'. */
static void put(unsigned char *p, const void *v, size_t size, int swap)
{
    for (size_t i = 0; i < size; i++)
        p[i] = ((const unsigned char *)v)[swap ? size - 1 - i : i];
}

static void put_i16(unsigned char *p, int16_t v, int swap) { put(p, &v, 2, swap); }
static void put_f32(unsigned char *p, float v, int swap) { put(p, &v, 4, swap); }

/* Writes an uncompressed n x 1 x 1 NIfTI-1 file with a 4 byte gap after the header. */
static void write_nii(const char *path, int16_t datatype, const void *data, size_t size,
                      int16_t n, int16_t nt, float slope, float inter, int swap)
{
    unsigned char h[356] = {0};
    int32_t hdr_size = 348;
    put(h, &hdr_size, 4, swap);
    int16_t dim[5] = {(int16_t)(nt > 1 ? 4 : 3), n, 1, 1, nt};
    for (int i = 0; i < 5; i++)
        put_i16(h + 40 + 2 * i, dim[i], swap);
    put_i16(h + 70, datatype, swap);
    for (int i = 0; i < 3; i++)
        put_f32(h + 80 + 4 * i, (float)(i + 1), swap);
    put_f32(h + 108, 356.0f, swap);
    put_f32(h + 112, slope, swap);
    put_f32(h + 116, inter, swap);
    memcpy(h + 344, "n+1", 4);

    FILE *f = fopen(path, "wb");
    if (!f)
        exit(1);
    fwrite(h, 1, sizeof h, f);
    for (int16_t i = 0; i < n; i++) {
        unsigned char v[8];
        put(v, (const unsigned char *)data + (size_t)i * size, size, swap);
        fwrite(v, 1, size, f);
    }
    fclose(f);
}

static void check_read(int16_t datatype, const void *data, size_t size,
                       double first, double second)
{
    for (int swap = 0; swap < 2; swap++) {
        radc_image img;
        char err[256] = "";
        write_nii("t.nii", datatype, data, size, 2, 1, 0.0f, 0.0f, swap);
        CHECK(radc_image_read("t.nii", &img, err, sizeof err) == 0);
        if (!img.data)
            continue;
        CHECK(img.nx == 2 && img.ny == 1 && img.nz == 1);
        CHECK(near(img.spacing[0], 1) && near(img.spacing[2], 3));
        CHECK(img.data[0] == first && img.data[1] == second);
        radc_image_free(&img);
    }
}

static void test_reader(void)
{
    uint8_t u8[] = {0, 200};
    int8_t i8[] = {-100, 100};
    int16_t i16[] = {-30000, 30000};
    uint16_t u16[] = {1, 60000};
    int32_t i32[] = {-2000000000, 7};
    uint32_t u32[] = {4000000000u, 7};
    float f32[] = {-1.5f, 2.25f};
    double f64[] = {-1e100, 3.125};

    check_read(2, u8, 1, 0, 200);
    check_read(256, i8, 1, -100, 100);
    check_read(4, i16, 2, -30000, 30000);
    check_read(512, u16, 2, 1, 60000);
    check_read(8, i32, 4, -2000000000.0, 7);
    check_read(768, u32, 4, 4000000000.0, 7);
    check_read(16, f32, 4, -1.5, 2.25);
    check_read(64, f64, 8, -1e100, 3.125);

    radc_image img;
    char err[256] = "";

    write_nii("t.nii", 4, i16, 2, 2, 1, 2.0f, 10.0f, 0);
    CHECK(radc_image_read("t.nii", &img, err, sizeof err) == 0);
    CHECK(img.data && img.data[0] == -59990 && img.data[1] == 60010);
    radc_image_free(&img);

    write_nii("t.nii", 4, i16, 2, 2, 2, 0.0f, 0.0f, 0); /* 4D */
    CHECK(radc_image_read("t.nii", &img, err, sizeof err) == -1 && err[0]);

    write_nii("t.nii", 128, i16, 2, 2, 1, 0.0f, 0.0f, 0); /* RGB */
    CHECK(radc_image_read("t.nii", &img, err, sizeof err) == -1);

    write_nii("t.nii", 64, i16, 2, 2, 1, 0.0f, 0.0f, 0); /* truncated */
    CHECK(radc_image_read("t.nii", &img, err, sizeof err) == -1);

    CHECK(radc_image_read("missing.nii", &img, err, sizeof err) == -1);
    remove("t.nii");
}

static void test_roi(void)
{
    double a[] = {1, 2, 3}, m[] = {1, 0, 0.6}, zero[] = {0, 0, 0};
    radc_image img = {3, 1, 1, {1, 1, 1}, a, {0}};
    radc_image mask = {3, 1, 1, {1, 1, 1}, m, {0}};
    radc_image empty = {3, 1, 1, {1, 1, 1}, zero, {0}};
    radc_image other = {1, 3, 1, {1, 1, 1}, m, {0}};
    double *values;
    size_t n;
    char err[256];

    CHECK(radc_roi_extract(&img, &mask, &values, &n, err, sizeof err) == 0);
    CHECK(n == 2 && values && values[0] == 1 && values[1] == 3);
    free(values);
    CHECK(radc_roi_extract(&img, &empty, &values, &n, err, sizeof err) == -1);
    CHECK(radc_roi_extract(&img, &other, &values, &n, err, sizeof err) == -1);
}

static void test_resegment(void)
{
    double a[] = {-501, -500, 400, 401}, m[] = {1, 1, 1, 1};
    radc_image img = {4, 1, 1, {1, 1, 1}, a, {0}};
    radc_image mask = {4, 1, 1, {1, 1, 1}, m, {0}};
    radc_image out;
    char err[256];

    /* The bounds are included; the mask itself is not changed. */
    CHECK(radc_resegment(&img, &mask, -500, 400, &out, err, sizeof err) == 0);
    CHECK(out.data && out.data[0] == 0 && out.data[1] == 1 && out.data[2] == 1 &&
          out.data[3] == 0 && m[0] == 1);
    radc_image_free(&out);
    CHECK(radc_resegment(&img, &mask, -INFINITY, -500, &out, err, sizeof err) == 0);
    CHECK(out.data && out.data[0] == 1 && out.data[2] == 0);
    radc_image_free(&out);
    CHECK(radc_resegment(&img, &mask, 500, 600, &out, err, sizeof err) == -1);
    CHECK(radc_resegment(&img, &mask, 1, 0, &out, err, sizeof err) == -1);

    double half[] = {-2.5, -2.4, 2.4, 2.5};
    radc_image r = {4, 1, 1, {1, 1, 1}, half, {0}};
    radc_image_round(&r);
    CHECK(half[0] == -3 && half[1] == -2 && half[2] == 2 && half[3] == 3);
}

static void test_interpolate(void)
{
    double a[] = {0, 10, 20, 30};
    radc_image img = {4, 1, 1, {3, 1, 1}, a, {0}}, out;
    const double spacing[3] = {2, 1, 1};
    char err[256];

    /* 4 voxels of 3 mm give 6 of 2 mm, centred: the first lies before voxel 0. */
    CHECK(radc_interpolate(&img, spacing, RADC_LINEAR, &out, err, sizeof err) == 0);
    CHECK(out.nx == 6 && out.spacing[0] == 2);
    CHECK(out.data && near(out.data[0], 0) && near(out.data[1], 5)); /* at position 0.5 */
    CHECK(out.data && near(out.data[5], 30));
    radc_image_free(&out);

    /* The spline passes through the voxel values when the grid does not change. */
    const double same[3] = {3, 1, 1};
    CHECK(radc_interpolate(&img, same, RADC_CUBIC_SPLINE, &out, err, sizeof err) == 0);
    CHECK(out.nx == 4 && out.data && out.data[2] == 20);
    radc_image_free(&out);

    double m[] = {0.49, 0.5, 0.4999999999999, 0.7};
    radc_image mask = {4, 1, 1, {1, 1, 1}, m, {0}};
    radc_mask_threshold(&mask);
    CHECK(m[0] == 0 && m[1] == 1 && m[2] == 1 && m[3] == 1);

    const double bad[3] = {0, 1, 1};
    CHECK(radc_interpolate(&img, bad, RADC_LINEAR, &out, err, sizeof err) == -1);
}

static void test_bindings(void)
{
    double image[] = {1, 2, 3, 4}, mask[] = {1, 1, 1, 0};
    double values[RADC_MAX_ROWS];
    const char *families[RADC_MAX_ROWS], *names[RADC_MAX_ROWS], *codes[RADC_MAX_ROWS];
    size_t count;
    int partial;
    char err[256] = "", log[RADC_LOG_SIZE];

#define FEATURES(capacity, bins, log_size)                                            \
    radc_features(image, mask, 4, 1, 1, 1, 1, 1, "intensity_histogram", NULL, NULL, 0, NAN, NAN, NULL, NULL, NULL, NULL, 0, 0, NULL, NULL, -1, NAN, NAN, NAN, NAN, NAN, 0, NULL, bins, NAN,    \
                  NAN, 0, NAN, 0, 0, NAN, NAN, NAN, NAN, 0, NULL, 0, -1, capacity, values,    \
                  families, names, codes, &count, &partial, log, log_size, err,       \
                  sizeof err)
    CHECK(FEATURES(RADC_MAX_ROWS, 3, sizeof log) == 0);
    CHECK(count == 23 && !partial && strcmp(codes[0], "X6K6") == 0 && near(values[0], 2));
    CHECK(strcmp(families[0], "intensity_histogram") == 0 && strcmp(names[0], "mean") == 0);
    CHECK(strstr(log, "fixed bin number 3") != NULL);
    CHECK(FEATURES(22, 3, sizeof log) == -1 && count == 0);
    CHECK(FEATURES(RADC_MAX_ROWS, 0, sizeof log) == -1 && strstr(err, "bin") != NULL);
    CHECK(FEATURES(RADC_MAX_ROWS, 3, 8) == 0 && strlen(log) == 7); /* cut, not overrun */
#undef FEATURES
}

static void test_crop(void)
{
    /* 4 x 3 x 2 image holding its own indices; the ROI spans x 1..2, y 1..2, z 1. */
    double v[24], m[24] = {0};
    for (int i = 0; i < 24; i++)
        v[i] = i;
    m[12 + 4 + 1] = m[12 + 8 + 2] = 1;
    radc_image img = {4, 3, 2, {1, 1, 1}, v, {0}}, mask = {4, 3, 2, {1, 1, 1}, m, {0}};
    const size_t none_kept[3] = {0, 0, 0}, wide[3] = {9, 0, 0};
    radc_image_crop(&img, &mask, none_kept);
    CHECK(img.nx == 2 && img.ny == 2 && img.nz == 1 && mask.nx == 2);
    CHECK(v[0] == 17 && v[1] == 18 && v[2] == 21 && v[3] == 22);
    CHECK(m[0] == 1 && m[1] == 0 && m[2] == 0 && m[3] == 1);

    double none[24] = {0};
    radc_image whole = {4, 3, 2, {1, 1, 1}, v, {0}}, empty = {4, 3, 2, {1, 1, 1}, none, {0}};
    radc_image_crop(&whole, &empty, none_kept);
    CHECK(whole.nx == 4 && empty.nz == 2);

    /* A margin wider than the image stops at its border. */
    double v2[] = {0, 1, 2, 3}, m2[] = {0, 1, 0, 0};
    radc_image img2 = {4, 1, 1, {1, 1, 1}, v2, {0}}, mask2 = {4, 1, 1, {1, 1, 1}, m2, {0}};
    radc_image_crop(&img2, &mask2, wide);
    CHECK(img2.nx == 4 && m2[1] == 1);
}

static void test_local(void)
{
    /* Voxels of 4 mm: the sphere (radius 6.2 mm) holds the centre, its 6 face
       neighbours (4 mm) and no diagonal one in the same plane beyond 5.7 mm. */
    double v[] = {9, 1, 1, 1, 5};
    double m[] = {0, 1, 1, 1, 0};
    radc_image img = {5, 1, 1, {4, 4, 4}, v, {0}}, mask = {5, 1, 1, {4, 4, 4}, m, {0}};
    radc_local f;
    char err[256];

    /* The ROI is voxels 1..3, all 1: the ties are settled by the highest mean,
       and voxels outside the ROI (9 and 5) take part in it. */
    CHECK(radc_local_compute(&img, &mask, &f, err, sizeof err) == 0);
    CHECK(near(f.local_intensity_peak, 11.0 / 3.0));
    CHECK(near(f.global_intensity_peak, 11.0 / 3.0));

    v[2] = 2; /* one brightest voxel: its own neighbourhood only */
    CHECK(radc_local_compute(&img, &mask, &f, err, sizeof err) == 0);
    CHECK(near(f.local_intensity_peak, 4.0 / 3.0));
    CHECK(near(f.global_intensity_peak, 4.0)); /* around voxel 1: 9, 1, 2 */

    v[0] = NAN; /* left out of the mean, not spread over it */
    CHECK(radc_local_compute(&img, &mask, &f, err, sizeof err) == 0);
    CHECK(near(f.global_intensity_peak, 8.0 / 3.0));

    size_t reach[3];
    radc_local_reach(img.spacing, reach);
    CHECK(reach[0] == 1 && reach[1] == 1 && reach[2] == 1);
    img.spacing[0] = 0;
    CHECK(radc_local_compute(&img, &mask, &f, err, sizeof err) == -1);
}

static void test_ivh(void)
{
    radc_ivh f;
    radc_ivh_range g;
    char err[256];

    /* The digital phantom's intensities: 50 x 1, 3, 16 x 4, 7 x 6. */
    double v[74];
    for (int i = 0; i < 74; i++)
        v[i] = i < 50 ? 1 : i == 50 ? 3 : i < 67 ? 4 : 6;
    CHECK(radc_ivh_discrete(v, 74, NAN, NAN, &f, &g, err, sizeof err) == 0);
    CHECK(g.low == 1 && g.high == 6 && g.step == 1);
    CHECK(near(f.volume_at_intensity_fraction_10, 24.0 / 74.0));
    CHECK(near(f.volume_at_intensity_fraction_90, 7.0 / 74.0));
    CHECK(f.intensity_at_volume_fraction_10 == 5 && f.intensity_at_volume_fraction_90 == 2);

    /* Re-segmentation bounds widen G beyond the data. */
    CHECK(radc_ivh_discrete(v, 74, 0, 10, &f, &g, err, sizeof err) == 0);
    CHECK(near(f.volume_at_intensity_fraction_90, 0) && g.high == 10);

    /* Bins of width 2 from 0: centres 1, 3, 5; a value on the upper bound stays. */
    double c[] = {0, 1.9, 2, 6};
    CHECK(radc_ivh_fbs(c, 4, 2, 0, 6, &f, &g, err, sizeof err) == 0);
    CHECK(g.low == 1 && g.high == 5 && near(f.volume_at_intensity_fraction_90, 0.25));

    CHECK(radc_ivh_fbn(c, 4, 4, &f, &g, err, sizeof err) == 0);
    CHECK(g.low == 1 && g.high == 4);

    /* Non-integers are not discrete; a single intensity has no fractions. */
    CHECK(radc_ivh_discrete(c, 4, NAN, NAN, &f, &g, err, sizeof err) == -1);
    double flat[] = {7, 7};
    CHECK(radc_ivh_discrete(flat, 2, NAN, NAN, &f, &g, err, sizeof err) == 0);
    CHECK(isnan(f.volume_at_intensity_fraction_10));
    CHECK(isnan(f.intensity_at_volume_fraction_10));
}

/* 2D and 2.5D: two slices of 3 x 1, levels 1 1 2 and 1 2 (third voxel outside). */
static void test_slices(void)
{
    int v[] = {1, 1, 2, 1, 2, 0};
    char err[256];

    radc_glcm c;
    CHECK(radc_glcm_compute(v, 3, 1, 2, 2, 2, RADC_GLCM_2D_AVERAGED, &c, err, sizeof err) == 0);
    CHECK(near(c.contrast, (0.5 + 1.0) / 2));
    CHECK(radc_glcm_compute(v, 3, 1, 2, 2, 2, RADC_GLCM_25D_MERGED, &c, err, sizeof err) == 0);
    CHECK(near(c.contrast, 2.0 / 3.0));

    radc_glrlm r;
    CHECK(radc_glrlm_compute(v, 3, 1, 2, 2, 2, RADC_GLRLM_25D_MERGED, &r, err, sizeof err) == 0);
    CHECK(near(r.run_percentage, (4.0 + 3 * 5) / 20.0)); /* x: 4 runs; the others 5 */

    radc_glszm z;
    CHECK(radc_glszm_compute_by(v, 3, 1, 2, 2, 2, RADC_SLICES_MERGED, &z, NULL, err,
                                sizeof err) == 0);
    CHECK(near(z.zone_percentage, 4.0 / 5.0)); /* no zone links the two slices */
    CHECK(radc_glszm_compute_by(v, 3, 1, 2, 2, 2, RADC_SLICES_AVERAGED, &z, NULL, err,
                                sizeof err) == 0);
    CHECK(near(z.zone_percentage, (2.0 / 3.0 + 1.0) / 2));

    /* A 3 x 3 slice: its centre is 2 from the edge in plane, 1 in 3D. */
    int flat[9] = {0, 0, 0, 0, 1, 0, 0, 0, 0}, morph[9] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    radc_gldzm d;
    CHECK(radc_gldzm_compute_by(flat, morph, 3, 3, 1, 1, 1, RADC_SLICES_MERGED, &d, NULL, err,
                                sizeof err) == 0);
    CHECK(near(d.large_distance_emphasis, 4));
    CHECK(radc_gldzm_compute(flat, morph, 3, 3, 1, 1, 1, &d, err, sizeof err) == 0);
    CHECK(near(d.large_distance_emphasis, 1));

    /* A slice without neighbours takes no part in the 2D mean. */
    int lone[] = {1, 2, 0, 1, 0, 0};
    radc_ngtdm t;
    CHECK(radc_ngtdm_compute_by(lone, 3, 1, 2, 2, 2, RADC_SLICES_AVERAGED, &t, NULL, err,
                                sizeof err) == 0);
    CHECK(near(t.coarseness, 1) && near(t.strength, 1));
}

/* Undefined values leave the mean of their own feature only. */
static void test_undefined_values(void)
{
    char err[256];
    radc_glcm f, left;

    /* Slice 0 holds levels 1 2, slice 1 only level 1: its correlation is undefined. */
    int v[] = {1, 2, 1, 1};
    CHECK(radc_glcm_compute_counted(v, 2, 1, 2, 2, 2, RADC_GLCM_2D_AVERAGED, &f, &left,
                                    err, sizeof err) == 0);
    CHECK(near(f.correlation, -1) && left.correlation == 1);
    CHECK(near(f.contrast, 0.5) && left.contrast == 0);

    int flat[] = {2, 2, 2, 2}; /* undefined in every slice: nan, not a fixed value */
    CHECK(radc_glcm_compute_counted(flat, 2, 1, 2, 2, 2, RADC_GLCM_2D_AVERAGED, &f, &left,
                                    err, sizeof err) == 0);
    CHECK(isnan(f.correlation) && left.correlation == 2 && left.contrast == 0);

    /* No pair anywhere: no matrix, so nothing is counted as left out. */
    int apart[] = {1, 0, 2};
    CHECK(radc_glcm_compute_counted(apart, 3, 1, 1, 2, 2, RADC_GLCM_3D_AVERAGED, &f, &left,
                                    err, sizeof err) == 0);
    CHECK(isnan(f.contrast) && left.contrast == 0);

    /* Busyness has a zero denominator in the first slice (1 1 2). */
    int busy[] = {1, 1, 2, 1, 2, 0};
    radc_ngtdm t, t_left;
    CHECK(radc_ngtdm_compute_by(busy, 3, 1, 2, 2, 2, RADC_SLICES_AVERAGED, &t, &t_left, err,
                                sizeof err) == 0);
    CHECK(near(t.busyness, 1) && t_left.busyness == 1 && t_left.contrast == 0);
}

/* What is written can be read back, with the same geometry. */
static void test_write(void)
{
    double v[] = {-1.5, 0, 1.0 / 3.0, 4, 5, 6};
    radc_image img = {3, 2, 1, {0.5, 2, 3}, v, {0}}, back;
    img.geometry = (radc_geometry){.qform_code = 1, .sform_code = 2, .units = 2, .qfac = -1,
                                   .quatern = {0, 0, 0.5}, .qoffset = {1, 2, 3},
                                   .srow = {{0.5, 0, 0, 1}, {0, 2, 0, 2}, {0, 0, 3, 3}}};
    char err[256];

    for (int zipped = 0; zipped < 2; zipped++)
        for (int f64 = 0; f64 < 2; f64++) {
            const char *path = zipped ? "w.nii.gz" : "w.nii";
            CHECK(radc_image_write(path, &img, f64, err, sizeof err) == 0);
            CHECK(radc_image_read(path, &back, err, sizeof err) == 0);
            if (!back.data)
                continue;
            CHECK(back.nx == 3 && back.ny == 2 && back.nz == 1 && back.spacing[2] == 3);
            CHECK(back.data[2] == (f64 ? v[2] : (double)(float)v[2]) && back.data[0] == -1.5);
            CHECK(back.geometry.qform_code == 1 && back.geometry.sform_code == 2);
            CHECK(back.geometry.units == 2 && back.geometry.qfac == -1);
            CHECK(back.geometry.quatern[2] == 0.5 && back.geometry.qoffset[1] == 2);
            CHECK(back.geometry.srow[1][1] == 2 && back.geometry.srow[2][3] == 3);
            radc_image_free(&back);
            remove(path);
        }
    CHECK(radc_image_write("no/such/folder.nii", &img, 0, err, sizeof err) == -1);

    /* New voxel 0 lies at old voxel (2, 0, 1), with half the step along x. */
    radc_geometry g = {.qfac = 1, .srow = {{4, 0, 0, 10}, {0, 4, 0, 0}, {0, 0, 4, 0}}};
    const double spacing[3] = {4, 4, 4}, first[3] = {2, 0, 1}, step[3] = {0.5, 1, 1};
    radc_geometry_regrid(&g, spacing, first, step);
    CHECK(g.srow[0][3] == 18 && g.srow[0][0] == 2 && g.srow[2][3] == 4);
    CHECK(g.qoffset[0] == 8 && g.qoffset[2] == 4);
}

static void test_log_filter(void)
{
    /* Separable against dense, with kernels longer than the image. */
    enum { N = 7 * 5 * 4 };
    double v[N];
    radc_image img = {7, 5, 4, {1.6, 1.6, 1.6}, v, {0}}, fast, direct;
    uint32_t seed = 1;
    char err[256];
    size_t size[3], size_direct[3];
    for (int i = 0; i < N; i++) {
        seed = seed * 1664525u + 1013904223u;
        v[i] = (seed >> 8) % 2000 - 1000.0;
    }

    for (int p = RADC_PAD_ZERO; p <= RADC_PAD_MIRROR; p++)
        for (int in_plane = 0; in_plane < 2; in_plane++) {
            CHECK(radc_filter_log(&img, 2.0, 4.0, in_plane, (radc_padding)p, &fast, size,
                                  err, sizeof err) == 0);
            CHECK(radc_filter_log_direct(&img, 2.0, 4.0, in_plane, (radc_padding)p,
                                         &direct, size_direct, err, sizeof err) == 0);
            /* 1 + 2 floor(4 * 2.0 / 1.6 + 0.5) per axis, 1 along z in 2D. */
            CHECK(size[0] == 11 && size[1] == 11 && size[2] == (in_plane ? 1u : 11u));
            CHECK(memcmp(size, size_direct, sizeof size) == 0);
            double largest = 0.0, difference = 0.0;
            for (int i = 0; fast.data && direct.data && i < N; i++) {
                if (fabs(direct.data[i]) > largest)
                    largest = fabs(direct.data[i]);
                if (fabs(fast.data[i] - direct.data[i]) > difference)
                    difference = fabs(fast.data[i] - direct.data[i]);
            }
            CHECK(largest > 1.0 && difference < 1e-12 * largest);
            radc_image_free(&fast);
            radc_image_free(&direct);
        }

    CHECK(radc_filter_log(&img, 0.0, 4.0, 0, RADC_PAD_ZERO, &fast, NULL, err,
                          sizeof err) == -1);
    /* Thick slices: 2D only. Unequal in-plane spacing: not at all. */
    img.spacing[2] = 4.0;
    CHECK(radc_filter_log(&img, 2.0, 4.0, 0, RADC_PAD_ZERO, &fast, NULL, err,
                          sizeof err) == -1 && strstr(err, "isotropic") &&
          strstr(err, "--filter-dims 2d"));
    CHECK(radc_filter_mean(&img, 3, 0, RADC_PAD_ZERO, &fast, err, sizeof err) == -1);
    CHECK(radc_filter_mean(&img, 3, 1, RADC_PAD_ZERO, &fast, err, sizeof err) == 0);
    radc_image_free(&fast);
    img.spacing[1] = 1.6 * (1 + 1e-6);
    CHECK(radc_filter_mean(&img, 3, 1, RADC_PAD_ZERO, &fast, err, sizeof err) == 0);
    radc_image_free(&fast);
    img.spacing[1] = 1.7;
    CHECK(radc_filter_mean(&img, 3, 1, RADC_PAD_ZERO, &fast, err, sizeof err) == -1);
    img.spacing[1] = 0.0;
    CHECK(radc_filter_log(&img, 2.0, 4.0, 0, RADC_PAD_ZERO, &fast, NULL, err,
                          sizeof err) == -1);
}

static void test_wavelet_filter(void)
{
    enum { S = 6, N = S * S * S };
    double v[N], turned[N];
    radc_image img = {S, S, S, {1, 1, 1}, v, {0}}, rot = img, a, b;
    uint32_t seed = 7;
    char err[256];
    rot.data = turned;
    for (int i = 0; i < N; i++) {
        seed = seed * 1664525u + 1013904223u;
        v[i] = (seed >> 8) % 2000 - 1000.0;
    }
    /* A quarter turn about z. */
    for (int z = 0; z < S; z++)
        for (int y = 0; y < S; y++)
            for (int x = 0; x < S; x++)
                turned[(z * S + x) * S + (S - 1 - y)] = v[(z * S + y) * S + x];

    /* Pooled over rotations, turning the image turns the response. */
    const radc_pooling pools[] = {RADC_POOL_AVERAGE, RADC_POOL_MAX, RADC_POOL_MIN};
    for (int p = 0; p < 3; p++)
        for (int in_plane = 0; in_plane < 2; in_plane++) {
            const char *subband = in_plane ? "LH" : "LLH";
            CHECK(radc_filter_wavelet(&img, "db2", subband, 2, in_plane, RADC_PAD_PERIODIC,
                                      pools[p], &a, err, sizeof err) == 0);
            CHECK(radc_filter_wavelet(&rot, "db2", subband, 2, in_plane, RADC_PAD_PERIODIC,
                                      pools[p], &b, err, sizeof err) == 0);
            double difference = 0.0;
            for (int z = 0; a.data && b.data && z < S; z++)
                for (int y = 0; y < S; y++)
                    for (int x = 0; x < S; x++)
                        difference = fmax(difference,
                                          fabs(a.data[(z * S + y) * S + x] -
                                               b.data[(z * S + x) * S + (S - 1 - y)]));
            CHECK(a.data && b.data && difference < 1e-9);
            radc_image_free(&a);
            radc_image_free(&b);
        }

    /* A constant: no high-pass response; the low-pass gains sqrt(2) per axis and level. */
    for (int i = 0; i < N; i++)
        v[i] = 3.0;
    const char *families[] = {"haar", "db2", "db3", "coif1", "coif3"};
    for (int f = 0; f < 5; f++) {
        CHECK(radc_filter_wavelet(&img, families[f], "LLL", 2, 0, RADC_PAD_MIRROR,
                                  RADC_POOL_NONE, &a, err, sizeof err) == 0);
        CHECK(a.data && near(a.data[0], 3.0 * 8.0));
        radc_image_free(&a);
        CHECK(radc_filter_wavelet(&img, families[f], "HHH", 1, 0, RADC_PAD_MIRROR,
                                  RADC_POOL_NONE, &a, err, sizeof err) == 0);
        CHECK(a.data && near(a.data[N - 1], 0.0));
        radc_image_free(&a);
    }

    CHECK(radc_filter_wavelet(&img, "db4", "LLL", 1, 0, RADC_PAD_ZERO, RADC_POOL_NONE, &a,
                              err, sizeof err) == -1);
    CHECK(radc_filter_wavelet(&img, "db2", "LL", 1, 0, RADC_PAD_ZERO, RADC_POOL_NONE, &a,
                              err, sizeof err) == -1);
    CHECK(radc_filter_wavelet(&img, "db2", "LLX", 1, 0, RADC_PAD_ZERO, RADC_POOL_NONE, &a,
                              err, sizeof err) == -1);
    CHECK(radc_filter_wavelet(&img, "db2", "LLL", 0, 0, RADC_PAD_ZERO, RADC_POOL_NONE, &a,
                              err, sizeof err) == -1);
}

static void test_laws_filter(void)
{
    enum { S = 6, N = S * S * S };
    double v[N], turned[N];
    radc_image img = {S, S, S, {1, 1, 1}, v, {0}}, rot = img, a, b;
    uint32_t seed = 11;
    char err[256];
    rot.data = turned;
    for (int i = 0; i < N; i++) {
        seed = seed * 1664525u + 1013904223u;
        v[i] = (seed >> 8) % 2000 - 1000.0;
    }
    for (int z = 0; z < S; z++)
        for (int y = 0; y < S; y++)
            for (int x = 0; x < S; x++)
                turned[(z * S + x) * S + (S - 1 - y)] = v[(z * S + y) * S + x];

    /* Pooled over rotations, with and without energy: turning commutes. */
    for (int energy = -1; energy <= 2; energy += 3)
        for (int in_plane = 0; in_plane < 2; in_plane++) {
            const char *kernels = in_plane ? "L5E3" : "E3W5R5";
            CHECK(radc_filter_laws(&img, kernels, energy, in_plane, RADC_PAD_MIRROR,
                                   RADC_POOL_MAX, &a, err, sizeof err) == 0);
            CHECK(radc_filter_laws(&rot, kernels, energy, in_plane, RADC_PAD_MIRROR,
                                   RADC_POOL_MAX, &b, err, sizeof err) == 0);
            double difference = 0.0;
            for (int z = 0; a.data && b.data && z < S; z++)
                for (int y = 0; y < S; y++)
                    for (int x = 0; x < S; x++)
                        difference = fmax(difference,
                                          fabs(a.data[(z * S + y) * S + x] -
                                               b.data[(z * S + x) * S + (S - 1 - y)]));
            CHECK(a.data && b.data && difference < 1e-9);
            radc_image_free(&a);
            radc_image_free(&b);
        }

    /* A constant: only Level kernels respond, L3 with a gain of 4 / sqrt(6). */
    for (int i = 0; i < N; i++)
        v[i] = -3.0;
    CHECK(radc_filter_laws(&img, "L3L3", -1, 1, RADC_PAD_NEAREST, RADC_POOL_NONE, &a, err,
                           sizeof err) == 0);
    CHECK(a.data && near(a.data[0], -3.0 * 16.0 / 6.0));
    radc_image_free(&a);
    /* The energy image takes absolute values; distance 0 does nothing else. */
    CHECK(radc_filter_laws(&img, "L3L3", 0, 1, RADC_PAD_NEAREST, RADC_POOL_NONE, &a, err,
                           sizeof err) == 0);
    CHECK(a.data && near(a.data[0], 3.0 * 16.0 / 6.0));
    radc_image_free(&a);
    CHECK(radc_filter_laws(&img, "S5W5R5", 7, 0, RADC_PAD_PERIODIC, RADC_POOL_NONE, &a,
                           err, sizeof err) == 0);
    CHECK(a.data && near(a.data[N - 1], 0.0));
    radc_image_free(&a);

    CHECK(radc_filter_laws(&img, "L5E5", -1, 0, RADC_PAD_ZERO, RADC_POOL_NONE, &a, err,
                           sizeof err) == -1);
    CHECK(radc_filter_laws(&img, "L5E4S5", -1, 0, RADC_PAD_ZERO, RADC_POOL_NONE, &a, err,
                           sizeof err) == -1);
    CHECK(radc_filter_laws(&img, "L5E5S5", 1001, 0, RADC_PAD_ZERO, RADC_POOL_NONE, &a,
                           err, sizeof err) == -1);
}

static void test_fft_convolution(void)
{
    /* Against direct convolution, with kernels wider than the plane. */
    enum { N1 = 9, N2 = 5, M1 = 13, M2 = 11, N = N1 * N2 };
    double plane[N], kernel[2 * M1 * M2], out[2 * N];
    uint32_t seed = 5;
    for (int i = 0; i < N; i++) {
        seed = seed * 1664525u + 1013904223u;
        plane[i] = (seed >> 8) % 2000 - 1000.0;
    }
    for (int i = 0; i < 2 * M1 * M2; i++) {
        seed = seed * 1664525u + 1013904223u;
        kernel[i] = ((seed >> 8) % 2000 - 1000.0) / 1000.0;
    }

    radc_conv *c = radc_conv_new(N1, N2, M1, M2);
    CHECK(c != NULL);
    if (!c)
        return;
    double *image = malloc(3 * radc_conv_length(c) * sizeof *image);
    double *spectrum = image + radc_conv_length(c);
    double *work = spectrum + radc_conv_length(c);
    CHECK(image && radc_conv_kernel(c, kernel, spectrum) == 0);
    for (int p = RADC_PAD_ZERO; image && p <= RADC_PAD_MIRROR; p++) {
        CHECK(radc_conv_image(c, plane, (radc_padding)p, image) == 0);
        CHECK(radc_conv_apply(c, image, spectrum, work, out) == 0);
        double difference = 0.0, largest = 0.0;
        for (int y = 0; y < N2; y++)
            for (int x = 0; x < N1; x++) {
                double sum[2] = {0.0, 0.0};
                for (int j = 0; j < M2; j++)
                    for (int i = 0; i < M1; i++) {
                        long xx = radc_pad_index(x - (i - M1 / 2), N1, (radc_padding)p);
                        long yy = radc_pad_index(y - (j - M2 / 2), N2, (radc_padding)p);
                        if (xx < 0 || yy < 0)
                            continue;
                        sum[0] += kernel[2 * (j * M1 + i)] * plane[yy * N1 + xx];
                        sum[1] += kernel[2 * (j * M1 + i) + 1] * plane[yy * N1 + xx];
                    }
                for (int k = 0; k < 2; k++) {
                    largest = fmax(largest, fabs(sum[k]));
                    difference = fmax(difference, fabs(out[2 * (y * N1 + x) + k] - sum[k]));
                }
            }
        CHECK(largest > 1.0 && difference < 1e-12 * largest);
    }
    free(image);
    radc_conv_free(c);
}

static void test_gabor_filter(void)
{
    /* FFT against direct, uneven sizes, every boundary, one and pooled orientations. */
    enum { N = 7 * 6 * 5 };
    double v[N];
    radc_image img = {7, 6, 5, {1.5, 1.5, 1.5}, v, {0}}, a, b;
    uint32_t seed = 13;
    char err[256];
    for (int i = 0; i < N; i++) {
        seed = seed * 1664525u + 1013904223u;
        v[i] = (seed >> 8) % 2000 - 1000.0;
    }
    for (int p = RADC_PAD_ZERO; p <= RADC_PAD_MIRROR; p++)
        for (int in_plane = 0; in_plane < 2; in_plane++)
            for (int pooled = 0; pooled < 2; pooled++) {
                radc_gabor g = {4.0, 3.0, 0.5, 1.0, pooled ? 8 : 0,
                                pooled ? RADC_POOL_MAX : RADC_POOL_NONE, 0};
                CHECK(radc_filter_gabor(&img, &g, in_plane, (radc_padding)p, &a, err,
                                        sizeof err) == 0);
                g.direct = 1;
                CHECK(radc_filter_gabor(&img, &g, in_plane, (radc_padding)p, &b, err,
                                        sizeof err) == 0);
                double difference = 0.0, largest = 0.0;
                for (int i = 0; a.data && b.data && i < N; i++) {
                    largest = fmax(largest, fabs(b.data[i]));
                    difference = fmax(difference, fabs(a.data[i] - b.data[i]));
                }
                CHECK(largest > 1.0 && difference < 1e-11 * largest);
                radc_image_free(&a);
                radc_image_free(&b);
            }

    radc_gabor bad = {4.0, 0.0, 0.5, 0.0, 0, RADC_POOL_NONE, 0};
    CHECK(radc_filter_gabor(&img, &bad, 1, RADC_PAD_ZERO, &a, err, sizeof err) == -1);
    bad.lambda = 3.0;
    bad.orientations = 8; /* without pooling */
    CHECK(radc_filter_gabor(&img, &bad, 1, RADC_PAD_ZERO, &a, err, sizeof err) == -1);
}

static void test_simoncelli_filter(void)
{
    /* On 9 voxels the grid steps by pi / 4: two periods are half the Nyquist value. */
    enum { S = 9, N = S * S * S };
    double v[N], wave[S];
    radc_image img = {S, S, S, {1, 1, 1}, v, {0}}, out;
    char err[256];
    for (int i = 0; i < S; i++)
        wave[i] = cos(4.0 * acos(-1.0) * i / S);
    for (int i = 0; i < N; i++)
        v[i] = 5.0 + wave[i % S] + 10.0 * wave[i / (S * S)];

    /* Level 1: the gain there is 1 and the constant goes. */
    CHECK(radc_filter_simoncelli(&img, 1, 0, RADC_PAD_PERIODIC, &out, err, sizeof err) == 0);
    for (int i = 0; out.data && i < N; i += 37)
        CHECK(near(out.data[i], v[i] - 5.0));
    radc_image_free(&out);
    /* In 2D the z wave is constant within a slice, and goes too. */
    CHECK(radc_filter_simoncelli(&img, 1, 1, RADC_PAD_PERIODIC, &out, err, sizeof err) == 0);
    for (int i = 0; out.data && i < N; i += 37)
        CHECK(near(out.data[i], wave[i % S]));
    radc_image_free(&out);
    /* Level 2: that frequency is the new Nyquist, where the gain is 0. */
    CHECK(radc_filter_simoncelli(&img, 2, 0, RADC_PAD_PERIODIC, &out, err, sizeof err) == 0);
    for (int i = 0; out.data && i < N; i += 37)
        CHECK(near(out.data[i], 0.0));
    radc_image_free(&out);

    CHECK(radc_filter_simoncelli(&img, 0, 0, RADC_PAD_PERIODIC, &out, err, sizeof err) == -1);
}

/* Equation 4.8 at radius r, for the Nyquist value nb. */
static double simoncelli_gain(double r, double nb)
{
    double pi = acos(-1.0);
    return r >= nb / 4 && r <= nb ? cos(pi / 2 * log2(2 * r / nb)) : 0.0;
}

static void test_simoncelli_grid(void)
{
    /*
     * One row of N voxels with two periods of a cosine: DFT indices 2 and N - 2. The
     * other axes have one voxel and add nothing to the radius. The response is the
     * wave times the mean of the gains at the two grid points, and the constant times
     * the gain at the grid point of index 0.
     */
    const double pi = acos(-1.0);
    for (int n = 8; n <= 9; n++) {
        double v[9];
        radc_image img = {(size_t)n, 1, 1, {1, 1, 1}, v, {0}}, out;
        char err[256];
        /* Odd: 9 points pi / 4 apart, with 0 among them. Even: 8 points, 2 pi / 7. */
        double plus = n % 2 ? pi / 2 : 5 * pi / 7, minus = n % 2 ? pi / 2 : 3 * pi / 7;
        double zero = n % 2 ? 0.0 : pi / 7;
        for (int level = 1; level <= 2; level++) {
            double nb = pi / level;
            double wave = (simoncelli_gain(plus, nb) + simoncelli_gain(minus, nb)) / 2;
            for (int i = 0; i < n; i++)
                v[i] = 3.0 + cos(4 * pi * i / n);
            CHECK(radc_filter_simoncelli(&img, level, 0, RADC_PAD_PERIODIC, &out, err, sizeof err) == 0);
            for (int i = 0; out.data && i < n; i++)
                CHECK(near(out.data[i], 3.0 * simoncelli_gain(zero, nb) +
                                            wave * cos(4 * pi * i / n)));
            radc_image_free(&out);
        }
        /* At level 2 an even size passes part of the constant, an odd size none. */
        CHECK((simoncelli_gain(zero, pi / 2) > 0.29) == (n % 2 == 0));
    }
}

static void test_fourier_padding(void)
{
    /* Other modes: the periodic filter of the image padded by half its size, cropped. */
    enum { NX = 6, NY = 5, NZ = 4, BX = 12, BY = 9, BZ = 8 };
    double v[NX * NY * NZ], big[BX * BY * BZ];
    radc_image img = {NX, NY, NZ, {1, 1, 1}, v, {0}}, wide = {BX, BY, BZ, {1, 1, 1}, big, {0}};
    uint32_t seed = 17;
    char err[256];
    for (int i = 0; i < NX * NY * NZ; i++) {
        seed = seed * 1664525u + 1013904223u;
        v[i] = (seed >> 8) % 2000 - 1000.0;
    }
    for (int p = RADC_PAD_ZERO; p <= RADC_PAD_MIRROR; p++) {
        if (p == RADC_PAD_PERIODIC)
            continue;
        for (int z = 0; z < BZ; z++)
            for (int y = 0; y < BY; y++)
                for (int x = 0; x < BX; x++) {
                    long xx = radc_pad_index(x - NX / 2, NX, (radc_padding)p);
                    long yy = radc_pad_index(y - NY / 2, NY, (radc_padding)p);
                    long zz = radc_pad_index(z - NZ / 2, NZ, (radc_padding)p);
                    big[(z * BY + y) * BX + x] =
                        xx < 0 || yy < 0 || zz < 0 ? 0.0 : v[(zz * NY + yy) * NX + xx];
                }
        radc_image a = {0}, b = {0};
        CHECK(radc_filter_simoncelli(&img, 1, 0, (radc_padding)p, &a, err, sizeof err) == 0);
        CHECK(radc_filter_simoncelli(&wide, 1, 0, RADC_PAD_PERIODIC, &b, err,
                                     sizeof err) == 0);
        CHECK(a.data && a.nx == NX && a.ny == NY && a.nz == NZ);
        for (int z = 0; a.data && b.data && z < NZ; z++)
            for (int y = 0; y < NY; y++)
                for (int x = 0; x < NX; x++)
                    CHECK(near(a.data[(z * NY + y) * NX + x],
                               b.data[((z + NZ / 2) * BY + y + NY / 2) * BX + x + NX / 2]));
        radc_image_free(&a);
        radc_image_free(&b);
    }
}

static void test_riesz_filter(void)
{
    /* Two periods along x on 9 voxels: Simoncelli gain 1 at level 1. */
    enum { S = 9, N = S * S * S };
    double v[N], constant[N];
    radc_image img = {S, S, S, {1, 1, 1}, v, {0}}, flat = img, out;
    char err[256];
    const double pi = acos(-1.0);
    flat.data = constant;
    for (int i = 0; i < N; i++) {
        v[i] = cos(4 * pi * (i % S) / S);
        constant[i] = 7.0;
    }

    /* The first order shifts a cosine to a sine; the second negates it. */
    const int first[3] = {1, 0, 0}, second[3] = {2, 0, 0}, across[3] = {0, 1, 0};
    for (int in_plane = 0; in_plane < 2; in_plane++) {
        CHECK(radc_filter_riesz_simoncelli(&img, first, 1, in_plane, RADC_PAD_PERIODIC,
                                           &out, err, sizeof err) == 0);
        for (int i = 0; out.data && i < N; i += 31)
            CHECK(near(out.data[i], sin(4 * pi * (i % S) / S)));
        radc_image_free(&out);
        CHECK(radc_filter_riesz_simoncelli(&img, second, 1, in_plane, RADC_PAD_PERIODIC,
                                           &out, err, sizeof err) == 0);
        for (int i = 0; out.data && i < N; i += 31)
            CHECK(near(out.data[i], -v[i]));
        radc_image_free(&out);
        CHECK(radc_filter_riesz_simoncelli(&img, across, 1, in_plane, RADC_PAD_PERIODIC,
                                           &out, err, sizeof err) == 0);
        for (int i = 0; out.data && i < N; i += 31)
            CHECK(near(out.data[i], 0.0));
        radc_image_free(&out);
    }

    /* Padding keeps the size; a constant padded as constant stays without response. */
    CHECK(radc_filter_riesz_simoncelli(&flat, first, 1, 0, RADC_PAD_NEAREST, &out, err,
                                       sizeof err) == 0);
    CHECK(out.data && out.nx == S && out.nz == S && near(out.data[N / 3], 0.0));
    radc_image_free(&out);
    CHECK(radc_filter_riesz_log(&img, first, 1.0, 4.0, 0, RADC_PAD_MIRROR, &out, err,
                                sizeof err) == 0);
    CHECK(out.data && out.nx == S);
    radc_image_free(&out);

    const int none[3] = {0, 0, 0};
    CHECK(radc_filter_riesz_log(&img, none, 1.0, 4.0, 0, RADC_PAD_ZERO, &out, err,
                                sizeof err) == -1);
    CHECK(radc_filter_riesz_simoncelli(&img, (const int[3]){0, 0, 1}, 1, 1, RADC_PAD_ZERO,
                                       &out, err, sizeof err) == -1);
}

static void test_mean_filter(void)
{
    /* One row 1 2 3 4, support 3: the two ends show each padding. */
    double v[] = {1, 2, 3, 4};
    radc_image img = {4, 1, 1, {1, 1, 1}, v, {0}}, out;
    const double first[] = {1.0, 4.0 / 3, 7.0 / 3, 4.0 / 3};
    const double last[] = {7.0 / 3, 11.0 / 3, 8.0 / 3, 11.0 / 3};
    char err[256];

    for (int p = RADC_PAD_ZERO; p <= RADC_PAD_MIRROR; p++) {
        CHECK(radc_filter_mean(&img, 3, 1, (radc_padding)p, &out, err, sizeof err) == 0);
        if (!out.data)
            continue;
        /* y and z have length 1: in plane, y is padded too. */
        double scale = p == RADC_PAD_ZERO ? 1.0 / 3 : 1.0;
        CHECK(near(out.data[0], first[p] * scale) && near(out.data[3], last[p] * scale));
        radc_image_free(&out);
    }

    /* A support longer than the image wraps and reflects as often as needed. */
    CHECK(radc_filter_mean(&img, 9, 1, RADC_PAD_MIRROR, &out, err, sizeof err) == 0);
    CHECK(out.data && near(out.data[0], (4 + 3 + 2 + 1 + 1 + 2 + 3 + 4 + 4) / 9.0));
    radc_image_free(&out);
    CHECK(radc_filter_mean(&img, 1, 0, RADC_PAD_ZERO, &out, err, sizeof err) == 0);
    CHECK(out.data && out.data[2] == 3); /* support 1 changes nothing */
    radc_image_free(&out);
    CHECK(radc_filter_mean(&img, 4, 0, RADC_PAD_ZERO, &out, err, sizeof err) == -1);
}

static void test_discretise(void)
{
    double x[] = {-10, -5, 0, 10};
    int d[4], ng;
    char err[256];

    CHECK(radc_discretise_fbn(x, 4, 4, d, &ng, err, sizeof err) == 0);
    CHECK(ng == 4 && d[0] == 1 && d[1] == 2 && d[2] == 3 && d[3] == 4);
    CHECK(radc_discretise_fbs(x, 4, 5, NAN, d, &ng, err, sizeof err) == 0);
    CHECK(ng == 5 && d[0] == 1 && d[1] == 2 && d[2] == 3 && d[3] == 5);
    CHECK(radc_discretise_fbs(x, 4, 10, -30, d, &ng, err, sizeof err) == 0);
    CHECK(ng == 5 && d[0] == 3 && d[3] == 5);
    CHECK(radc_discretise_fbs(x, 4, 5, -9, d, &ng, err, sizeof err) == -1);
    CHECK(radc_discretise_fbs(x, 4, 0, NAN, d, &ng, err, sizeof err) == -1);
    CHECK(radc_discretise_fbs(x, 4, 1e-9, NAN, d, &ng, err, sizeof err) == -1);
    CHECK(radc_discretise_fbn(x, 4, 0, d, &ng, err, sizeof err) == -1);

    double flat[] = {7, 7};
    CHECK(radc_discretise_fbn(flat, 2, 8, d, &ng, err, sizeof err) == 0);
    CHECK(d[0] == 8 && d[1] == 8);
}

/* Bin boundaries of both methods (K15C, Q3RU). */
static void test_bin_edges(void)
{
    int d[8], ng;
    char err[256];

    /* FBN with exact edges at 0, 5, 10, 15: an edge value opens the upper bin,
       the maximum stays in the last bin, the minimum is in bin 1. */
    double edges[] = {0, 4.999999, 5, 10, 14.999999, 15, 19.999999, 20};
    int fbn[] = {1, 1, 2, 3, 3, 4, 4, 4};
    CHECK(radc_discretise_fbn(edges, 8, 4, d, &ng, err, sizeof err) == 0);
    CHECK(ng == 4 && memcmp(d, fbn, sizeof fbn) == 0);

    /* FBS with negative values, as for CT with -500 HU and 25 HU bins. */
    double hu[] = {-500, -475.000001, -475, -0.5, 0, 399.999999, 400};
    int fbs[] = {1, 1, 2, 20, 21, 36, 37};
    CHECK(radc_discretise_fbs(hu, 7, 25, -500, d, &ng, err, sizeof err) == 0);
    CHECK(ng == 37 && memcmp(d, fbs, sizeof fbs) == 0);

    /* A negative ROI minimum is bin 1 for both methods. */
    double neg[] = {-7, -3, -1};
    CHECK(radc_discretise_fbn(neg, 3, 3, d, &ng, err, sizeof err) == 0);
    CHECK(d[0] == 1 && d[1] == 3 && d[2] == 3);
    CHECK(radc_discretise_fbs(neg, 3, 2, -7, d, &ng, err, sizeof err) == 0);
    CHECK(d[0] == 1 && d[1] == 3 && d[2] == 4 && ng == 4);

    /* 49 * (1 / 49) is below 1 in double, 49 * 1 / 49 is not: multiply first. */
    double product[] = {0, 1, 49};
    CHECK(radc_discretise_fbn(product, 3, 49, d, &ng, err, sizeof err) == 0);
    CHECK(d[1] == 2);

    /* 0.3 as a double lies just below the edge 3 * 0.1: no tolerance is added. */
    double tenth[] = {0, 0.3};
    CHECK(radc_discretise_fbs(tenth, 2, 0.1, 0, d, &ng, err, sizeof err) == 0);
    CHECK(d[1] == 3 && ng == 3);

    /* Below the maximum, but value - min rounds to max - min. */
    double close[] = {-1, 0, 1e-17};
    CHECK(radc_discretise_fbn(close, 3, 4, d, &ng, err, sizeof err) == 0);
    CHECK(d[0] == 1 && d[1] == 4 && d[2] == 4);
}

static void test_histogram(void)
{
    radc_histogram h;
    char err[256];

    /* AMMC: bins 1 and 3 tie and are equally far from the mean 2: left wins. */
    int tie[] = {1, 1, 3, 3};
    CHECK(radc_histogram_compute(tie, 4, 3, &h, err, sizeof err) == 0);
    CHECK(h.mode == 1 && near(h.entropy, 1) && near(h.uniformity, 0.5));

    /* AMMC: bins 1 and 4 tie; 4 is closer to the mean 3. */
    int closer[] = {1, 1, 4, 4, 5};
    CHECK(radc_histogram_compute(closer, 5, 5, &h, err, sizeof err) == 0);
    CHECK(h.mode == 4);

    /*
     * Counts 2,2,4,4,6,6 give the gradient 0,1,1,1,1,0. The lowest grey level is
     * reported, not the one closest to the mean (about 4.17) as for the mode.
     */
    int slope[] = {1, 1, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4,
                   5, 5, 5, 5, 5, 5, 6, 6, 6, 6, 6, 6};
    CHECK(radc_histogram_compute(slope, 24, 6, &h, err, sizeof err) == 0);
    CHECK(h.maximum_histogram_gradient == 1 && h.maximum_histogram_gradient_intensity == 2);
    CHECK(h.minimum_histogram_gradient == 0 && h.minimum_histogram_gradient_intensity == 1);

    int one[] = {1, 1};
    CHECK(radc_histogram_compute(one, 2, 1, &h, err, sizeof err) == 0);
    CHECK(isnan(h.maximum_histogram_gradient));

    int outside[] = {1, 4};
    CHECK(radc_histogram_compute(outside, 2, 3, &h, err, sizeof err) == -1);
}

static void test_glcm(void)
{
    radc_glcm f;
    char err[256];

    /* One neighbour pair (1,2), only along x: p12 = p21 = 0.5. */
    int pair[] = {1, 2};
    for (int m = 0; m < 2; m++) {
        radc_glcm_method method = m ? RADC_GLCM_3D_MERGED : RADC_GLCM_3D_AVERAGED;
        CHECK(radc_glcm_compute(pair, 2, 1, 1, 2, 2, method, &f, err, sizeof err) == 0);
        CHECK(near(f.joint_maximum, 0.5) && near(f.contrast, 1) && near(f.correlation, -1));
        CHECK(near(f.autocorrelation, 2) && near(f.sum_average, 3));
    }

    int flat[] = {2, 2};
    CHECK(radc_glcm_compute(flat, 2, 1, 1, 2, 2, RADC_GLCM_3D_MERGED, &f, err, sizeof err) == 0);
    CHECK(near(f.angular_second_moment, 1));
    CHECK(isnan(f.correlation) && isnan(f.information_correlation_1));

    int apart[] = {1, 0, 2}; /* the ROI voxels are not neighbours */
    CHECK(radc_glcm_compute(apart, 3, 1, 1, 2, 2, RADC_GLCM_3D_AVERAGED, &f, err, sizeof err) == 0);
    CHECK(isnan(f.contrast));

    CHECK(radc_glcm_compute(pair, 2, 1, 1, 1, 2, RADC_GLCM_3D_MERGED, &f, err, sizeof err) == -1);
    CHECK(radc_glcm_compute(pair, 2, 1, 1, 2, 1, RADC_GLCM_3D_MERGED, &f, err, sizeof err) == -1);
    CHECK(strstr(err, "limit is 1") != NULL);

    /* One slice: the 9 directions with a z step have no pairs and do not count.
       Contrast per in-plane direction is 0, 1, 1, 1. */
    int slice[] = {1, 1, 2, 2};
    CHECK(radc_glcm_compute(slice, 2, 2, 1, 2, 2, RADC_GLCM_3D_AVERAGED, &f, err,
                            sizeof err) == 0);
    CHECK(near(f.contrast, 0.75));
    CHECK(radc_glcm_compute(slice, 2, 2, 1, 2, 2, RADC_GLCM_3D_MERGED, &f, err,
                            sizeof err) == 0);
    CHECK(near(f.contrast, 2.0 / 3.0));

    /* All directions empty, with either method. */
    CHECK(radc_glcm_compute(apart, 3, 1, 1, 2, 2, RADC_GLCM_3D_MERGED, &f, err,
                            sizeof err) == 0);
    CHECK(isnan(f.contrast) && isnan(f.joint_maximum));
}

static void test_glrlm(void)
{
    radc_glrlm f;
    char err[256];

    /* Along x the runs are (1, length 2) and (2, length 1); the other 12
       directions have 3 runs of length 1. */
    int line[] = {1, 1, 2};
    CHECK(radc_glrlm_compute(line, 3, 1, 1, 2, 2, RADC_GLRLM_3D_AVERAGED, &f, err,
                             sizeof err) == 0);
    CHECK(near(f.run_percentage, (2.0 / 3.0 + 12) / 13));
    CHECK(near(f.short_runs_emphasis, (0.625 + 12) / 13));
    CHECK(radc_glrlm_compute(line, 3, 1, 1, 2, 2, RADC_GLRLM_3D_MERGED, &f, err,
                             sizeof err) == 0);
    CHECK(near(f.run_percentage, 38.0 / 39.0));

    int gap[] = {1, 0, 1}; /* a voxel outside the ROI ends the run */
    CHECK(radc_glrlm_compute(gap, 3, 1, 1, 1, 1, RADC_GLRLM_3D_MERGED, &f, err,
                             sizeof err) == 0);
    CHECK(near(f.long_runs_emphasis, 1) && near(f.run_percentage, 1));

    int none[] = {0, 0};
    CHECK(radc_glrlm_compute(none, 2, 1, 1, 1, 1, RADC_GLRLM_3D_AVERAGED, &f, err,
                             sizeof err) == 0);
    CHECK(isnan(f.run_percentage));
    CHECK(radc_glrlm_compute(line, 3, 1, 1, 2, 1, RADC_GLRLM_3D_MERGED, &f, err,
                             sizeof err) == -1);
}

static void test_glszm(void)
{
    radc_glszm f;
    char err[256];

    /* The two voxels of level 1 touch only at opposite corners: 26-connected. */
    int cube[] = {1, 2, 2, 2, 2, 2, 2, 1};
    CHECK(radc_glszm_compute(cube, 2, 2, 2, 2, 2, &f, err, sizeof err) == 0);
    CHECK(near(f.zone_percentage, 2.0 / 8.0));
    CHECK(near(f.large_zone_emphasis, (4 + 36) / 2.0));

    /* Zones do not wrap from one row to the next: 2 zones of level 1, 1 of level 2. */
    int rows[] = {2, 2, 1, 1, 2, 2};
    CHECK(radc_glszm_compute(rows, 3, 2, 1, 2, 2, &f, err, sizeof err) == 0);
    CHECK(near(f.zone_percentage, 3.0 / 6.0));
    CHECK(near(f.grey_level_non_uniformity, 5.0 / 3.0));
    CHECK(near(f.zone_size_non_uniformity, 5.0 / 3.0));
    CHECK(near(f.zone_size_entropy, -(2.0 / 3 * log2(2.0 / 3) + 1.0 / 3 * log2(1.0 / 3))));

    int gap[] = {1, 0, 1}; /* a voxel outside the ROI does not link */
    CHECK(radc_glszm_compute(gap, 3, 1, 1, 1, 1, &f, err, sizeof err) == 0);
    CHECK(near(f.zone_percentage, 1) && near(f.zone_size_variance, 0));

    int none[] = {0, 0};
    CHECK(radc_glszm_compute(none, 2, 1, 1, 1, 1, &f, err, sizeof err) == 0);
    CHECK(isnan(f.zone_percentage));
    CHECK(radc_glszm_compute(cube, 2, 2, 2, 2, 1, &f, err, sizeof err) == -1);
}

/* The phantom has every zone at distance 1, so the distances are tested here. */
static void test_gldzm(void)
{
    radc_gldzm f;
    char err[256];
    int v[125], morph[125];

    /* 5x5x5 of level 1 around a centre voxel of level 2: distances 1 and 3. */
    for (int i = 0; i < 125; i++)
        v[i] = i == 62 ? 2 : 1;
    CHECK(radc_gldzm_compute(v, v, 5, 5, 5, 2, 2, &f, err, sizeof err) == 0);
    CHECK(near(f.large_distance_emphasis, (1 + 9) / 2.0));
    CHECK(near(f.zone_distance_variance, 1));
    CHECK(near(f.zone_percentage, 2.0 / 125));

    /* A zone takes the smallest distance of its voxels. */
    for (int i = 0; i < 125; i++)
        v[i] = 1;
    CHECK(radc_gldzm_compute(v, v, 5, 5, 5, 1, 1, &f, err, sizeof err) == 0);
    CHECK(near(f.large_distance_emphasis, 1));

    /* 3x3x3: the centre is 2 from the edge. With one corner removed it still is,
       because only face neighbours count (26-connectivity would give 1). */
    for (int i = 0; i < 27; i++) {
        v[i] = i == 13 ? 1 : 0;
        morph[i] = i != 0;
    }
    CHECK(radc_gldzm_compute(v, morph, 3, 3, 3, 1, 1, &f, err, sizeof err) == 0);
    CHECK(near(f.large_distance_emphasis, 4));

    /* Removing a face neighbour brings the centre to the edge. */
    morph[4] = 0;
    CHECK(radc_gldzm_compute(v, morph, 3, 3, 3, 1, 1, &f, err, sizeof err) == 0);
    CHECK(near(f.large_distance_emphasis, 1));

    /* The distances come from the morphological mask, not the intensity mask. */
    CHECK(radc_gldzm_compute(v, v, 3, 3, 3, 1, 1, &f, err, sizeof err) == 0);
    CHECK(near(f.large_distance_emphasis, 1));
    morph[13] = 0;
    CHECK(radc_gldzm_compute(v, morph, 3, 3, 3, 1, 1, &f, err, sizeof err) == -1);

    int none[] = {0, 0};
    CHECK(radc_gldzm_compute(none, none, 2, 1, 1, 1, 1, &f, err, sizeof err) == 0);
    CHECK(isnan(f.zone_percentage));
}

static void test_ngtdm(void)
{
    radc_ngtdm f;
    char err[256];

    /* Two neighbours: s_1 = s_2 = 1, p_1 = p_2 = 0.5. */
    int pair[] = {1, 2};
    CHECK(radc_ngtdm_compute(pair, 2, 1, 1, 2, 2, &f, err, sizeof err) == 0);
    CHECK(near(f.coarseness, 1) && near(f.contrast, 0.25) && near(f.busyness, 1));
    CHECK(near(f.complexity, 1) && near(f.strength, 1));

    /* One grey level: coarseness is capped, the rest is 0. */
    int flat[] = {2, 2};
    CHECK(radc_ngtdm_compute(flat, 2, 1, 1, 2, 2, &f, err, sizeof err) == 0);
    CHECK(f.coarseness == 1e6 && f.contrast == 0 && f.busyness == 0);
    CHECK(f.complexity == 0 && f.strength == 0);

    /* 1 * p_1 = 2 * p_2, so the busyness denominator is 0. */
    int balanced[] = {1, 1, 2};
    CHECK(radc_ngtdm_compute(balanced, 3, 1, 1, 2, 2, &f, err, sizeof err) == 0);
    CHECK(isnan(f.busyness) && !isnan(f.contrast));

    /* The last voxel has no neighbour in the ROI and is left out: as 'pair'. */
    int alone[] = {1, 2, 0, 2};
    CHECK(radc_ngtdm_compute(alone, 4, 1, 1, 2, 2, &f, err, sizeof err) == 0);
    CHECK(near(f.coarseness, 1) && near(f.strength, 1));

    int apart[] = {1, 0, 2};
    CHECK(radc_ngtdm_compute(apart, 3, 1, 1, 2, 2, &f, err, sizeof err) == 0);
    CHECK(isnan(f.coarseness) && isnan(f.strength));
    CHECK(radc_ngtdm_compute(pair, 2, 1, 1, 2, 1, &f, err, sizeof err) == -1);
}

static void test_ngldm(void)
{
    radc_ngldm f;
    char err[256];

    /* Dependence counts 2, 2 and 1. */
    int line[] = {1, 1, 2};
    CHECK(radc_ngldm_compute(line, 3, 1, 1, 2, 2, &f, err, sizeof err) == 0);
    CHECK(near(f.low_dependence_emphasis, 0.5));
    CHECK(near(f.dependence_count_energy, 5.0 / 9.0));
    CHECK(near(f.dependence_count_percentage, 1));

    /* Diagonal neighbours count: every voxel of a 2x2x2 cube depends on all 8. */
    int cube[] = {1, 1, 1, 1, 1, 1, 1, 1};
    CHECK(radc_ngldm_compute(cube, 2, 2, 2, 1, 1, &f, err, sizeof err) == 0);
    CHECK(near(f.high_dependence_emphasis, 64) && near(f.dependence_count_energy, 1));

    int gap[] = {1, 0, 1}; /* a voxel outside the ROI adds no dependence */
    CHECK(radc_ngldm_compute(gap, 3, 1, 1, 1, 1, &f, err, sizeof err) == 0);
    CHECK(near(f.high_dependence_emphasis, 1));

    int none[] = {0, 0};
    CHECK(radc_ngldm_compute(none, 2, 1, 1, 1, 1, &f, err, sizeof err) == 0);
    CHECK(isnan(f.dependence_count_percentage) && isnan(f.dependence_count_energy));
    CHECK(radc_ngldm_compute(line, 3, 1, 1, 2, 1, &f, err, sizeof err) == -1);
}

static void test_morphology(void)
{
    radc_morphology f;
    char err[256];
    double value[] = {10}, one[] = {1};
    radc_image img = {1, 1, 1, {2, 2, 2}, value, {0}};
    radc_image mask = {1, 1, 1, {2, 2, 2}, one, {0}};

    /* One voxel of side 2 meshes into an octahedron of half-diagonal 1. */
    CHECK(radc_morphology_compute(&img, &mask, &mask, 100, &f, err, sizeof err) == 0);
    CHECK(near(f.volume_mesh, 4.0 / 3.0) && near(f.surface_area, 4 * sqrt(3.0)));
    CHECK(near(f.volume_voxel_counting, 8) && near(f.maximum_3d_diameter, 2));
    CHECK(near(f.volume_density_aabb, 1.0 / 6.0));
    CHECK(near(f.volume_density_convex_hull, 1) && near(f.area_density_convex_hull, 1));
    CHECK(near(f.integrated_intensity, 40.0 / 3.0) && near(f.centre_of_mass_shift, 0));
    CHECK(f.major_axis_length == 0 && isnan(f.elongation));
    CHECK(isnan(f.volume_density_aee) && isnan(f.morans_i) && isnan(f.gearys_c));

    /* A 2x1x1 row, anisotropic: centres 3 apart, values 1 and 3. */
    double row[] = {1, 3}, both[] = {1, 1};
    radc_image img2 = {2, 1, 1, {3, 1, 1}, row, {0}};
    radc_image mask2 = {2, 1, 1, {3, 1, 1}, both, {0}};
    CHECK(radc_morphology_compute(&img2, &mask2, &mask2, 100, &f, err, sizeof err) == 0);
    /* Sample variance of -1.5 and 1.5 is 4.5. */
    CHECK(near(f.major_axis_length, 4 * sqrt(4.5)) && near(f.centre_of_mass_shift, 0.75));
    CHECK(near(f.morans_i, -1) && near(f.gearys_c, 1));
    CHECK(f.least_axis_length == 0 && isnan(f.volume_density_aee));
    CHECK(!isnan(f.maximum_3d_diameter) && near(f.maximum_3d_diameter, 6));

    /* Above the voxel limit only Moran and Geary are left out. */
    CHECK(radc_morphology_compute(&img2, &mask2, &mask2, 1, &f, err, sizeof err) == 0);
    CHECK(isnan(f.morans_i) && isnan(f.gearys_c) && near(f.major_axis_length, 4 * sqrt(4.5)));
    CHECK(radc_morphology_compute(&img2, &mask2, &mask2, 2, &f, err, sizeof err) == 0);
    CHECK(near(f.morans_i, -1));

    img2.spacing[1] = 0;
    CHECK(radc_morphology_compute(&img2, &mask2, &mask2, 100, &f, err, sizeof err) == -1);
}

/*
 * A closed, consistently oriented mesh has the same volume wherever the mask lies
 * (IBSI: every edge is shared by two faces). Random masks give every cube pattern.
 */
static void test_mesh_shift(void)
{
    enum { N = 6, B = 40 };
    static double small[N * N * N], big[B * B * B];
    const double spacing[3] = {0.7, 1.3, 2.1};
    const size_t small_dim[3] = {N, N, N}, big_dim[3] = {B, B, B};
    unsigned state = 1;
    int moved = 0;

    for (int trial = 0; trial < 200; trial++) {
        for (int i = 0; i < N * N * N; i++) {
            state = state * 1103515245u + 12345u;
            small[i] = (state >> 16) % 2;
        }
        memset(big, 0, sizeof big);
        for (int z = 0; z < N; z++)
            for (int y = 0; y < N; y++)
                for (int x = 0; x < N; x++)
                    big[((z + 31) * B + y + 17) * B + x + 29] = small[(z * N + y) * N + x];
        double area, volume, shifted_area, shifted_volume;
        radc_mesh_area_volume(small, small_dim, spacing, &area, &volume);
        radc_mesh_area_volume(big, big_dim, spacing, &shifted_area, &shifted_volume);
        moved += fabs(volume - shifted_volume) > 1e-7 || fabs(area - shifted_area) > 1e-7;
    }
    CHECK(moved == 0);
}

static void test_intensity(void)
{
    double sorted[] = {1, 2, 3, 4};
    CHECK(near(radc_percentile(sorted, 4, 0), 1));
    CHECK(near(radc_percentile(sorted, 4, 10), 1.3));
    CHECK(near(radc_percentile(sorted, 4, 50), 2.5));
    CHECK(near(radc_percentile(sorted, 4, 100), 4));

    radc_intensity f;
    char err[256];
    double flat[] = {0.1, 0.1, 0.1};
    CHECK(radc_intensity_compute(flat, 3, &f, err, sizeof err) == 0);
    CHECK(f.variance == 0 && f.skewness == 0 && f.excess_kurtosis == 0);
    CHECK(radc_intensity_compute(flat, 0, &f, err, sizeof err) == -1);

    double two[] = {-1, 1}; /* no value inside [P10, P90], mean 0 */
    CHECK(radc_intensity_compute(two, 2, &f, err, sizeof err) == 0);
    CHECK(isnan(f.robust_mean_absolute_deviation));
    CHECK(isnan(f.coefficient_of_variation));
}

int main(void)
{
    test_reader();
    test_roi();
    test_resegment();
    test_interpolate();
    test_bindings();
    test_crop();
    test_local();
    test_ivh();
    test_slices();
    test_undefined_values();
    test_write();
    test_fft_convolution();
    test_mean_filter();
    test_log_filter();
    test_wavelet_filter();
    test_laws_filter();
    test_gabor_filter();
    test_simoncelli_filter();
    test_simoncelli_grid();
    test_riesz_filter();
    test_fourier_padding();
    test_discretise();
    test_bin_edges();
    test_histogram();
    test_glcm();
    test_glrlm();
    test_glszm();
    test_gldzm();
    test_ngtdm();
    test_ngldm();
    test_morphology();
    test_mesh_shift();
    test_intensity();
    printf("%d failure(s)\n", failures);
    return failures != 0;
}
