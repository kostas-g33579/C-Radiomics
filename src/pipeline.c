/*
 * The processing from a loaded image and mask to the feature table, shared by the
 * command line program and the bindings. Notes are collected, not printed.
 */
#include "radc/pipeline.h"
#include "radc/discretise.h"
#include "radc/filter.h"
#include "radc/glcm.h"
#include "radc/gldzm.h"
#include "radc/glrlm.h"
#include "radc/glszm.h"
#include "radc/histogram.h"
#include "radc/intensity.h"
#include "radc/interpolate.h"
#include "radc/ivh.h"
#include "radc/local.h"
#include "radc/morphology.h"
#include "radc/ngldm.h"
#include "radc/ngtdm.h"
#include "error.h"

#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define STATISTICS "intensity_statistics"
#define MORPHOLOGY "morphology"
#define LOCAL "local_intensity"
#define IVH "intensity_volume_histogram"
#define HISTOGRAM "intensity_histogram"
#define GLCM_AVERAGED "glcm_3d_averaged"
#define GLCM_MERGED "glcm_3d_merged"
#define GLRLM_AVERAGED "glrlm_3d_averaged"
#define GLRLM_MERGED "glrlm_3d_merged"
#define GLSZM "glszm_3d"
#define GLDZM "gldzm_3d"
#define NGTDM "ngtdm_3d"
#define NGLDM "ngldm_3d"
#define BINNED HISTOGRAM ", " GLCM_AVERAGED ", " GLCM_MERGED ", " \
    GLRLM_AVERAGED ", " GLRLM_MERGED ", " GLSZM ", " GLDZM ", " NGTDM ", " NGLDM

/* The values of --texture, as bits. */
enum { TEXTURE_3D = 1, TEXTURE_2D = 2, TEXTURE_25D = 4 };

enum { KIND_GLCM, KIND_GLRLM, KIND_GLSZM, KIND_GLDZM, KIND_NGTDM, KIND_NGLDM };

/*
 * The texture families, in the order of the output. The label of the output rows
 * ends in the IBSI code of the aggregation method; settings and notes use the name.
 */
typedef struct {
    const char *name, *label;
    int kind;
    int method; /* radc_glcm_method, radc_glrlm_method or radc_slices */
    int texture;
} texture_family;

static const texture_family TEXTURES[] = {
    {"glcm_3d_averaged", "glcm_3d_averaged/ITBB", KIND_GLCM, RADC_GLCM_3D_AVERAGED, TEXTURE_3D},
    {"glcm_3d_merged", "glcm_3d_merged/IAZD", KIND_GLCM, RADC_GLCM_3D_MERGED, TEXTURE_3D},
    {"glrlm_3d_averaged", "glrlm_3d_averaged/ITBB", KIND_GLRLM, RADC_GLRLM_3D_AVERAGED, TEXTURE_3D},
    {"glrlm_3d_merged", "glrlm_3d_merged/IAZD", KIND_GLRLM, RADC_GLRLM_3D_MERGED, TEXTURE_3D},
    {"glszm_3d", "glszm_3d/KOBO", KIND_GLSZM, RADC_VOLUME, TEXTURE_3D},
    {"gldzm_3d", "gldzm_3d/KOBO", KIND_GLDZM, RADC_VOLUME, TEXTURE_3D},
    {"ngtdm_3d", "ngtdm_3d/KOBO", KIND_NGTDM, RADC_VOLUME, TEXTURE_3D},
    {"ngldm_3d", "ngldm_3d/KOBO", KIND_NGLDM, RADC_VOLUME, TEXTURE_3D},
    {"glcm_2d_averaged", "glcm_2d_averaged/BTW3", KIND_GLCM, RADC_GLCM_2D_AVERAGED, TEXTURE_2D},
    {"glcm_2d_slice_merged", "glcm_2d_slice_merged/SUJT", KIND_GLCM, RADC_GLCM_2D_SLICE_MERGED, TEXTURE_2D},
    {"glrlm_2d_averaged", "glrlm_2d_averaged/BTW3", KIND_GLRLM, RADC_GLRLM_2D_AVERAGED, TEXTURE_2D},
    {"glrlm_2d_slice_merged", "glrlm_2d_slice_merged/SUJT", KIND_GLRLM, RADC_GLRLM_2D_SLICE_MERGED, TEXTURE_2D},
    {"glszm_2d", "glszm_2d/8QNN", KIND_GLSZM, RADC_SLICES_AVERAGED, TEXTURE_2D},
    {"gldzm_2d", "gldzm_2d/8QNN", KIND_GLDZM, RADC_SLICES_AVERAGED, TEXTURE_2D},
    {"ngtdm_2d", "ngtdm_2d/8QNN", KIND_NGTDM, RADC_SLICES_AVERAGED, TEXTURE_2D},
    {"ngldm_2d", "ngldm_2d/8QNN", KIND_NGLDM, RADC_SLICES_AVERAGED, TEXTURE_2D},
    {"glcm_25d_direction_merged", "glcm_25d_direction_merged/JJUI", KIND_GLCM, RADC_GLCM_25D_DIRECTION_MERGED, TEXTURE_25D},
    {"glcm_25d_merged", "glcm_25d_merged/ZW7Z", KIND_GLCM, RADC_GLCM_25D_MERGED, TEXTURE_25D},
    {"glrlm_25d_direction_merged", "glrlm_25d_direction_merged/JJUI", KIND_GLRLM, RADC_GLRLM_25D_DIRECTION_MERGED, TEXTURE_25D},
    {"glrlm_25d_merged", "glrlm_25d_merged/ZW7Z", KIND_GLRLM, RADC_GLRLM_25D_MERGED, TEXTURE_25D},
    {"glszm_25d", "glszm_25d/62GR", KIND_GLSZM, RADC_SLICES_MERGED, TEXTURE_25D},
    {"gldzm_25d", "gldzm_25d/62GR", KIND_GLDZM, RADC_SLICES_MERGED, TEXTURE_25D},
    {"ngtdm_25d", "ngtdm_25d/62GR", KIND_NGTDM, RADC_SLICES_MERGED, TEXTURE_25D},
    {"ngldm_25d", "ngldm_25d/62GR", KIND_NGLDM, RADC_SLICES_MERGED, TEXTURE_25D},
};

#define N_TEXTURES (sizeof TEXTURES / sizeof TEXTURES[0])

/* The output string of a family; a family without aggregation method is unchanged. */
static const char *label_of(const char *family)
{
    for (size_t i = 0; i < N_TEXTURES; i++)
        if (strcmp(TEXTURES[i].name, family) == 0)
            return TEXTURES[i].label;
    return family;
}

/* Lines for the user, appended to a caller buffer and cut off when it is full. */
typedef struct {
    char *text;
    size_t size, used;
} notes;

static void note(notes *log, const char *format, ...)
{
    if (!log->text || log->used + 1 >= log->size)
        return;
    va_list args;
    va_start(args, format);
    int n = vsnprintf(log->text + log->used, log->size - log->used, format, args);
    va_end(args);
    if (n > 0)
        log->used += (size_t)n < log->size - log->used ? (size_t)n
                                                       : log->size - log->used - 1;
}

static void add_row(radc_table *t, const char *family, const char *name,
                    const char *code, double value)
{
    if (t->count < RADC_MAX_ROWS)
        t->row[t->count++] = (radc_row){label_of(family), name, code, value};
}

#define ROW(family, name, code) add_row(t, family, #name, code, f->name)

static void add_statistics(radc_table *t, const radc_intensity *f)
{
    ROW(STATISTICS, mean, "Q4LE");
    ROW(STATISTICS, variance, "ECT3");
    ROW(STATISTICS, skewness, "KE2A");
    ROW(STATISTICS, excess_kurtosis, "IPH6");
    ROW(STATISTICS, median, "Y12H");
    ROW(STATISTICS, minimum, "1GSF");
    ROW(STATISTICS, p10, "QG58");
    ROW(STATISTICS, p90, "8DWT");
    ROW(STATISTICS, maximum, "84IY");
    ROW(STATISTICS, interquartile_range, "SALO");
    ROW(STATISTICS, range, "2OJQ");
    ROW(STATISTICS, mean_absolute_deviation, "4FUA");
    ROW(STATISTICS, robust_mean_absolute_deviation, "1128");
    ROW(STATISTICS, median_absolute_deviation, "N72L");
    ROW(STATISTICS, coefficient_of_variation, "7TET");
    ROW(STATISTICS, quartile_coefficient_of_dispersion, "9S40");
    ROW(STATISTICS, energy, "N8CA");
    ROW(STATISTICS, root_mean_square, "5ZWQ");
}

static void add_morphology(radc_table *t, const radc_morphology *f)
{
    ROW(MORPHOLOGY, volume_mesh, "RNU0");
    ROW(MORPHOLOGY, volume_voxel_counting, "YEKZ");
    ROW(MORPHOLOGY, surface_area, "C0JK");
    ROW(MORPHOLOGY, surface_to_volume_ratio, "2PR5");
    ROW(MORPHOLOGY, compactness_1, "SKGS");
    ROW(MORPHOLOGY, compactness_2, "BQWJ");
    ROW(MORPHOLOGY, spherical_disproportion, "KRCK");
    ROW(MORPHOLOGY, sphericity, "QCFX");
    ROW(MORPHOLOGY, asphericity, "25C7");
    ROW(MORPHOLOGY, centre_of_mass_shift, "KLMA");
    ROW(MORPHOLOGY, maximum_3d_diameter, "L0JK");
    ROW(MORPHOLOGY, major_axis_length, "TDIC");
    ROW(MORPHOLOGY, minor_axis_length, "P9VJ");
    ROW(MORPHOLOGY, least_axis_length, "7J51");
    ROW(MORPHOLOGY, elongation, "Q3CK");
    ROW(MORPHOLOGY, flatness, "N17B");
    ROW(MORPHOLOGY, volume_density_aabb, "PBX1");
    ROW(MORPHOLOGY, area_density_aabb, "R59B");
    ROW(MORPHOLOGY, volume_density_aee, "6BDE");
    ROW(MORPHOLOGY, area_density_aee, "RDD2");
    ROW(MORPHOLOGY, volume_density_convex_hull, "R3ER");
    ROW(MORPHOLOGY, area_density_convex_hull, "7T7F");
    ROW(MORPHOLOGY, integrated_intensity, "99N0");
    ROW(MORPHOLOGY, morans_i, "N365");
    ROW(MORPHOLOGY, gearys_c, "NPT7");
}

static void add_local(radc_table *t, const radc_local *f)
{
    ROW(LOCAL, local_intensity_peak, "VJGA");
    ROW(LOCAL, global_intensity_peak, "0F91");
}

static void add_ivh(radc_table *t, const radc_ivh *f)
{
    ROW(IVH, volume_at_intensity_fraction_10, "BC2M");
    ROW(IVH, volume_at_intensity_fraction_90, "BC2M");
    ROW(IVH, intensity_at_volume_fraction_10, "GBPN");
    ROW(IVH, intensity_at_volume_fraction_90, "GBPN");
    ROW(IVH, volume_fraction_difference, "DDTU");
    ROW(IVH, intensity_fraction_difference, "CNV2");
}

static void add_histogram(radc_table *t, const radc_histogram *f)
{
    ROW(HISTOGRAM, mean, "X6K6");
    ROW(HISTOGRAM, variance, "CH89");
    ROW(HISTOGRAM, skewness, "88K1");
    ROW(HISTOGRAM, excess_kurtosis, "C3I7");
    ROW(HISTOGRAM, median, "WIFQ");
    ROW(HISTOGRAM, minimum, "1PR8");
    ROW(HISTOGRAM, p10, "GPMT");
    ROW(HISTOGRAM, p90, "OZ0C");
    ROW(HISTOGRAM, maximum, "3NCY");
    ROW(HISTOGRAM, mode, "AMMC");
    ROW(HISTOGRAM, interquartile_range, "WR0O");
    ROW(HISTOGRAM, range, "5Z3W");
    ROW(HISTOGRAM, mean_absolute_deviation, "D2ZX");
    ROW(HISTOGRAM, robust_mean_absolute_deviation, "WRZB");
    ROW(HISTOGRAM, median_absolute_deviation, "4RNL");
    ROW(HISTOGRAM, coefficient_of_variation, "CWYJ");
    ROW(HISTOGRAM, quartile_coefficient_of_dispersion, "SLWD");
    ROW(HISTOGRAM, entropy, "TLU2");
    ROW(HISTOGRAM, uniformity, "BJ5W");
    ROW(HISTOGRAM, maximum_histogram_gradient, "12CE");
    ROW(HISTOGRAM, maximum_histogram_gradient_intensity, "8E6O");
    ROW(HISTOGRAM, minimum_histogram_gradient, "VQB3");
    ROW(HISTOGRAM, minimum_histogram_gradient_intensity, "RHQZ");
}

static void add_glcm(radc_table *t, const char *family, const radc_glcm *f)
{
    ROW(family, joint_maximum, "GYBY");
    ROW(family, joint_average, "60VM");
    ROW(family, joint_variance, "UR99");
    ROW(family, joint_entropy, "TU9B");
    ROW(family, difference_average, "TF7R");
    ROW(family, difference_variance, "D3YU");
    ROW(family, difference_entropy, "NTRS");
    ROW(family, sum_average, "ZGXS");
    ROW(family, sum_variance, "OEEB");
    ROW(family, sum_entropy, "P6QZ");
    ROW(family, angular_second_moment, "8ZQL");
    ROW(family, contrast, "ACUI");
    ROW(family, dissimilarity, "8S9J");
    ROW(family, inverse_difference, "IB1Z");
    ROW(family, normalised_inverse_difference, "NDRX");
    ROW(family, inverse_difference_moment, "WF0Z");
    ROW(family, normalised_inverse_difference_moment, "1QCO");
    ROW(family, inverse_variance, "E8JP");
    ROW(family, correlation, "NI2N");
    ROW(family, autocorrelation, "QWB0");
    ROW(family, cluster_tendency, "DG8W");
    ROW(family, cluster_shade, "7NFM");
    ROW(family, cluster_prominence, "AE86");
    ROW(family, information_correlation_1, "R8DG");
    ROW(family, information_correlation_2, "JN9H");
}

static void add_glrlm(radc_table *t, const char *family, const radc_glrlm *f)
{
    ROW(family, short_runs_emphasis, "22OV");
    ROW(family, long_runs_emphasis, "W4KF");
    ROW(family, low_grey_level_run_emphasis, "V3SW");
    ROW(family, high_grey_level_run_emphasis, "G3QZ");
    ROW(family, short_run_low_grey_level_emphasis, "HTZT");
    ROW(family, short_run_high_grey_level_emphasis, "GD3A");
    ROW(family, long_run_low_grey_level_emphasis, "IVPO");
    ROW(family, long_run_high_grey_level_emphasis, "3KUM");
    ROW(family, grey_level_non_uniformity, "R5YN");
    ROW(family, normalised_grey_level_non_uniformity, "OVBL");
    ROW(family, run_length_non_uniformity, "W92Y");
    ROW(family, normalised_run_length_non_uniformity, "IC23");
    ROW(family, run_percentage, "9ZK5");
    ROW(family, grey_level_variance, "8CE5");
    ROW(family, run_length_variance, "SXLW");
    ROW(family, run_entropy, "HJ9O");
}

static void add_glszm(radc_table *t, const char *family, const radc_glszm *f)
{
    ROW(family, small_zone_emphasis, "5QRC");
    ROW(family, large_zone_emphasis, "48P8");
    ROW(family, low_grey_level_zone_emphasis, "XMSY");
    ROW(family, high_grey_level_zone_emphasis, "5GN9");
    ROW(family, small_zone_low_grey_level_emphasis, "5RAI");
    ROW(family, small_zone_high_grey_level_emphasis, "HW1V");
    ROW(family, large_zone_low_grey_level_emphasis, "YH51");
    ROW(family, large_zone_high_grey_level_emphasis, "J17V");
    ROW(family, grey_level_non_uniformity, "JNSA");
    ROW(family, normalised_grey_level_non_uniformity, "Y1RO");
    ROW(family, zone_size_non_uniformity, "4JP3");
    ROW(family, normalised_zone_size_non_uniformity, "VB3A");
    ROW(family, zone_percentage, "P30P");
    ROW(family, grey_level_variance, "BYLV");
    ROW(family, zone_size_variance, "3NSA");
    ROW(family, zone_size_entropy, "GU8N");
}

static void add_gldzm(radc_table *t, const char *family, const radc_gldzm *f)
{
    ROW(family, small_distance_emphasis, "0GBI");
    ROW(family, large_distance_emphasis, "MB4I");
    ROW(family, low_grey_level_zone_emphasis, "S1RA");
    ROW(family, high_grey_level_zone_emphasis, "K26C");
    ROW(family, small_distance_low_grey_level_emphasis, "RUVG");
    ROW(family, small_distance_high_grey_level_emphasis, "DKNJ");
    ROW(family, large_distance_low_grey_level_emphasis, "A7WM");
    ROW(family, large_distance_high_grey_level_emphasis, "KLTH");
    ROW(family, grey_level_non_uniformity, "VFT7");
    ROW(family, normalised_grey_level_non_uniformity, "7HP3");
    ROW(family, zone_distance_non_uniformity, "V294");
    ROW(family, normalised_zone_distance_non_uniformity, "IATH");
    ROW(family, zone_percentage, "VIWW");
    ROW(family, grey_level_variance, "QK93");
    ROW(family, zone_distance_variance, "7WT1");
    ROW(family, zone_distance_entropy, "GBDU");
}

static void add_ngtdm(radc_table *t, const char *family, const radc_ngtdm *f)
{
    ROW(family, coarseness, "QCDE");
    ROW(family, contrast, "65HE");
    ROW(family, busyness, "NQ30");
    ROW(family, complexity, "HDEZ");
    ROW(family, strength, "1X9X");
}

static void add_ngldm(radc_table *t, const char *family, const radc_ngldm *f)
{
    ROW(family, low_dependence_emphasis, "SODN");
    ROW(family, high_dependence_emphasis, "IMOQ");
    ROW(family, low_grey_level_count_emphasis, "TL9H");
    ROW(family, high_grey_level_count_emphasis, "OAE7");
    ROW(family, low_dependence_low_grey_level_emphasis, "EQ3F");
    ROW(family, low_dependence_high_grey_level_emphasis, "JA6D");
    ROW(family, high_dependence_low_grey_level_emphasis, "NBZI");
    ROW(family, high_dependence_high_grey_level_emphasis, "9QMG");
    ROW(family, grey_level_non_uniformity, "FP8K");
    ROW(family, normalised_grey_level_non_uniformity, "5SPA");
    ROW(family, dependence_count_non_uniformity, "Z87G");
    ROW(family, normalised_dependence_count_non_uniformity, "OKJI");
    ROW(family, dependence_count_percentage, "6XV8");
    ROW(family, grey_level_variance, "1PFV");
    ROW(family, dependence_count_variance, "DNX2");
    ROW(family, dependence_count_entropy, "FCBV");
    ROW(family, dependence_count_energy, "CAS9");
}

/* True if 'name' is the family, with or without its aggregation code. */
static int names_family(const char *name, const char *family)
{
    return strcmp(name, family) == 0 || strcmp(name, label_of(family)) == 0;
}

int radc_is_family(const char *name)
{
    static const char *const others[] = {STATISTICS, MORPHOLOGY, LOCAL, IVH, HISTOGRAM};
    for (size_t k = 0; k < sizeof others / sizeof others[0]; k++)
        if (names_family(name, others[k]))
            return 1;
    for (size_t k = 0; k < N_TEXTURES; k++)
        if (names_family(name, TEXTURES[k].name))
            return 1;
    return 0;
}

static int selected(const radc_settings *o, const char *family)
{
    return !o->family || names_family(o->family, family);
}

/* The bits of the texture dimensions asked for; 0 if the value is unknown. */
static int texture_bits(const char *texture)
{
    if (!texture || strcmp(texture, "3d") == 0)
        return TEXTURE_3D;
    if (strcmp(texture, "2d") == 0)
        return TEXTURE_2D;
    if (strcmp(texture, "2.5d") == 0)
        return TEXTURE_25D;
    return strcmp(texture, "all") == 0 ? TEXTURE_3D | TEXTURE_2D | TEXTURE_25D : 0;
}

/* A family asked for by name is computed whatever --texture says. */
static int selected_texture(const radc_settings *o, const texture_family *t)
{
    return o->family ? names_family(o->family, t->name)
                     : (texture_bits(o->texture) & t->texture) != 0;
}

/* "l1,l2[,l3]" with 'axes' orders from 0 and a sum of 1 to 10. */
static int parse_order(const char *s, int axes, int order[3])
{
    int sum = 0;
    order[0] = order[1] = order[2] = 0;
    for (int a = 0; a < axes; a++) {
        if (*s < '0' || *s > '9')
            return -1;
        for (; *s >= '0' && *s <= '9' && order[a] <= 10; s++)
            order[a] = 10 * order[a] + (*s - '0');
        sum += order[a];
        if (*s != (a + 1 < axes ? ',' : '\0'))
            return -1;
        s += a + 1 < axes;
    }
    return sum >= 1 && sum <= 10 ? 0 : -1;
}

static const char *const PADDINGS[] = {"zero", "nearest", "periodic", "mirror"};

/* Index of 'name' in PADDINGS, the order of radc_padding; -1 if unknown. */
static int padding_of(const char *name)
{
    for (int k = 0; name && k < 4; k++)
        if (strcmp(name, PADDINGS[k]) == 0)
            return k;
    return -1;
}

void radc_settings_default(radc_settings *o)
{
    *o = (radc_settings){.width = NAN, .minimum = NAN, .ivh_width = NAN, .log_sigma = NAN, .log_cutoff = NAN, .laws_energy = -1, .gabor_sigma = NAN, .gabor_lambda = NAN, .gabor_gamma = NAN,
        .gabor_theta = NAN, .gabor_theta_step = NAN, .max_levels = RADC_GLCM_MAX_LEVELS,
                         .max_pair_voxels = RADC_MAX_PAIR_VOXELS,
                         .reseg_min = NAN, .reseg_max = NAN,
                         .reseg_sigma = NAN, .spacing = NAN};
}

/* NaN (not given) or a finite number, above 0 if 'positive'. */
static int valid_number(double x, int positive)
{
    return isnan(x) || (isfinite(x) && (!positive || x > 0));
}

int radc_settings_check(const radc_settings *o, char *err, size_t errlen)
{
    if (o->family && !radc_is_family(o->family))
        return radc_fail(err, errlen, "unknown family %s", o->family);
    if (o->interpolation && strcmp(o->interpolation, "linear") != 0 &&
        strcmp(o->interpolation, "cubic-spline") != 0)
        return radc_fail(err, errlen, "unknown interpolation %s", o->interpolation);
    if (!texture_bits(o->texture))
        return radc_fail(err, errlen, "unknown texture %s", o->texture);
    if (o->bins < 0 || o->bins > RADC_MAX_LEVELS || o->max_levels < 1 ||
        o->max_levels > RADC_MAX_LEVELS || !valid_number(o->width, 1) ||
        !valid_number(o->minimum, 0) || !valid_number(o->reseg_min, 0) ||
        !valid_number(o->reseg_max, 0) || !valid_number(o->reseg_sigma, 1) ||
        !valid_number(o->spacing, 1) || !valid_number(o->ivh_width, 1) ||
        o->ivh_bins < 0 || o->ivh_bins > RADC_MAX_LEVELS)
        return radc_fail(err, errlen, "a setting is out of its range");

    int fbs = !isnan(o->width);
    int set_minimum = !isnan(o->minimum);
    const char *problem = NULL;
    int filtering = o->filter != NULL;
    int mean = filtering && strcmp(o->filter, "mean") == 0;
    int log_filter = filtering && strcmp(o->filter, "log") == 0;
    int wavelet = filtering && strcmp(o->filter, "wavelet") == 0;
    int wavelet_option = o->wavelet_family || o->wavelet_subband || o->wavelet_level;
    int rotation_option = o->rotation_invariant || o->pooling;
    int laws = filtering && strcmp(o->filter, "laws") == 0;
    int laws_option = o->laws_kernels || o->laws_energy >= 0;
    int gabor = filtering && strcmp(o->filter, "gabor") == 0;
    int gabor_option = !isnan(o->gabor_sigma) || !isnan(o->gabor_lambda) ||
                       !isnan(o->gabor_gamma) || !isnan(o->gabor_theta) ||
                       !isnan(o->gabor_theta_step);
    int simoncelli = filtering && strcmp(o->filter, "simoncelli") == 0;
    if (filtering && !mean && !log_filter && !wavelet && !laws && !gabor && !simoncelli)
        return radc_fail(err, errlen, "unknown filter %s", o->filter);
    if (mean && (o->mean_support == 0 || !o->filter_dims || !o->boundary))
        return radc_fail(err, errlen, "--filter mean needs --mean-support, --filter-dims "
                                      "and --boundary");
    if (log_filter && (isnan(o->log_sigma) || isnan(o->log_cutoff) || !o->filter_dims ||
                       !o->boundary))
        return radc_fail(err, errlen, "--filter log needs --log-sigma, --log-cutoff, "
                                      "--filter-dims and --boundary");
    if (wavelet && (!o->wavelet_family || !o->wavelet_subband || !o->wavelet_level ||
                    !o->filter_dims || !o->boundary))
        return radc_fail(err, errlen, "--filter wavelet needs --wavelet-family, "
                         "--wavelet-subband, --wavelet-level, --filter-dims and --boundary");
    if (laws && (!o->laws_kernels || !o->filter_dims || !o->boundary))
        return radc_fail(err, errlen, "--filter laws needs --laws-kernels, --filter-dims "
                                      "and --boundary");
    if (gabor && (isnan(o->gabor_sigma) || isnan(o->gabor_lambda) ||
                  isnan(o->gabor_gamma) || !o->filter_dims || !o->boundary))
        return radc_fail(err, errlen, "--filter gabor needs --gabor-sigma, --gabor-lambda, "
                         "--gabor-gamma, --filter-dims and --boundary");
    if (gabor && !o->rotation_invariant &&
        (isnan(o->gabor_theta) || !isnan(o->gabor_theta_step)))
        return radc_fail(err, errlen, "--filter gabor needs --gabor-theta, or "
                         "--rotation-invariant with --gabor-theta-step and --pooling");
    if (gabor && o->rotation_invariant &&
        (!isnan(o->gabor_theta) || isnan(o->gabor_theta_step)))
        return radc_fail(err, errlen, "with --rotation-invariant, --filter gabor needs "
                         "--gabor-theta-step and takes no --gabor-theta");
    if (!filtering && (wavelet_option || rotation_option || laws_option || gabor_option))
        return radc_fail(err, errlen, "gabor, laws, wavelet and rotation options need "
                                      "--filter");
    if (simoncelli && (!o->simoncelli_level || !o->filter_dims || !o->boundary))
        return radc_fail(err, errlen, "--filter simoncelli needs --simoncelli-level, "
                                      "--filter-dims and --boundary");
    if (o->riesz_order && !filtering)
        return radc_fail(err, errlen, "--riesz-order needs --filter log or simoncelli");
    if (o->riesz_order && !log_filter && !simoncelli)
        return radc_fail(err, errlen, "--riesz-order goes with --filter log or simoncelli, "
                                      "not %s", o->filter);
    if (!simoncelli && o->simoncelli_level)
        return radc_fail(err, errlen, filtering ? "--simoncelli-level belongs to --filter "
                                                  "simoncelli"
                                                : "--simoncelli-level needs --filter");
    if (!gabor && gabor_option)
        return radc_fail(err, errlen, "--gabor-... options belong to --filter gabor");
    if (gabor && !isnan(o->gabor_theta_step)) {
        double turns = 2.0 * acos(-1.0) / o->gabor_theta_step;
        if (!(turns >= 0.999 && turns <= 3600.5 && fabs(turns - floor(turns + 0.5)) < 1e-3))
            return radc_fail(err, errlen, "--gabor-theta-step must divide a full turn, "
                             "such as pi/8");
    }
    if (gabor && !(o->gabor_sigma > 0 && o->gabor_lambda > 0 && o->gabor_gamma > 0))
        return radc_fail(err, errlen, "--gabor-sigma, --gabor-lambda and --gabor-gamma "
                                      "must be above 0");
    if (!laws && laws_option)
        return radc_fail(err, errlen, "--laws-... options belong to --filter laws");
    if (!wavelet && wavelet_option)
        return radc_fail(err, errlen, "--wavelet-... options belong to --filter wavelet");
    if (!wavelet && !laws && !gabor && rotation_option)
        return radc_fail(err, errlen, "--rotation-invariant and --pooling do not belong to "
                         "--filter %s", o->filter);
    if (!o->rotation_invariant != !o->pooling)
        return radc_fail(err, errlen, "--rotation-invariant and --pooling need each other");
    if (o->pooling && strcmp(o->pooling, "average") != 0 && strcmp(o->pooling, "max") != 0 &&
        strcmp(o->pooling, "min") != 0)
        return radc_fail(err, errlen, "--pooling must be average, max or min");
    if (!filtering && (o->mean_support != 0 || !isnan(o->log_sigma) ||
                       !isnan(o->log_cutoff) || o->filter_dims || o->boundary ||
                       o->response_path || o->response_float64))
        return radc_fail(err, errlen, "filter options, --write-response and --response-type "
                                      "need --filter");
    if (!mean && o->mean_support != 0)
        return radc_fail(err, errlen, "--mean-support belongs to --filter mean");
    if (!log_filter && (!isnan(o->log_sigma) || !isnan(o->log_cutoff)))
        return radc_fail(err, errlen, "--log-sigma and --log-cutoff belong to --filter log");
    if (mean && (o->mean_support < 1 || o->mean_support % 2 == 0))
        return radc_fail(err, errlen, "--mean-support must be an odd number");
    if (log_filter && !(o->log_sigma > 0 && isfinite(o->log_sigma) && o->log_cutoff > 0 &&
                        isfinite(o->log_cutoff)))
        return radc_fail(err, errlen, "--log-sigma and --log-cutoff must be above 0");
    if (filtering && strcmp(o->filter_dims, "2d") != 0 && strcmp(o->filter_dims, "3d") != 0)
        return radc_fail(err, errlen, "--filter-dims must be 2d or 3d");
    if (filtering && padding_of(o->boundary) < 0)
        return radc_fail(err, errlen, "--boundary must be zero, nearest, periodic or mirror");
    if (o->riesz_order) {
        int order[3];
        if (parse_order(o->riesz_order, strcmp(o->filter_dims, "2d") == 0 ? 2 : 3,
                        order) != 0)
            return radc_fail(err, errlen, "--riesz-order needs one order per filtered "
                             "axis, such as 1,0,0 (2D: 1,0), with a sum of 1 to 10");
    }
    if (o->response_float64 && !o->response_path)
        return radc_fail(err, errlen, "--response-type needs --write-response");
    if (o->ivh_bins && !isnan(o->ivh_width))
        problem = "--ivh-bin-number and --ivh-bin-size exclude each other";
    else if (!isnan(o->spacing) != (o->interpolation != NULL))
        problem = "--interpolate-2d or -3d and --interpolation need each other";
    else if (o->reseg_min > o->reseg_max) /* false if either is NaN */
        problem = "--reseg-min is above --reseg-max";
    else if (o->bins && fbs)
        problem = "--bin-number and --bin-size exclude each other";
    else if (set_minimum && o->roi_minimum)
        problem = "--bin-min and --bin-min-roi exclude each other";
    else if (!fbs && (set_minimum || o->roi_minimum))
        problem = "--bin-min and --bin-min-roi need --bin-size";
    /* IBSI Q3RU: the lower bound is user-set or data-driven, never implied. */
    else if (fbs && !set_minimum && !o->roi_minimum)
        problem = "--bin-size needs --bin-min M or --bin-min-roi";
    else if (o->family && strcmp(o->family, STATISTICS) != 0 &&
             strcmp(o->family, MORPHOLOGY) != 0 && strcmp(o->family, LOCAL) != 0 &&
             strcmp(o->family, IVH) != 0 && !o->bins && !fbs)
        problem = "this family needs --bin-number or --bin-size";
    if (problem) {
        return radc_fail(err, errlen, "%s", problem);
    }
    return 0;
}

/* The settings are reported so that they can be stated with the results. */
static void report_discretisation(const radc_settings *o, const double *values, size_t n,
                                  notes *log)
{
    double min = values[0], max = values[0];
    for (size_t i = 1; i < n; i++) {
        min = fmin(min, values[i]);
        max = fmax(max, values[i]);
    }
    if (o->bins)
        note(log, "radc: discretisation: fixed bin number %d, "
                        "ROI range %.10g to %.10g\n", o->bins, min, max);
    else {
        double lowest = o->roi_minimum ? min : o->minimum;
        note(log, "radc: discretisation: fixed bin size %.10g, minimum %.10g (%s)",
                o->width, lowest, o->roi_minimum ? "ROI minimum" : "user-set");
        /* With an upper re-segmentation bound, also show where it would fall. */
        if (!isnan(o->reseg_max) && !o->filter)
            note(log, ", ROI maximum in bin %.0f, upper bound %.10g in bin %.0f",
                    floor((max - lowest) / o->width) + 1, o->reseg_max,
                    floor((o->reseg_max - lowest) / o->width) + 1);
        note(log, "\n");
    }
}

/* The features of one texture family. */
typedef struct {
    int computed;
    union {
        radc_glcm glcm;
        radc_glrlm glrlm;
        radc_glszm glszm;
        radc_gldzm gldzm;
        radc_ngtdm ngtdm;
        radc_ngldm ngldm;
    } u, left_out; /* left_out: values per feature that were not part of a mean */
} texture_result;

typedef struct {
    notes log;
    radc_intensity statistics;
    radc_morphology morphology;
    int has_morphology;
    radc_local local;
    int has_local;
    radc_ivh ivh;
    int has_ivh;
    radc_histogram histogram;
    texture_result texture[N_TEXTURES];
    int skipped;                  /* a selected family failed */
} results;

static void add_texture(radc_table *table, const texture_family *t,
                        const texture_result *x, int counts);

/* Names the features whose mean left out undefined values, and how many. */
static void note_left_out(const texture_family *t, const texture_result *x, notes *log)
{
    radc_table counts; /* the count struct read with the feature names */
    counts.count = 0;
    add_texture(&counts, t, x, 1);
    for (size_t i = 0; i < counts.count; i++)
        if (counts.row[i].value > 0)
            note(log, "radc: %s: %s left out of the mean for %.0f undefined value%s\n",
                 t->name, counts.row[i].name, counts.row[i].value,
                 counts.row[i].value > 1 ? "s" : "");
}

/* A texture family that fails is skipped with its reason; the others go on. */
static void compute_texture(const radc_settings *o, const texture_family *t,
                            const int *volume, const int *morph, const radc_image *mask,
                            int ng, texture_result *out, results *r)
{
    char reason[256] = "";
    size_t nx = mask->nx, ny = mask->ny, nz = mask->nz;
    int status = -1, undefined = 0;
    switch (t->kind) {
    case KIND_GLCM:
        status = radc_glcm_compute_counted(volume, nx, ny, nz, ng, o->max_levels,
                                   (radc_glcm_method)t->method, &out->u.glcm,
                                   &out->left_out.glcm,
                                   reason, sizeof reason);
        undefined = status == 0 && isnan(out->u.glcm.joint_maximum);
        break;
    case KIND_GLRLM:
        status = radc_glrlm_compute_counted(volume, nx, ny, nz, ng, o->max_levels,
                                    (radc_glrlm_method)t->method, &out->u.glrlm,
                                   &out->left_out.glrlm,
                                    reason, sizeof reason);
        break;
    case KIND_GLSZM:
        status = radc_glszm_compute_by(volume, nx, ny, nz, ng, o->max_levels,
                                       (radc_slices)t->method, &out->u.glszm,
                                       &out->left_out.glszm,
                                       reason, sizeof reason);
        break;
    case KIND_GLDZM:
        status = radc_gldzm_compute_by(volume, morph, nx, ny, nz, ng, o->max_levels,
                                       (radc_slices)t->method, &out->u.gldzm,
                                       &out->left_out.gldzm,
                                       reason, sizeof reason);
        break;
    case KIND_NGTDM:
        status = radc_ngtdm_compute_by(volume, nx, ny, nz, ng, o->max_levels,
                                       (radc_slices)t->method, &out->u.ngtdm,
                                       &out->left_out.ngtdm,
                                       reason, sizeof reason);
        undefined = status == 0 && isnan(out->u.ngtdm.coarseness);
        break;
    default:
        status = radc_ngldm_compute_by(volume, nx, ny, nz, ng, o->max_levels,
                                       (radc_slices)t->method, &out->u.ngldm,
                                       &out->left_out.ngldm,
                                       reason, sizeof reason);
        break;
    }
    if (status != 0) {
        note(&r->log, "radc: skipped %s: %s\n", t->name, reason);
        r->skipped = 1;
        return;
    }
    out->computed = 1;
    note_left_out(t, out, &r->log);
    if (undefined)
        note(&r->log, "radc: %s is nan: the ROI has no neighbouring voxels\n", t->name);
}

static void add_texture(radc_table *table, const texture_family *t,
                        const texture_result *x, int counts)
{
    switch (t->kind) {
    case KIND_GLCM:  add_glcm(table, t->name, counts ? &x->left_out.glcm : &x->u.glcm); break;
    case KIND_GLRLM: add_glrlm(table, t->name, counts ? &x->left_out.glrlm : &x->u.glrlm); break;
    case KIND_GLSZM: add_glszm(table, t->name, counts ? &x->left_out.glszm : &x->u.glszm); break;
    case KIND_GLDZM: add_gldzm(table, t->name, counts ? &x->left_out.gldzm : &x->u.gldzm); break;
    case KIND_NGTDM: add_ngtdm(table, t->name, counts ? &x->left_out.ngtdm : &x->u.ngtdm); break;
    default:         add_ngldm(table, t->name, counts ? &x->left_out.ngldm : &x->u.ngldm); break;
    }
}

/*
 * The intensity-volume histogram, discretised as the options say. Without one, the
 * intensities are taken as discrete (integers); if they are not, the family is left
 * out with a note, and counts as skipped only if it was asked for by name.
 */
static void ivh(const radc_settings *o, const double *values, size_t n, results *r)
{
    char reason[256] = "";
    radc_ivh_range g;
    int status;
    if (o->ivh_bins)
        status = radc_ivh_fbn(values, n, o->ivh_bins, &r->ivh, &g, reason, sizeof reason);
    else if (!isnan(o->ivh_width))
        status = radc_ivh_fbs(values, n, o->ivh_width, o->filter ? NAN : o->reseg_min,
                              o->filter ? NAN : o->reseg_max, &r->ivh, &g, reason,
                              sizeof reason);
    else
        status = radc_ivh_discrete(values, n, o->filter ? NAN : o->reseg_min,
                                   o->filter ? NAN : o->reseg_max, &r->ivh, &g,
                                   reason, sizeof reason);
    if (status != 0) {
        note(&r->log, "radc: skipped " IVH ": %s\n", reason);
        if (o->ivh_bins || !isnan(o->ivh_width) || o->family)
            r->skipped = 1;
        return;
    }
    r->has_ivh = 1;
    if (o->ivh_bins)
        note(&r->log, "radc: intensity-volume histogram: fixed bin number %d, "
                      "range %.10g to %.10g\n", o->ivh_bins, g.low, g.high);
    else if (!isnan(o->ivh_width))
        note(&r->log, "radc: intensity-volume histogram: fixed bin size %.10g, "
                      "range %.10g to %.10g\n", g.step, g.low, g.high);
    else
        note(&r->log, "radc: IVH: no discretisation, integer intensities used directly, "
                      "range %.10g to %.10g\n", g.low, g.high);
}

static radc_pooling pooling_of(const radc_settings *o)
{
    if (!o->pooling)
        return RADC_POOL_NONE;
    return strcmp(o->pooling, "average") == 0 ? RADC_POOL_AVERAGE
           : strcmp(o->pooling, "max") == 0   ? RADC_POOL_MAX
                                              : RADC_POOL_MIN;
}

/*
 * Filters the whole image into 'response' (IBSI 2: before any cropping), writes it
 * if asked, and reports the settings.
 */
static int filter(const radc_settings *o, const radc_image *img, radc_image *response,
                  notes *log, char *err, size_t errlen)
{
    int in_plane = strcmp(o->filter_dims, "2d") == 0;
    radc_padding padding = (radc_padding)padding_of(o->boundary);
    const char *dims = in_plane ? "2D" : "3D";
    if (o->riesz_order) {
        int order[3];
        if (parse_order(o->riesz_order, in_plane ? 2 : 3, order) != 0)
            return radc_fail(err, errlen, "invalid Riesz order");
        int log_base = strcmp(o->filter, "log") == 0;
        int status = log_base ? radc_filter_riesz_log(img, order, o->log_sigma,
                                                      o->log_cutoff, in_plane, padding,
                                                      response, err, errlen)
                              : radc_filter_riesz_simoncelli(img, order,
                                                             o->simoncelli_level, in_plane,
                                                             padding, response, err, errlen);
        if (status != 0)
            return -1;
        char base[96];
        if (log_base)
            snprintf(base, sizeof base, "LoG, sigma %.10g mm, cutoff %.10g", o->log_sigma,
                     o->log_cutoff);
        else
            snprintf(base, sizeof base, "Simoncelli, level %d", o->simoncelli_level);
        note(log, "radc: filter: Riesz order %s of %s, %s, %s padding\n", o->riesz_order,
             base, dims, o->boundary);
    } else if (strcmp(o->filter, "mean") == 0) {
        if (radc_filter_mean(img, o->mean_support, in_plane, padding, response, err,
                             errlen) != 0)
            return -1;
        note(log, "radc: filter: mean, support %d, %s, %s padding\n", o->mean_support,
             dims, o->boundary);
    } else if (strcmp(o->filter, "wavelet") == 0) {
        if (radc_filter_wavelet(img, o->wavelet_family, o->wavelet_subband,
                                o->wavelet_level, in_plane, padding, pooling_of(o),
                                response, err, errlen) != 0)
            return -1;
        note(log, "radc: filter: wavelet %s, %s, level %d, %s%s%s, %s, %s padding\n",
             o->wavelet_family, o->wavelet_subband, o->wavelet_level,
             o->pooling ? "rotation invariant, " : "one orientation",
             o->pooling ? o->pooling : "", o->pooling ? " pooling" : "", dims,
             o->boundary);
    } else if (strcmp(o->filter, "laws") == 0) {
        if (radc_filter_laws(img, o->laws_kernels, o->laws_energy, in_plane, padding,
                             pooling_of(o), response, err, errlen) != 0)
            return -1;
        char energy[48] = "response map";
        if (o->laws_energy >= 0)
            snprintf(energy, sizeof energy, "energy map, distance %d", o->laws_energy);
        note(log, "radc: filter: Laws %s, %s, %s%s%s, %s, %s padding\n", o->laws_kernels,
             energy, o->pooling ? "rotation invariant, " : "one orientation",
             o->pooling ? o->pooling : "", o->pooling ? " pooling" : "", dims,
             o->boundary);
    } else if (strcmp(o->filter, "gabor") == 0) {
        radc_gabor g = {o->gabor_sigma, o->gabor_lambda, o->gabor_gamma, o->gabor_theta, 0,
                        pooling_of(o), 0};
        if (o->rotation_invariant)
            g.orientations = (int)floor(2.0 * acos(-1.0) / o->gabor_theta_step + 0.5);
        if (radc_filter_gabor(img, &g, in_plane, padding, response, err, errlen) != 0)
            return -1;
        char turn[64];
        if (g.orientations)
            snprintf(turn, sizeof turn, "%d orientations, %s pooling", g.orientations,
                     o->pooling);
        else
            snprintf(turn, sizeof turn, "theta %.10g", g.theta);
        note(log, "radc: filter: Gabor, sigma %.10g mm, lambda %.10g mm, gamma %.10g, %s, "
                  "%s, %s padding\n", g.sigma, g.lambda, g.gamma, turn,
             in_plane ? "2D" : "3 orthogonal planes", o->boundary);
    } else if (strcmp(o->filter, "simoncelli") == 0) {
        if (radc_filter_simoncelli(img, o->simoncelli_level, in_plane, padding, response,
                                   err, errlen) != 0)
            return -1;
        note(log, "radc: filter: Simoncelli, level %d, %s, %s padding%s\n",
             o->simoncelli_level, dims, o->boundary,
             padding == RADC_PAD_PERIODIC
                 ? ""
                 : " by half the image (padding rule verified only through 10.b.1)");
    } else {
        size_t size[3];
        if (radc_filter_log(img, o->log_sigma, o->log_cutoff, in_plane, padding,
                                   response, size, err, errlen) != 0)
            return -1;
        note(log, "radc: filter: LoG, sigma %.10g mm, cutoff %.10g, kernel %zu x %zu x %zu "
                  "voxels, %s, %s padding\n", o->log_sigma, o->log_cutoff, size[0], size[1],
             size[2], dims, o->boundary);
    }
    if (o->response_path &&
        radc_image_write(o->response_path, response, o->response_float64, err, errlen) != 0)
        return -1;
    return 0;
}

/* Resamples image and mask (IBSI VTM2) and reports the new grid. */
static int interpolate(const radc_settings *o, radc_image *img, radc_image *mask,
                       notes *log, char *err, size_t errlen)
{
    if (img->nx != mask->nx || img->ny != mask->ny || img->nz != mask->nz) {
        snprintf(err, errlen, "image and mask differ in size");
        return -1;
    }
    const double spacing[3] = {o->spacing, o->spacing,
                               o->in_plane ? fabs(img->spacing[2]) : o->spacing};
    radc_interpolation method = strcmp(o->interpolation, "linear") == 0
        ? RADC_LINEAR : RADC_CUBIC_SPLINE;
    size_t total = mask->nx * mask->ny * mask->nz;
    for (size_t i = 0; i < total; i++)
        mask->data[i] = mask->data[i] > 0.5;

    radc_image new_img = {0}, new_mask = {0};
    /* The mask shares the grid of the image, so it takes the image spacing. */
    for (int a = 0; a < 3; a++)
        mask->spacing[a] = img->spacing[a];
    if (radc_interpolate(img, spacing, method, &new_img, err, errlen) != 0 ||
        radc_interpolate(mask, spacing, RADC_LINEAR, &new_mask, err, errlen) != 0) {
        radc_image_free(&new_img);
        return -1;
    }
    radc_mask_threshold(&new_mask);
    if (o->round)
        radc_image_round(&new_img);
    radc_image_free(img);
    radc_image_free(mask);
    *img = new_img;
    *mask = new_mask;
    note(log, "radc: interpolation: %s to %.10g mm, %s, grid %zu x %zu x %zu\n",
            o->in_plane ? "2D" : "3D", o->spacing, o->interpolation,
            img->nx, img->ny, img->nz);
    return 0;
}

/* True if all ROI voxels share one z index. */
static int one_slice(const radc_image *mask)
{
    size_t slice = mask->nx * mask->ny, first = mask->nz;
    for (size_t i = 0; i < slice * mask->nz; i++) {
        if (!(mask->data[i] > 0.5))
            continue;
        if (first == mask->nz)
            first = i / slice;
        else if (i / slice != first)
            return 0;
    }
    return first < mask->nz;
}

/* Discretises the ROI once and computes the selected families that need it. */
static int binned_features(const radc_settings *o, const radc_image *mask,
                           const radc_image *morph_mask, const double *values,
                           size_t n, results *out, char *err, size_t errlen)
{
    /* 'total' doubles were already allocated for the mask, so this cannot overflow. */
    size_t total = mask->nx * mask->ny * mask->nz;
    int *levels = malloc(n * sizeof *levels);
    int *volume = malloc(total * sizeof *volume);
    int *morph = malloc(total * sizeof *morph);
    int ng = 0, status = -1;

    if (!levels || !volume || !morph) {
        snprintf(err, errlen, "out of memory");
    } else {
        status = o->bins
            ? radc_discretise_fbn(values, n, o->bins, levels, &ng, err, errlen)
            : radc_discretise_fbs(values, n, o->width, o->minimum, levels, &ng, err, errlen);
    }
    if (status == 0)
        report_discretisation(o, values, n, &out->log);
    if (status == 0 && selected(o, HISTOGRAM))
        status = radc_histogram_compute(levels, n, ng, &out->histogram, err, errlen);
    if (status == 0)
        status = radc_roi_volume(mask, levels, n, volume, err, errlen);
    if (status == 0) {
        for (size_t i = 0; i < total; i++)
            morph[i] = morph_mask->data[i] > 0.5;
        int directional = 0; /* a 3D GLCM or GLRLM was computed */
        for (size_t i = 0; i < N_TEXTURES; i++) {
            const texture_family *t = &TEXTURES[i];
            if (!selected_texture(o, t))
                continue;
            compute_texture(o, t, volume, morph, mask, ng, &out->texture[i], out);
            if (t->texture == TEXTURE_3D && (t->kind == KIND_GLCM || t->kind == KIND_GLRLM))
                directional |= out->texture[i].computed;
        }
        if (directional && one_slice(mask))
            note(&out->log, "radc: the ROI spans one slice: 3D texture features dominated by "
                            "through-plane directions\n");
    }

    free(levels);
    free(volume);
    free(morph);
    return status;
}

int radc_run(radc_image *img, radc_image *mask, const radc_settings *o,
             radc_table *table, int *partial, char *log, size_t loglen,
             char *err, size_t errlen)
{
    table->count = 0;
    *partial = 0;
    if (log && loglen)
        log[0] = '\0';
    if (radc_settings_check(o, err, errlen) != 0)
        return -1;

    /* Without a bin option only the intensity statistics can be computed. */
    int binned = o->bins || !isnan(o->width);
    int want_statistics = selected(o, STATISTICS);
    int want_morphology = selected(o, MORPHOLOGY);
    int want_local = selected(o, LOCAL);
    int want_binned = binned && !(o->family && (strcmp(o->family, STATISTICS) == 0 ||
                                               strcmp(o->family, MORPHOLOGY) == 0 ||
                                               strcmp(o->family, LOCAL) == 0 ||
                                               strcmp(o->family, IVH) == 0));

    int resegment = !isnan(o->reseg_min) || !isnan(o->reseg_max) || !isnan(o->reseg_sigma);
    double lowest = -INFINITY, highest = INFINITY; /* re-segmentation range used */
    radc_image kept = {0}, response = {0};
    const radc_image *roi = mask; /* the intensity mask */
    results r = {.log = {log, loglen, 0}};
    double *values = NULL;
    size_t n = 0;
    int status = -1;

    int loaded = 1;
    /* IBSI order: round after loading, then re-segment the intensity mask. */
    if (loaded && o->round)
        radc_image_round(img);
    if (loaded && !isnan(o->spacing))
        loaded = interpolate(o, img, mask, &r.log, err, errlen) == 0;
    if (loaded && o->filter) {
        loaded = img->nx == mask->nx && img->ny == mask->ny && img->nz == mask->nz;
        if (!loaded)
            radc_fail(err, errlen, "image and mask differ in size");
        else
            loaded = filter(o, img, &response, &r.log, err, errlen) == 0;
    }
    /* After interpolation, whose grid depends on the size of the whole image, and
       after filtering, which uses the surroundings of the ROI. */
    if (loaded) {
        size_t margin[3];
        radc_local_reach(img->spacing, margin);
        if (o->filter) {
            /* The filtered image is cut with the same box, by a copy of the mask. */
            radc_image same = *mask;
            size_t total = mask->nx * mask->ny * mask->nz;
            same.data = malloc(total * sizeof *same.data);
            loaded = same.data != NULL;
            if (loaded) {
                memcpy(same.data, mask->data, total * sizeof *same.data);
                radc_image_crop(&response, &same, margin);
                radc_image_free(&same);
            } else {
                radc_fail(err, errlen, "out of memory");
            }
        }
        radc_image_crop(img, mask, margin);
    }
    /* Several re-segmentation methods combine as the intersection (IBSI IF9H). */
    if (loaded && !isnan(o->reseg_sigma))
        loaded = radc_outlier_bounds(img, mask, o->reseg_sigma, &lowest, &highest,
                                     err, errlen) == 0;
    if (loaded && resegment) {
        lowest = fmax(lowest, o->reseg_min); /* fmax ignores a NaN bound */
        highest = fmin(highest, o->reseg_max);
        loaded = radc_resegment(img, mask, lowest, highest, &kept, err, errlen) == 0;
        roi = &kept;
    }
    /* Re-segmentation used the unfiltered intensities; features use the response. */
    if (loaded && o->filter)
        memcpy(img->data, response.data, img->nx * img->ny * img->nz * sizeof *img->data);

    /* Features are returned only if everything that must succeed did. */
    if (loaded &&
        radc_roi_extract(img, roi, &values, &n, err, errlen) == 0 &&
        (!want_statistics ||
         radc_intensity_compute(values, n, &r.statistics, err, errlen) == 0) &&
        (!want_binned ||
         binned_features(o, roi, mask, values, n, &r, err, errlen) == 0)) {
        /* Like the texture families, a failing morphology is skipped with its reason. */
        if (want_morphology) {
            char reason[256] = "";
            if (radc_morphology_compute(img, mask, roi, o->max_pair_voxels,
                                        &r.morphology, reason, sizeof reason) == 0) {
                r.has_morphology = 1;
                if (n > o->max_pair_voxels) {
                    note(&r.log, "radc: morans_i and gearys_c are nan: %zu voxels in the "
                                    "ROI, --max-pair-voxels is %zu\n", n, o->max_pair_voxels);
                    r.skipped = 1;
                }
                if (isnan(r.morphology.volume_density_convex_hull))
                    note(&r.log, "radc: the mesh vertices do not span a volume: the convex hull "
                          "features and the diameter are nan\n");
            } else {
                note(&r.log, "radc: skipped " MORPHOLOGY ": %s\n", reason);
                r.skipped = 1;
            }
        }
        if (selected(o, IVH))
            ivh(o, values, n, &r);
        if (want_local) {
            char reason[256] = "";
            if (radc_local_compute(img, roi, &r.local, reason, sizeof reason) == 0) {
                r.has_local = 1;
            } else {
                note(&r.log, "radc: skipped " LOCAL ": %s\n", reason);
                r.skipped = 1;
            }
        }
        if (o->round)
            note(&r.log, "radc: intensities rounded to integers\n");
        if (resegment) {
            size_t before = 0;
            for (size_t i = 0; i < mask->nx * mask->ny * mask->nz; i++)
                before += mask->data[i] > 0.5;
            note(&r.log, "radc: re-segmentation: range %.10g to %.10g, %zu of %zu "
                            "voxels removed", lowest, highest, before - n, before);
            if (!isnan(o->reseg_sigma))
                note(&r.log, " (with outliers beyond %.10g standard deviations)",
                        o->reseg_sigma);
            note(&r.log, "\n");
        }
        if (!binned && !o->family)
            note(&r.log, "radc: skipped " BINNED ": a bin option is necessary (--bin-number, "
                  "or --bin-size with --bin-min or --bin-min-roi)\n");
        if (want_statistics)
            add_statistics(table, &r.statistics);
        if (r.has_morphology)
            add_morphology(table, &r.morphology);
        if (r.has_local)
            add_local(table, &r.local);
        if (r.has_ivh)
            add_ivh(table, &r.ivh);
        if (want_binned && selected(o, HISTOGRAM))
            add_histogram(table, &r.histogram);
        for (size_t i = 0; i < N_TEXTURES; i++)
            if (r.texture[i].computed)
                add_texture(table, &TEXTURES[i], &r.texture[i], 0);
        *partial = r.skipped;
        status = 0;
    }


    free(values);
    radc_image_free(&kept);
    radc_image_free(&response);
    return status;
}
