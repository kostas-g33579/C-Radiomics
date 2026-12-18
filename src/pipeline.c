/*
 * The processing from a loaded image and mask to the feature table, shared by the
 * command line program and the bindings. Notes are collected, not printed.
 */
#include "radc/pipeline.h"
#include "radc/discretise.h"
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

/*
 * Family strings of the output rows. A texture family also carries the IBSI code of
 * its aggregation method: ITBB (3D, averaged), IAZD (3D, merged), KOBO (one 3D
 * matrix). Settings and notes use the name without the code.
 */
static const char *const LABELS[][2] = {
    {GLCM_AVERAGED, GLCM_AVERAGED "/ITBB"},   {GLCM_MERGED, GLCM_MERGED "/IAZD"},
    {GLRLM_AVERAGED, GLRLM_AVERAGED "/ITBB"}, {GLRLM_MERGED, GLRLM_MERGED "/IAZD"},
    {GLSZM, GLSZM "/KOBO"},                   {GLDZM, GLDZM "/KOBO"},
    {NGTDM, NGTDM "/KOBO"},                   {NGLDM, NGLDM "/KOBO"}
};

/* The output string of a family; a family without aggregation method is unchanged. */
static const char *label_of(const char *family)
{
    for (size_t i = 0; i < sizeof LABELS / sizeof LABELS[0]; i++)
        if (strcmp(LABELS[i][0], family) == 0)
            return LABELS[i][1];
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

static void add_glszm(radc_table *t, const radc_glszm *f)
{
    ROW(GLSZM, small_zone_emphasis, "5QRC");
    ROW(GLSZM, large_zone_emphasis, "48P8");
    ROW(GLSZM, low_grey_level_zone_emphasis, "XMSY");
    ROW(GLSZM, high_grey_level_zone_emphasis, "5GN9");
    ROW(GLSZM, small_zone_low_grey_level_emphasis, "5RAI");
    ROW(GLSZM, small_zone_high_grey_level_emphasis, "HW1V");
    ROW(GLSZM, large_zone_low_grey_level_emphasis, "YH51");
    ROW(GLSZM, large_zone_high_grey_level_emphasis, "J17V");
    ROW(GLSZM, grey_level_non_uniformity, "JNSA");
    ROW(GLSZM, normalised_grey_level_non_uniformity, "Y1RO");
    ROW(GLSZM, zone_size_non_uniformity, "4JP3");
    ROW(GLSZM, normalised_zone_size_non_uniformity, "VB3A");
    ROW(GLSZM, zone_percentage, "P30P");
    ROW(GLSZM, grey_level_variance, "BYLV");
    ROW(GLSZM, zone_size_variance, "3NSA");
    ROW(GLSZM, zone_size_entropy, "GU8N");
}

static void add_gldzm(radc_table *t, const radc_gldzm *f)
{
    ROW(GLDZM, small_distance_emphasis, "0GBI");
    ROW(GLDZM, large_distance_emphasis, "MB4I");
    ROW(GLDZM, low_grey_level_zone_emphasis, "S1RA");
    ROW(GLDZM, high_grey_level_zone_emphasis, "K26C");
    ROW(GLDZM, small_distance_low_grey_level_emphasis, "RUVG");
    ROW(GLDZM, small_distance_high_grey_level_emphasis, "DKNJ");
    ROW(GLDZM, large_distance_low_grey_level_emphasis, "A7WM");
    ROW(GLDZM, large_distance_high_grey_level_emphasis, "KLTH");
    ROW(GLDZM, grey_level_non_uniformity, "VFT7");
    ROW(GLDZM, normalised_grey_level_non_uniformity, "7HP3");
    ROW(GLDZM, zone_distance_non_uniformity, "V294");
    ROW(GLDZM, normalised_zone_distance_non_uniformity, "IATH");
    ROW(GLDZM, zone_percentage, "VIWW");
    ROW(GLDZM, grey_level_variance, "QK93");
    ROW(GLDZM, zone_distance_variance, "7WT1");
    ROW(GLDZM, zone_distance_entropy, "GBDU");
}

static void add_ngtdm(radc_table *t, const radc_ngtdm *f)
{
    ROW(NGTDM, coarseness, "QCDE");
    ROW(NGTDM, contrast, "65HE");
    ROW(NGTDM, busyness, "NQ30");
    ROW(NGTDM, complexity, "HDEZ");
    ROW(NGTDM, strength, "1X9X");
}

static void add_ngldm(radc_table *t, const radc_ngldm *f)
{
    ROW(NGLDM, low_dependence_emphasis, "SODN");
    ROW(NGLDM, high_dependence_emphasis, "IMOQ");
    ROW(NGLDM, low_grey_level_count_emphasis, "TL9H");
    ROW(NGLDM, high_grey_level_count_emphasis, "OAE7");
    ROW(NGLDM, low_dependence_low_grey_level_emphasis, "EQ3F");
    ROW(NGLDM, low_dependence_high_grey_level_emphasis, "JA6D");
    ROW(NGLDM, high_dependence_low_grey_level_emphasis, "NBZI");
    ROW(NGLDM, high_dependence_high_grey_level_emphasis, "9QMG");
    ROW(NGLDM, grey_level_non_uniformity, "FP8K");
    ROW(NGLDM, normalised_grey_level_non_uniformity, "5SPA");
    ROW(NGLDM, dependence_count_non_uniformity, "Z87G");
    ROW(NGLDM, normalised_dependence_count_non_uniformity, "OKJI");
    ROW(NGLDM, dependence_count_percentage, "6XV8");
    ROW(NGLDM, grey_level_variance, "1PFV");
    ROW(NGLDM, dependence_count_variance, "DNX2");
    ROW(NGLDM, dependence_count_entropy, "FCBV");
    ROW(NGLDM, dependence_count_energy, "CAS9");
}

/* True if 'name' is the family, with or without its aggregation code. */
static int names_family(const char *name, const char *family)
{
    return strcmp(name, family) == 0 || strcmp(name, label_of(family)) == 0;
}

int radc_is_family(const char *name)
{
    static const char *const families[] = {
        STATISTICS, MORPHOLOGY, LOCAL, IVH, HISTOGRAM, GLCM_AVERAGED, GLCM_MERGED, GLRLM_AVERAGED,
        GLRLM_MERGED, GLSZM, GLDZM, NGTDM, NGLDM
    };
    for (size_t k = 0; k < sizeof families / sizeof families[0]; k++)
        if (names_family(name, families[k]))
            return 1;
    return 0;
}

static int selected(const radc_settings *o, const char *family)
{
    return !o->family || names_family(o->family, family);
}

void radc_settings_default(radc_settings *o)
{
    *o = (radc_settings){.width = NAN, .minimum = NAN, .ivh_width = NAN, .max_levels = RADC_GLCM_MAX_LEVELS,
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
        if (!isnan(o->reseg_max))
            note(log, ", ROI maximum in bin %.0f, upper bound %.10g in bin %.0f",
                    floor((max - lowest) / o->width) + 1, o->reseg_max,
                    floor((o->reseg_max - lowest) / o->width) + 1);
        note(log, "\n");
    }
}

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
    radc_glcm averaged, merged;
    radc_glrlm run_averaged, run_merged;
    int has_averaged, has_merged; /* computed, so to be printed */
    int has_run_averaged, has_run_merged;
    radc_glszm zones;
    int has_zones;
    radc_gldzm distances;
    int has_distances;
    radc_ngtdm tones;
    int has_tones;
    radc_ngldm dependences;
    int has_dependences;
    int skipped;                  /* a selected family failed */
} results;

/* A GLCM that fails is skipped with its reason; the other families go on. */
static void glcm(const radc_settings *o, const char *family, radc_glcm_method method,
                 const int *volume, const radc_image *mask, int ng,
                 radc_glcm *out, int *has, results *r)
{
    char reason[256] = "";
    if (!selected(o, family))
        return;
    if (radc_glcm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                          method, out, reason, sizeof reason) != 0) {
        note(&r->log, "radc: skipped %s: %s\n", family, reason);
        r->skipped = 1;
        return;
    }
    *has = 1;
    if (isnan(out->joint_maximum))
        note(&r->log, "radc: %s is nan: the ROI has no neighbouring voxels\n", family);
}

static void glrlm(const radc_settings *o, const char *family, radc_glrlm_method method,
                  const int *volume, const radc_image *mask, int ng,
                  radc_glrlm *out, int *has, results *r)
{
    char reason[256] = "";
    if (!selected(o, family))
        return;
    if (radc_glrlm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                           method, out, reason, sizeof reason) != 0) {
        note(&r->log, "radc: skipped %s: %s\n", family, reason);
        r->skipped = 1;
        return;
    }
    *has = 1;
}

static void glszm(const radc_settings *o, const int *volume, const radc_image *mask, int ng,
                  results *r)
{
    char reason[256] = "";
    if (!selected(o, GLSZM))
        return;
    if (radc_glszm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                           &r->zones, reason, sizeof reason) != 0) {
        note(&r->log, "radc: skipped " GLSZM ": %s\n", reason);
        r->skipped = 1;
        return;
    }
    r->has_zones = 1;
}

static void gldzm(const radc_settings *o, const int *volume, const int *morph,
                  const radc_image *mask, int ng, results *r)
{
    char reason[256] = "";
    if (!selected(o, GLDZM))
        return;
    if (radc_gldzm_compute(volume, morph, mask->nx, mask->ny, mask->nz, ng,
                           o->max_levels, &r->distances, reason, sizeof reason) != 0) {
        note(&r->log, "radc: skipped " GLDZM ": %s\n", reason);
        r->skipped = 1;
        return;
    }
    r->has_distances = 1;
}

static void ngtdm(const radc_settings *o, const int *volume, const radc_image *mask, int ng,
                  results *r)
{
    char reason[256] = "";
    if (!selected(o, NGTDM))
        return;
    if (radc_ngtdm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                           &r->tones, reason, sizeof reason) != 0) {
        note(&r->log, "radc: skipped " NGTDM ": %s\n", reason);
        r->skipped = 1;
        return;
    }
    r->has_tones = 1;
    if (isnan(r->tones.coarseness))
        note(&r->log, "radc: " NGTDM " is nan: the ROI has no neighbouring voxels\n");
}

static void ngldm(const radc_settings *o, const int *volume, const radc_image *mask, int ng,
                  results *r)
{
    char reason[256] = "";
    if (!selected(o, NGLDM))
        return;
    if (radc_ngldm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                           &r->dependences, reason, sizeof reason) != 0) {
        note(&r->log, "radc: skipped " NGLDM ": %s\n", reason);
        r->skipped = 1;
        return;
    }
    r->has_dependences = 1;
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
        status = radc_ivh_fbs(values, n, o->ivh_width, o->reseg_min, o->reseg_max, &r->ivh,
                              &g, reason, sizeof reason);
    else
        status = radc_ivh_discrete(values, n, o->reseg_min, o->reseg_max, &r->ivh, &g,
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
    else
        note(&r->log, "radc: intensity-volume histogram: %s %.10g, range %.10g to %.10g\n",
             isnan(o->ivh_width) ? "discrete intensities, step" : "fixed bin size",
             g.step, g.low, g.high);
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
        glcm(o, GLCM_AVERAGED, RADC_GLCM_3D_AVERAGED, volume, mask, ng,
             &out->averaged, &out->has_averaged, out);
        glcm(o, GLCM_MERGED, RADC_GLCM_3D_MERGED, volume, mask, ng,
             &out->merged, &out->has_merged, out);
        glrlm(o, GLRLM_AVERAGED, RADC_GLRLM_3D_AVERAGED, volume, mask, ng,
              &out->run_averaged, &out->has_run_averaged, out);
        glrlm(o, GLRLM_MERGED, RADC_GLRLM_3D_MERGED, volume, mask, ng,
              &out->run_merged, &out->has_run_merged, out);
        glszm(o, volume, mask, ng, out);
        gldzm(o, volume, morph, mask, ng, out);
        ngtdm(o, volume, mask, ng, out);
        ngldm(o, volume, mask, ng, out);
        /* Only for the direction-based families, GLCM and GLRLM. */
        if ((out->has_averaged || out->has_merged ||
             out->has_run_averaged || out->has_run_merged) && one_slice(mask))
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
    radc_image kept = {0};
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
    /* After interpolation, whose grid depends on the size of the whole image. */
    if (loaded) {
        size_t margin[3];
        radc_local_reach(img->spacing, margin);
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
        if (r.has_averaged)
            add_glcm(table, GLCM_AVERAGED, &r.averaged);
        if (r.has_merged)
            add_glcm(table, GLCM_MERGED, &r.merged);
        if (r.has_run_averaged)
            add_glrlm(table, GLRLM_AVERAGED, &r.run_averaged);
        if (r.has_run_merged)
            add_glrlm(table, GLRLM_MERGED, &r.run_merged);
        if (r.has_zones)
            add_glszm(table, &r.zones);
        if (r.has_distances)
            add_gldzm(table, &r.distances);
        if (r.has_tones)
            add_ngtdm(table, &r.tones);
        if (r.has_dependences)
            add_ngldm(table, &r.dependences);
        *partial = r.skipped;
        status = 0;
    }


    free(values);
    radc_image_free(&kept);
    return status;
}
