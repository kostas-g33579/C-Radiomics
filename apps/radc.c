#include "radc/discretise.h"
#include "radc/glcm.h"
#include "radc/gldzm.h"
#include "radc/glrlm.h"
#include "radc/glszm.h"
#include "radc/histogram.h"
#include "radc/image.h"
#include "radc/intensity.h"
#include "radc/interpolate.h"
#include "radc/morphology.h"
#include "radc/ngldm.h"
#include "radc/ngtdm.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define STATISTICS "intensity_statistics"
#define MORPHOLOGY "morphology"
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

typedef struct {
    const char *image, *mask, *family;
    int bins;                /* fixed bin number, 0 if not given */
    double width, minimum;   /* fixed bin size and its lower bound, NaN if not given */
    int roi_minimum;         /* the lower bound is the ROI minimum */
    int max_levels;          /* grey level limit of the texture matrices */
    size_t max_pair_voxels;  /* voxel limit of Moran's I and Geary's C */
    int round;               /* round intensities to integers first */
    double reseg_min, reseg_max; /* NaN if not given */
    double reseg_sigma;          /* outlier filtering, NaN if not given */
    double spacing;              /* interpolation spacing, NaN if not given */
    int in_plane;                /* interpolate x and y only */
    const char *interpolation;   /* "linear" or "cubic-spline" */
} options;

#define ROW(family, name, code) printf("%s," #name "," code ",%.10g\n", family, f->name)

static void print_statistics(const radc_intensity *f)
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

static void print_morphology(const radc_morphology *f)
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

static void print_histogram(const radc_histogram *f)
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

static void print_glcm(const char *family, const radc_glcm *f)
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

static void print_glrlm(const char *family, const radc_glrlm *f)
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

static void print_glszm(const radc_glszm *f)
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

static void print_gldzm(const radc_gldzm *f)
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

static void print_ngtdm(const radc_ngtdm *f)
{
    ROW(NGTDM, coarseness, "QCDE");
    ROW(NGTDM, contrast, "65HE");
    ROW(NGTDM, busyness, "NQ30");
    ROW(NGTDM, complexity, "HDEZ");
    ROW(NGTDM, strength, "1X9X");
}

static void print_ngldm(const radc_ngldm *f)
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

static int is_family(const char *name)
{
    return strcmp(name, STATISTICS) == 0 || strcmp(name, MORPHOLOGY) == 0 ||
           strcmp(name, HISTOGRAM) == 0 ||
           strcmp(name, GLCM_AVERAGED) == 0 || strcmp(name, GLCM_MERGED) == 0 ||
           strcmp(name, GLRLM_AVERAGED) == 0 || strcmp(name, GLRLM_MERGED) == 0 ||
           strcmp(name, GLSZM) == 0 || strcmp(name, GLDZM) == 0 ||
           strcmp(name, NGTDM) == 0 || strcmp(name, NGLDM) == 0;
}

static int selected(const options *o, const char *family)
{
    return !o->family || strcmp(o->family, family) == 0;
}

/* Kept in step with docs/cli.md; tests/test_cli.py checks both. */
static const char HELP[] =
"radc: IBSI radiomics features of one region of interest, as CSV on stdout.\n"
"\n"
"usage: radc <image> <mask> [options]\n"
"       radc --help\n"
"\n"
"arguments:\n"
"  <image>   3D NIfTI-1 image, .nii or .nii.gz (single file, magic n+1)\n"
"  <mask>    NIfTI-1 mask of the same size; voxels above 0.5 are the ROI\n"
"\n"
"options:\n"
"  -h, --help            print this help and exit\n"
"  --family NAME         write one family only (default: all that can be computed)\n"
"\n"
"  preparation of the ROI, applied in this order:\n"
"  --round-intensities   round intensities to integers, halves away from zero, on\n"
"                        loading and after interpolation\n"
"  --interpolate-3d S    resample to voxels of S x S x S mm\n"
"  --interpolate-2d S    resample each slice to S x S mm; slices stay as they are\n"
"  --interpolation M     linear or cubic-spline, for the image; required with\n"
"                        --interpolate-2d or -3d (the mask is always linear)\n"
"  --reseg-min A         drop voxels below A from the intensity mask\n"
"  --reseg-max B         drop voxels above B from the intensity mask\n"
"  --reseg-sigma K       drop voxels more than K standard deviations from the mean\n"
"\n"
"  discretisation, needed by the histogram and texture families; no default:\n"
"  --bin-number N        fixed bin number: N bins from ROI minimum to maximum\n"
"  --bin-size W          fixed bin size: bins of width W; needs one of the next two\n"
"  --bin-min M           lower edge of the first bin (no ROI value may be below M)\n"
"  --bin-min-roi         use the ROI minimum as the lower edge\n"
"\n"
"  limits:\n"
"  --max-levels N        most grey levels for a texture family (default 4096)\n"
"  --max-pair-voxels N   most ROI voxels for Moran's I and Geary's C, whose time\n"
"                        grows with the square of the count (default 20000)\n"
"\n"
"families without a bin option:\n"
"  intensity_statistics  morphology\n"
"families that need --bin-number or --bin-size:\n"
"  intensity_histogram   glcm_3d_averaged    glcm_3d_merged\n"
"  glrlm_3d_averaged     glrlm_3d_merged     glszm_3d\n"
"  gldzm_3d              ngtdm_3d            ngldm_3d\n"
"\n"
"output: a CSV with columns family,feature,code,value (code is the IBSI code).\n"
"An undefined value is nan. Settings used and skipped families go to stderr.\n"
"\n"
"exit status: 0 complete, 1 error, 2 wrong usage, 3 partial (a family or\n"
"feature skipped because of a failure or a limit)\n"
"\n"
"examples:\n"
"  radc image.nii.gz mask.nii.gz --family morphology\n"
"  radc ct.nii.gz mask.nii.gz --reseg-min -500 --reseg-max 400 \\\n"
"       --bin-size 25 --bin-min -500 --max-pair-voxels 200000\n"
"  radc mri.nii.gz mask.nii.gz --bin-number 32\n"
"\n"
"Full reference: docs/cli.md\n";

/* A finite number with nothing after it. */
static int parse_number(const char *s, double *out)
{
    char *end;
    *out = strtod(s, &end);
    return end != s && *end == '\0' && isfinite(*out) ? 0 : -1;
}

/* A whole number from 1 to RADC_MAX_LEVELS. */
static int parse_count(double number, int *out)
{
    if (number != floor(number) || number < 1 || number > RADC_MAX_LEVELS)
        return -1;
    *out = (int)number;
    return 0;
}

static int parse_options(int argc, char **argv, options *o, char *err, size_t errlen)
{
    if (argc < 3) {
        snprintf(err, errlen, "an image and a mask are required");
        return -1;
    }
    o->image = argv[1];
    o->mask = argv[2];
    for (int i = 3; i < argc; i++) {
        const char *name = argv[i];
        double number;
        if (strcmp(name, "--bin-min-roi") == 0) {
            o->roi_minimum = 1;
            continue;
        }
        if (strcmp(name, "--round-intensities") == 0) {
            o->round = 1;
            continue;
        }
        if (strcmp(name, "--family") != 0 && strcmp(name, "--bin-number") != 0 &&
            strcmp(name, "--bin-size") != 0 && strcmp(name, "--bin-min") != 0 &&
            strcmp(name, "--reseg-min") != 0 && strcmp(name, "--reseg-max") != 0 &&
            strcmp(name, "--max-levels") != 0 && strcmp(name, "--max-pair-voxels") != 0 &&
            strcmp(name, "--reseg-sigma") != 0 && strcmp(name, "--interpolate-3d") != 0 &&
            strcmp(name, "--interpolate-2d") != 0 && strcmp(name, "--interpolation") != 0) {
            snprintf(err, errlen, "unknown option %s", name);
            return -1;
        }
        if (i + 1 >= argc) {
            snprintf(err, errlen, "%s needs a value", name);
            return -1;
        }
        const char *value = argv[++i];
        if (strcmp(name, "--family") == 0) {
            if (!is_family(value)) {
                snprintf(err, errlen, "unknown family %s", value);
                return -1;
            }
            o->family = value;
            continue;
        }
        if (strcmp(name, "--interpolation") == 0) {
            if (strcmp(value, "linear") != 0 && strcmp(value, "cubic-spline") != 0) {
                snprintf(err, errlen, "%s: '%s' is not a valid value", name, value);
                return -1;
            }
            o->interpolation = value;
            continue;
        }
        int valid = parse_number(value, &number) == 0;
        if (valid && (strcmp(name, "--interpolate-3d") == 0 ||
                      strcmp(name, "--interpolate-2d") == 0)) {
            int in_plane = name[strlen(name) - 2] == '2';
            if (!isnan(o->spacing) && in_plane != o->in_plane) {
                snprintf(err, errlen, "--interpolate-2d and --interpolate-3d exclude each other");
                return -1;
            }
            o->in_plane = in_plane;
            valid = (o->spacing = number) > 0;
        } else if (valid && strcmp(name, "--reseg-sigma") == 0) {
            valid = (o->reseg_sigma = number) > 0;
        } else        if (valid && strcmp(name, "--bin-number") == 0)
            valid = parse_count(number, &o->bins) == 0;
        else if (valid && strcmp(name, "--max-levels") == 0)
            valid = parse_count(number, &o->max_levels) == 0;
        else if (valid && strcmp(name, "--max-pair-voxels") == 0) {
            valid = number == floor(number) && number >= 0 && number <= 1e12;
            if (valid)
                o->max_pair_voxels = number < (double)SIZE_MAX ? (size_t)number : SIZE_MAX;
        }
        else if (valid && strcmp(name, "--bin-size") == 0)
            valid = (o->width = number) > 0;
        else if (valid && strcmp(name, "--bin-min") == 0)
            o->minimum = number;
        else if (valid && strcmp(name, "--reseg-min") == 0)
            o->reseg_min = number;
        else if (valid)
            o->reseg_max = number;
        if (!valid) {
            snprintf(err, errlen, "%s: '%s' is not a valid value", name, value);
            return -1;
        }
    }

    int fbs = !isnan(o->width);
    int set_minimum = !isnan(o->minimum);
    const char *problem = NULL;
    if (!isnan(o->spacing) != (o->interpolation != NULL))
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
             strcmp(o->family, MORPHOLOGY) != 0 && !o->bins && !fbs)
        problem = "this family needs --bin-number or --bin-size";
    if (problem) {
        snprintf(err, errlen, "%s", problem);
        return -1;
    }
    return 0;
}

/* The settings are reported so that they can be stated with the results. */
static void report_discretisation(const options *o, const double *values, size_t n)
{
    double min = values[0], max = values[0];
    for (size_t i = 1; i < n; i++) {
        min = fmin(min, values[i]);
        max = fmax(max, values[i]);
    }
    if (o->bins)
        fprintf(stderr, "radc: discretisation: fixed bin number %d, "
                        "ROI range %.10g to %.10g\n", o->bins, min, max);
    else {
        double lowest = o->roi_minimum ? min : o->minimum;
        fprintf(stderr, "radc: discretisation: fixed bin size %.10g, minimum %.10g (%s)",
                o->width, lowest, o->roi_minimum ? "ROI minimum" : "user-set");
        /* With an upper re-segmentation bound, also show where it would fall. */
        if (!isnan(o->reseg_max))
            fprintf(stderr, ", ROI maximum in bin %.0f, upper bound %.10g in bin %.0f",
                    floor((max - lowest) / o->width) + 1, o->reseg_max,
                    floor((o->reseg_max - lowest) / o->width) + 1);
        fputc('\n', stderr);
    }
}

typedef struct {
    radc_intensity statistics;
    radc_morphology morphology;
    int has_morphology;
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
static void glcm(const options *o, const char *family, radc_glcm_method method,
                 const int *volume, const radc_image *mask, int ng,
                 radc_glcm *out, int *has, results *r)
{
    char reason[256] = "";
    if (!selected(o, family))
        return;
    if (radc_glcm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                          method, out, reason, sizeof reason) != 0) {
        fprintf(stderr, "radc: skipped %s: %s\n", family, reason);
        r->skipped = 1;
        return;
    }
    *has = 1;
    if (isnan(out->joint_maximum))
        fprintf(stderr, "radc: %s is nan: the ROI has no neighbouring voxels\n", family);
}

static void glrlm(const options *o, const char *family, radc_glrlm_method method,
                  const int *volume, const radc_image *mask, int ng,
                  radc_glrlm *out, int *has, results *r)
{
    char reason[256] = "";
    if (!selected(o, family))
        return;
    if (radc_glrlm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                           method, out, reason, sizeof reason) != 0) {
        fprintf(stderr, "radc: skipped %s: %s\n", family, reason);
        r->skipped = 1;
        return;
    }
    *has = 1;
}

static void glszm(const options *o, const int *volume, const radc_image *mask, int ng,
                  results *r)
{
    char reason[256] = "";
    if (!selected(o, GLSZM))
        return;
    if (radc_glszm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                           &r->zones, reason, sizeof reason) != 0) {
        fprintf(stderr, "radc: skipped " GLSZM ": %s\n", reason);
        r->skipped = 1;
        return;
    }
    r->has_zones = 1;
}

static void gldzm(const options *o, const int *volume, const int *morph,
                  const radc_image *mask, int ng, results *r)
{
    char reason[256] = "";
    if (!selected(o, GLDZM))
        return;
    if (radc_gldzm_compute(volume, morph, mask->nx, mask->ny, mask->nz, ng,
                           o->max_levels, &r->distances, reason, sizeof reason) != 0) {
        fprintf(stderr, "radc: skipped " GLDZM ": %s\n", reason);
        r->skipped = 1;
        return;
    }
    r->has_distances = 1;
}

static void ngtdm(const options *o, const int *volume, const radc_image *mask, int ng,
                  results *r)
{
    char reason[256] = "";
    if (!selected(o, NGTDM))
        return;
    if (radc_ngtdm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                           &r->tones, reason, sizeof reason) != 0) {
        fprintf(stderr, "radc: skipped " NGTDM ": %s\n", reason);
        r->skipped = 1;
        return;
    }
    r->has_tones = 1;
    if (isnan(r->tones.coarseness))
        fputs("radc: " NGTDM " is nan: the ROI has no neighbouring voxels\n", stderr);
}

static void ngldm(const options *o, const int *volume, const radc_image *mask, int ng,
                  results *r)
{
    char reason[256] = "";
    if (!selected(o, NGLDM))
        return;
    if (radc_ngldm_compute(volume, mask->nx, mask->ny, mask->nz, ng, o->max_levels,
                           &r->dependences, reason, sizeof reason) != 0) {
        fprintf(stderr, "radc: skipped " NGLDM ": %s\n", reason);
        r->skipped = 1;
        return;
    }
    r->has_dependences = 1;
}

/* Resamples image and mask (IBSI VTM2) and reports the new grid. */
static int interpolate(const options *o, radc_image *img, radc_image *mask,
                       char *err, size_t errlen)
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
    fprintf(stderr, "radc: interpolation: %s to %.10g mm, %s, grid %zu x %zu x %zu\n",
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
static int binned_features(const options *o, const radc_image *mask,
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
        report_discretisation(o, values, n);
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
            fputs("radc: the ROI spans one slice: 3D texture features dominated by "
                  "through-plane directions\n", stderr);
    }

    free(levels);
    free(volume);
    free(morph);
    return status;
}

int main(int argc, char **argv)
{
    options o = {.width = NAN, .minimum = NAN, .max_levels = RADC_GLCM_MAX_LEVELS,
                 .max_pair_voxels = RADC_MAX_PAIR_VOXELS,
                 .reseg_min = NAN, .reseg_max = NAN,
                 .reseg_sigma = NAN, .spacing = NAN};
    for (int i = 1; i < argc; i++)
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            fputs(HELP, stdout);
            return 0;
        }
    char problem[256] = "";
    if (parse_options(argc, argv, &o, problem, sizeof problem) != 0) {
        fprintf(stderr, "radc: %s\nTry 'radc --help'.\n", problem);
        return 2;
    }

    /* Without a bin option only the intensity statistics can be computed. */
    int binned = o.bins || !isnan(o.width);
    int want_statistics = selected(&o, STATISTICS);
    int want_morphology = selected(&o, MORPHOLOGY);
    int want_binned = binned && !(o.family && (strcmp(o.family, STATISTICS) == 0 ||
                                               strcmp(o.family, MORPHOLOGY) == 0));

    int resegment = !isnan(o.reseg_min) || !isnan(o.reseg_max) || !isnan(o.reseg_sigma);
    double lowest = -INFINITY, highest = INFINITY; /* re-segmentation range used */
    radc_image img = {0}, mask = {0}, kept = {0};
    const radc_image *roi = &mask; /* the intensity mask */
    results r = {0};
    double *values = NULL;
    size_t n = 0;
    char err[512] = "";
    int status = 1;

    int loaded = radc_image_read(o.image, &img, err, sizeof err) == 0 &&
                 radc_image_read(o.mask, &mask, err, sizeof err) == 0;
    /* IBSI order: round after loading, then re-segment the intensity mask. */
    if (loaded && o.round)
        radc_image_round(&img);
    if (loaded && !isnan(o.spacing))
        loaded = interpolate(&o, &img, &mask, err, sizeof err) == 0;
    /* Several re-segmentation methods combine as the intersection (IBSI IF9H). */
    if (loaded && !isnan(o.reseg_sigma))
        loaded = radc_outlier_bounds(&img, &mask, o.reseg_sigma, &lowest, &highest,
                                     err, sizeof err) == 0;
    if (loaded && resegment) {
        lowest = fmax(lowest, o.reseg_min); /* fmax ignores a NaN bound */
        highest = fmin(highest, o.reseg_max);
        loaded = radc_resegment(&img, &mask, lowest, highest, &kept, err, sizeof err) == 0;
        roi = &kept;
    }

    /* Compute everything before printing, so a failure leaves no partial CSV. */
    if (loaded &&
        radc_roi_extract(&img, roi, &values, &n, err, sizeof err) == 0 &&
        (!want_statistics ||
         radc_intensity_compute(values, n, &r.statistics, err, sizeof err) == 0) &&
        (!want_binned ||
         binned_features(&o, roi, &mask, values, n, &r, err, sizeof err) == 0)) {
        /* Like the texture families, a failing morphology is skipped with its reason. */
        if (want_morphology) {
            char reason[256] = "";
            if (radc_morphology_compute(&img, &mask, roi, o.max_pair_voxels,
                                        &r.morphology, reason, sizeof reason) == 0) {
                r.has_morphology = 1;
                if (n > o.max_pair_voxels) {
                    fprintf(stderr, "radc: morans_i and gearys_c are nan: %zu voxels in the "
                                    "ROI, --max-pair-voxels is %zu\n", n, o.max_pair_voxels);
                    r.skipped = 1;
                }
                if (isnan(r.morphology.volume_density_convex_hull))
                    fputs("radc: the mesh vertices do not span a volume: the convex hull "
                          "features and the diameter are nan\n", stderr);
            } else {
                fprintf(stderr, "radc: skipped " MORPHOLOGY ": %s\n", reason);
                r.skipped = 1;
            }
        }
        if (o.round)
            fputs("radc: intensities rounded to integers\n", stderr);
        if (resegment) {
            size_t before = 0;
            for (size_t i = 0; i < mask.nx * mask.ny * mask.nz; i++)
                before += mask.data[i] > 0.5;
            fprintf(stderr, "radc: re-segmentation: range %.10g to %.10g, %zu of %zu "
                            "voxels removed", lowest, highest, before - n, before);
            if (!isnan(o.reseg_sigma))
                fprintf(stderr, " (with outliers beyond %.10g standard deviations)",
                        o.reseg_sigma);
            fputc('\n', stderr);
        }
        if (!binned && !o.family)
            fputs("radc: skipped " BINNED ": a bin option is necessary (--bin-number, "
                  "or --bin-size with --bin-min or --bin-min-roi)\n", stderr);
        puts("family,feature,code,value");
        if (want_statistics)
            print_statistics(&r.statistics);
        if (r.has_morphology)
            print_morphology(&r.morphology);
        if (want_binned && selected(&o, HISTOGRAM))
            print_histogram(&r.histogram);
        if (r.has_averaged)
            print_glcm(GLCM_AVERAGED, &r.averaged);
        if (r.has_merged)
            print_glcm(GLCM_MERGED, &r.merged);
        if (r.has_run_averaged)
            print_glrlm(GLRLM_AVERAGED, &r.run_averaged);
        if (r.has_run_merged)
            print_glrlm(GLRLM_MERGED, &r.run_merged);
        if (r.has_zones)
            print_glszm(&r.zones);
        if (r.has_distances)
            print_gldzm(&r.distances);
        if (r.has_tones)
            print_ngtdm(&r.tones);
        if (r.has_dependences)
            print_ngldm(&r.dependences);
        status = r.skipped ? 3 : 0;
    } else {
        fprintf(stderr, "radc: %s\n", err);
    }

    free(values);
    radc_image_free(&img);
    radc_image_free(&mask);
    radc_image_free(&kept);
    return status;
}
