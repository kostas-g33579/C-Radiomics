#include "radc/discretise.h"
#include "radc/glcm.h"
#include "radc/gldzm.h"
#include "radc/glrlm.h"
#include "radc/glszm.h"
#include "radc/histogram.h"
#include "radc/image.h"
#include "radc/intensity.h"
#include "radc/ngldm.h"
#include "radc/ngtdm.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define STATISTICS "intensity_statistics"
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
    int round;               /* round intensities to integers first */
    double reseg_min, reseg_max; /* NaN if not given */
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
    return strcmp(name, STATISTICS) == 0 || strcmp(name, HISTOGRAM) == 0 ||
           strcmp(name, GLCM_AVERAGED) == 0 || strcmp(name, GLCM_MERGED) == 0 ||
           strcmp(name, GLRLM_AVERAGED) == 0 || strcmp(name, GLRLM_MERGED) == 0 ||
           strcmp(name, GLSZM) == 0 || strcmp(name, GLDZM) == 0 ||
           strcmp(name, NGTDM) == 0 || strcmp(name, NGLDM) == 0;
}

static int selected(const options *o, const char *family)
{
    return !o->family || strcmp(o->family, family) == 0;
}

static int usage(void)
{
    fputs("usage: radc <image> <mask> [--family NAME]\n"
          "            [--bin-number N | --bin-size W (--bin-min M | --bin-min-roi)]\n"
          "            [--max-levels N]   (grey level limit of the texture families)\n"
          "            [--round-intensities] [--reseg-min A] [--reseg-max B]\n"
          "families: " STATISTICS ", and with a bin option " BINNED "\n"
          "exit status: 0 complete, 1 error, 2 usage, 3 partial (a family was skipped)\n",
          stderr);
    return 2;
}

/* A finite number with nothing after it. */
static int parse_number(const char *s, double *out)
{
    char *end;
    *out = strtod(s, &end);
    return end != s && *end == '\0' && isfinite(*out) ? 0 : -1;
}

static int parse_options(int argc, char **argv, options *o)
{
    if (argc < 3)
        return -1;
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
        if (i + 1 >= argc)
            return -1;
        const char *value = argv[++i];
        if (strcmp(name, "--family") == 0) {
            if (!is_family(value))
                return -1;
            o->family = value;
            continue;
        }
        if (parse_number(value, &number) != 0)
            return -1;
        if (strcmp(name, "--bin-number") == 0) {
            if (number != floor(number) || number < 1 || number > RADC_MAX_LEVELS)
                return -1;
            o->bins = (int)number;
        } else if (strcmp(name, "--bin-size") == 0) {
            if (number <= 0)
                return -1;
            o->width = number;
        } else if (strcmp(name, "--max-levels") == 0) {
            if (number != floor(number) || number < 1 || number > RADC_MAX_LEVELS)
                return -1;
            o->max_levels = (int)number;
        } else if (strcmp(name, "--reseg-min") == 0) {
            o->reseg_min = number;
        } else if (strcmp(name, "--reseg-max") == 0) {
            o->reseg_max = number;
        } else if (strcmp(name, "--bin-min") == 0) {
            o->minimum = number;
        } else {
            return -1;
        }
    }
    int fbs = !isnan(o->width);
    if (o->reseg_min > o->reseg_max) /* false if either is NaN */
        return -1;
    int set_minimum = !isnan(o->minimum);
    if ((o->bins && fbs) || (set_minimum && o->roi_minimum) ||
        (!fbs && (set_minimum || o->roi_minimum)))
        return -1;
    /* IBSI Q3RU: the lower bound is user-set or data-driven, never implied. */
    if (fbs && !set_minimum && !o->roi_minimum) {
        fputs("radc: --bin-size needs --bin-min M or --bin-min-roi\n", stderr);
        return -1;
    }
    if (o->family && strcmp(o->family, STATISTICS) != 0 && !o->bins && !fbs)
        return -1;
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
                 .reseg_min = NAN, .reseg_max = NAN};
    if (parse_options(argc, argv, &o) != 0)
        return usage();

    /* Without a bin option only the intensity statistics can be computed. */
    int binned = o.bins || !isnan(o.width);
    int want_statistics = selected(&o, STATISTICS);
    int want_binned = binned && !(o.family && strcmp(o.family, STATISTICS) == 0);

    int resegment = !isnan(o.reseg_min) || !isnan(o.reseg_max);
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
    if (loaded && resegment) {
        loaded = radc_resegment(&img, &mask,
                                isnan(o.reseg_min) ? -INFINITY : o.reseg_min,
                                isnan(o.reseg_max) ? INFINITY : o.reseg_max,
                                &kept, err, sizeof err) == 0;
        roi = &kept;
    }

    /* Compute everything before printing, so a failure leaves no partial CSV. */
    if (loaded &&
        radc_roi_extract(&img, roi, &values, &n, err, sizeof err) == 0 &&
        (!want_statistics ||
         radc_intensity_compute(values, n, &r.statistics, err, sizeof err) == 0) &&
        (!want_binned ||
         binned_features(&o, roi, &mask, values, n, &r, err, sizeof err) == 0)) {
        if (o.round)
            fputs("radc: intensities rounded to integers\n", stderr);
        if (resegment) {
            size_t before = 0;
            for (size_t i = 0; i < mask.nx * mask.ny * mask.nz; i++)
                before += mask.data[i] > 0.5;
            fprintf(stderr, "radc: re-segmentation: range %.10g to %.10g, %zu of %zu "
                            "voxels removed\n",
                    isnan(o.reseg_min) ? -INFINITY : o.reseg_min,
                    isnan(o.reseg_max) ? INFINITY : o.reseg_max, before - n, before);
        }
        if (!binned && !o.family)
            fputs("radc: skipped " BINNED ": a bin option is necessary (--bin-number, "
                  "or --bin-size with --bin-min or --bin-min-roi)\n", stderr);
        puts("family,feature,code,value");
        if (want_statistics)
            print_statistics(&r.statistics);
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
