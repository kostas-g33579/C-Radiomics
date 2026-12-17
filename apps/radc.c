#include "radc/discretise.h"
#include "radc/histogram.h"
#include "radc/image.h"
#include "radc/intensity.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define STATISTICS "intensity_statistics"
#define HISTOGRAM "intensity_histogram"

typedef struct {
    const char *image, *mask, *family;
    int bins;                /* fixed bin number, 0 if not given */
    double width, minimum;   /* fixed bin size and its lower bound, NaN if not given */
    int roi_minimum;         /* the lower bound is the ROI minimum */
} options;

#define ROW(family, name, code) printf(family "," #name "," code ",%.10g\n", f->name)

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

static int usage(void)
{
    fputs("usage: radc <image> <mask> [--family NAME]\n"
          "            [--bin-number N | --bin-size W (--bin-min M | --bin-min-roi)]\n"
          "families: " STATISTICS ", " HISTOGRAM " (needs a bin option)\n", stderr);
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
        if (i + 1 >= argc)
            return -1;
        const char *value = argv[++i];
        if (strcmp(name, "--family") == 0) {
            if (strcmp(value, STATISTICS) != 0 && strcmp(value, HISTOGRAM) != 0)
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
        } else if (strcmp(name, "--bin-min") == 0) {
            o->minimum = number;
        } else {
            return -1;
        }
    }
    int fbs = !isnan(o->width);
    int set_minimum = !isnan(o->minimum);
    if ((o->bins && fbs) || (set_minimum && o->roi_minimum) ||
        (!fbs && (set_minimum || o->roi_minimum)))
        return -1;
    /* IBSI Q3RU: the lower bound is user-set or data-driven, never implied. */
    if (fbs && !set_minimum && !o->roi_minimum) {
        fputs("radc: --bin-size needs --bin-min M or --bin-min-roi\n", stderr);
        return -1;
    }
    if (o->family && strcmp(o->family, HISTOGRAM) == 0 && !o->bins && !fbs)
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
    else
        fprintf(stderr, "radc: discretisation: fixed bin size %.10g, minimum %.10g (%s)\n",
                o->width, o->roi_minimum ? min : o->minimum,
                o->roi_minimum ? "ROI minimum" : "user-set");
}

static int histogram(const options *o, const double *values, size_t n,
                     radc_histogram *out, char *err, size_t errlen)
{
    int ng = 0;
    int *levels = n <= SIZE_MAX / sizeof *levels ? malloc(n * sizeof *levels) : NULL;
    if (!levels) {
        snprintf(err, errlen, "out of memory");
        return -1;
    }
    int status = o->bins
        ? radc_discretise_fbn(values, n, o->bins, levels, &ng, err, errlen)
        : radc_discretise_fbs(values, n, o->width, o->minimum, levels, &ng, err, errlen);
    if (status == 0)
        status = radc_histogram_compute(levels, n, ng, out, err, errlen);
    free(levels);
    return status;
}

int main(int argc, char **argv)
{
    options o = {.width = NAN, .minimum = NAN};
    if (parse_options(argc, argv, &o) != 0)
        return usage();

    /* Without a bin option only the intensity statistics can be computed. */
    int binned = o.bins || !isnan(o.width);
    int want_statistics = !o.family || strcmp(o.family, STATISTICS) == 0;
    int want_histogram = binned && (!o.family || strcmp(o.family, HISTOGRAM) == 0);

    radc_image img = {0}, mask = {0};
    radc_intensity statistics;
    radc_histogram hist;
    double *values = NULL;
    size_t n = 0;
    char err[512] = "";
    int status = 1;

    /* Compute everything before printing, so a failure leaves no partial CSV. */
    if (radc_image_read(o.image, &img, err, sizeof err) == 0 &&
        radc_image_read(o.mask, &mask, err, sizeof err) == 0 &&
        radc_roi_extract(&img, &mask, &values, &n, err, sizeof err) == 0 &&
        (!want_statistics ||
         radc_intensity_compute(values, n, &statistics, err, sizeof err) == 0) &&
        (!want_histogram ||
         histogram(&o, values, n, &hist, err, sizeof err) == 0)) {
        if (!binned && !o.family)
            fputs("radc: skipped " HISTOGRAM ": a bin option is necessary (--bin-number, "
                  "or --bin-size with --bin-min or --bin-min-roi)\n", stderr);
        if (want_histogram)
            report_discretisation(&o, values, n);
        puts("family,feature,code,value");
        if (want_statistics)
            print_statistics(&statistics);
        if (want_histogram)
            print_histogram(&hist);
        status = 0;
    } else {
        fprintf(stderr, "radc: %s\n", err);
    }

    free(values);
    radc_image_free(&img);
    radc_image_free(&mask);
    return status;
}
