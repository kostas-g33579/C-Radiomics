#include "radc/image.h"
#include "radc/intensity.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define INTENSITY "intensity_statistics"

static void print_intensity(const radc_intensity *f)
{
#define ROW(name, code) \
    printf(INTENSITY "," #name "," code ",%.10g\n", f->name)
    ROW(mean, "Q4LE");
    ROW(variance, "ECT3");
    ROW(skewness, "KE2A");
    ROW(excess_kurtosis, "IPH6");
    ROW(median, "Y12H");
    ROW(minimum, "1GSF");
    ROW(p10, "QG58");
    ROW(p90, "8DWT");
    ROW(maximum, "84IY");
    ROW(interquartile_range, "SALO");
    ROW(range, "2OJQ");
    ROW(mean_absolute_deviation, "4FUA");
    ROW(robust_mean_absolute_deviation, "1128");
    ROW(median_absolute_deviation, "N72L");
    ROW(coefficient_of_variation, "7TET");
    ROW(quartile_coefficient_of_dispersion, "9S40");
    ROW(energy, "N8CA");
    ROW(root_mean_square, "5ZWQ");
#undef ROW
}

static int usage(void)
{
    fputs("usage: radc <image> <mask> [--family " INTENSITY "]\n", stderr);
    return 2;
}

int main(int argc, char **argv)
{
    if (argc != 3 && argc != 5)
        return usage();
    if (argc == 5 && (strcmp(argv[3], "--family") != 0 || strcmp(argv[4], INTENSITY) != 0))
        return usage();

    radc_image img = {0}, mask = {0};
    radc_intensity features;
    double *values = NULL;
    size_t n = 0;
    char err[512] = "";
    int status = 1;

    if (radc_image_read(argv[1], &img, err, sizeof err) == 0 &&
        radc_image_read(argv[2], &mask, err, sizeof err) == 0 &&
        radc_roi_extract(&img, &mask, &values, &n, err, sizeof err) == 0 &&
        radc_intensity_compute(values, n, &features, err, sizeof err) == 0) {
        puts("family,feature,code,value");
        print_intensity(&features);
        status = 0;
    } else {
        fprintf(stderr, "radc: %s\n", err);
    }

    free(values);
    radc_image_free(&img);
    radc_image_free(&mask);
    return status;
}
