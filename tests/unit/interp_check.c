/*
 * Test program for tests/compare_interpolation.py.
 *   interp_check linear|cubic-spline nx ny nz sx sy sz
 * reads nx * ny * nz values (x fastest) with spacing 1 from stdin, resamples them to
 * spacing (sx, sy, sz) and prints the new size followed by the values.
 */
#include "radc/interpolate.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv)
{
    if (argc != 8) {
        fputs("usage: interp_check linear|cubic-spline nx ny nz sx sy sz\n", stderr);
        return 2;
    }
    radc_image in = {0, 0, 0, {1, 1, 1}, NULL, {0}}, out;
    in.nx = (size_t)atol(argv[2]);
    in.ny = (size_t)atol(argv[3]);
    in.nz = (size_t)atol(argv[4]);
    const double spacing[3] = {atof(argv[5]), atof(argv[6]), atof(argv[7])};
    size_t n = in.nx * in.ny * in.nz;
    in.data = malloc((n + 1) * sizeof *in.data);
    for (size_t i = 0; in.data && i < n; i++)
        if (scanf("%lf", &in.data[i]) != 1)
            return 1;
    char err[256] = "";
    radc_interpolation method =
        strcmp(argv[1], "linear") == 0 ? RADC_LINEAR : RADC_CUBIC_SPLINE;
    if (!in.data || radc_interpolate(&in, spacing, method, &out, err, sizeof err) != 0) {
        fprintf(stderr, "interp_check: %s\n", err);
        return 1;
    }
    printf("%zu %zu %zu\n", out.nx, out.ny, out.nz);
    for (size_t i = 0; i < out.nx * out.ny * out.nz; i++)
        printf("%.17g\n", out.data[i]);
    radc_image_free(&in);
    radc_image_free(&out);
    return 0;
}
