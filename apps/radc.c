/* Command line program: arguments, files, CSV. The processing is in src/pipeline.c. */
#include "radc/discretise.h"
#include "radc/pipeline.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    const char *image, *mask;
    radc_settings settings;
} options;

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
"  --texture T           texture aggregation: 3d (default), 2d (slice by slice),\n"
"                        2.5d (slices merged) or all\n"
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
"\n";

/* The rest of the help: one literal may hold 4095 characters only. */
static const char HELP_FILTERS[] =
"  image filter, at most one; the features are then those of the filtered image:\n"
"  --filter NAME         mean, log, laws, gabor, wavelet or simoncelli; needs --filter-dims,\n"
"                        --boundary and the options that start with its name\n"
"  --mean-support M      mean filter: voxels per axis, an odd number\n"
"  --log-sigma S         LoG: scale in mm\n"
"  --log-cutoff D        LoG: kernel truncation in multiples of sigma\n"
"  --wavelet-family W    haar, db2, db3, coif1 or coif3\n"
"  --wavelet-subband S   L or H per filtered axis (x, y, z), such as LHL\n"
"  --wavelet-level J     decomposition level, from 1\n"
"  --laws-kernels K      one of L3 L5 E3 E5 S3 S5 W5 R5 per axis, such as E5L5S5\n"
"  --laws-energy D       Laws: texture energy image, distance D in voxels\n"
"  --gabor-sigma S       Gabor: scale in mm\n"
"  --gabor-lambda L      Gabor: wavelength in mm\n"
"  --gabor-gamma G       Gabor: spatial aspect ratio\n"
"  --gabor-theta A       Gabor: orientation in radians, such as 0.5 or 5pi/4\n"
"  --gabor-theta-step A  Gabor, pooled: step between orientations, such as pi/8\n"
"  --rotation-invariant  gabor, laws, wavelet: pool all rotations; needs --pooling\n"
"  --pooling P           average, max or min\n"
"  --simoncelli-level J  Simoncelli: decomposition level, from 1\n"
"  --riesz-order L       Riesz transform of log or simoncelli, such as 1,0,0\n"
"  --filter-dims D       2d (within slices) or 3d\n"
"  --boundary B          padding: zero, nearest, periodic or mirror\n"
"  --write-response F    save the filtered image as NIfTI-1 (.nii or .nii.gz)\n"
"  --response-type T     float32 (default) or float64\n"
"\n"
"  discretisation, needed by the histogram and texture families; no default:\n"
"  --bin-number N        fixed bin number: N bins from ROI minimum to maximum\n"
"  --bin-size W          fixed bin size: bins of width W; needs one of the next two\n"
"  --bin-min M           lower edge of the first bin (no ROI value may be below M)\n"
"  --bin-min-roi         use the ROI minimum as the lower edge\n"
"\n"
"  intensity-volume histogram; without these two, intensities must be integers:\n"
"  --ivh-bin-size W      continuous values: bins of width W (needs no --bin-size)\n"
"  --ivh-bin-number N    arbitrary units: N bins (IBSI suggests 1000)\n"
"\n"
"  limits:\n"
"  --max-levels N        most grey levels for a texture family (default 4096)\n"
"  --max-pair-voxels N   most ROI voxels for Moran's I and Geary's C, whose time\n"
"                        grows with the square of the count (default 20000)\n"
"\n"
"families without a bin option:\n"
"  intensity_statistics  morphology          local_intensity\n"
"  intensity_volume_histogram\n"
"families that need --bin-number or --bin-size:\n"
"  intensity_histogram   glcm_3d_averaged    glcm_3d_merged\n"
"  glrlm_3d_averaged     glrlm_3d_merged     glszm_3d\n"
"  gldzm_3d              ngtdm_3d            ngldm_3d\n"
"  and with --texture 2d, 2.5d or all (or by name):\n"
"  glcm_2d_averaged      glcm_2d_slice_merged\n"
"  glcm_25d_direction_merged                 glcm_25d_merged\n"
"  glrlm_2d_averaged     glrlm_2d_slice_merged\n"
"  glrlm_25d_direction_merged                glrlm_25d_merged\n"
"  glszm_2d  gldzm_2d  ngtdm_2d  ngldm_2d\n"
"  glszm_25d gldzm_25d ngtdm_25d ngldm_25d\n"
"\n"
"output: a CSV with columns family,feature,code,value (code is the IBSI code).\n"
"A texture family ends in its aggregation code (ITBB, IAZD or KOBO), as in\n"
"glcm_3d_merged/IAZD; --family accepts the name with or without it.\n"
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

/* Radians: a number, or a multiple of pi such as "pi/8", "5pi/4" or "-pi/2". */
static int parse_angle(const char *s, double *out)
{
    const char *pi = strstr(s, "pi");
    if (!pi)
        return parse_number(s, out);
    double factor = 1.0, divisor = 1.0;
    char *end;
    if (pi == s + 1 && *s == '-')
        factor = -1.0;
    else if (pi != s) {
        factor = strtod(s, &end);
        if (end != pi)
            return -1;
    }
    if (pi[2] == '/') {
        if (parse_number(pi + 3, &divisor) != 0 || divisor == 0)
            return -1;
    } else if (pi[2] != '\0') {
        return -1;
    }
    *out = factor * acos(-1.0) / divisor;
    return isfinite(*out) ? 0 : -1;
}

/* A whole number from 1 to RADC_MAX_LEVELS. */
static int parse_count(double number, int *out)
{
    if (number != floor(number) || number < 1 || number > RADC_MAX_LEVELS)
        return -1;
    *out = (int)number;
    return 0;
}

/* The filters that have, or will have, options of their own. */
static const char *const FILTERS[] = {"mean", "log", "laws", "gabor", "wavelet",
                                      "simoncelli"};
#define N_FILTERS (sizeof FILTERS / sizeof FILTERS[0])

static int is_filter_name(const char *name)
{
    for (size_t k = 0; k < N_FILTERS; k++)
        if (strcmp(name, FILTERS[k]) == 0)
            return 1;
    return 0;
}

/* The filter whose name the option starts with ("--log-sigma" -> "log"), or NULL. */
static const char *filter_of(const char *option)
{
    if (strncmp(option, "--", 2) != 0)
        return NULL;
    for (size_t k = 0; k < N_FILTERS; k++) {
        size_t n = strlen(FILTERS[k]);
        if (strncmp(option + 2, FILTERS[k], n) == 0 && option[2 + n] == '-')
            return FILTERS[k];
    }
    return NULL;
}

/* The value of --filter, wherever it stands, or NULL. */
static const char *chosen_filter(int argc, char **argv)
{
    for (int i = 3; i + 1 < argc; i++)
        if (strcmp(argv[i], "--filter") == 0)
            return argv[i + 1];
    return NULL;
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
        const char *owner = filter_of(name);
        if (owner) {
            /* --<filter>-... belongs to that filter only. */
            const char *chosen = chosen_filter(argc, argv);
            if (!chosen) {
                snprintf(err, errlen, "%s needs --filter %s", name, owner);
                return -1;
            }
            /* An unknown filter name is reported as such, further down. */
            if (strcmp(chosen, owner) != 0 && is_filter_name(chosen)) {
                snprintf(err, errlen, "%s does not belong to --filter %s", name, chosen);
                return -1;
            }
        }
        if (strcmp(name, "--bin-min-roi") == 0) {
            o->settings.roi_minimum = 1;
            continue;
        }
        if (strcmp(name, "--rotation-invariant") == 0) {
            o->settings.rotation_invariant = 1;
            continue;
        }
        if (strcmp(name, "--round-intensities") == 0) {
            o->settings.round = 1;
            continue;
        }
        if (strcmp(name, "--family") != 0 && strcmp(name, "--texture") != 0 && strcmp(name, "--bin-number") != 0 &&
            strcmp(name, "--bin-size") != 0 && strcmp(name, "--bin-min") != 0 &&
            strcmp(name, "--reseg-min") != 0 && strcmp(name, "--reseg-max") != 0 &&
            strcmp(name, "--max-levels") != 0 && strcmp(name, "--max-pair-voxels") != 0 &&
            strcmp(name, "--reseg-sigma") != 0 && strcmp(name, "--interpolate-3d") != 0 &&
            strcmp(name, "--interpolate-2d") != 0 && strcmp(name, "--interpolation") != 0 &&
            strcmp(name, "--ivh-bin-size") != 0 && strcmp(name, "--ivh-bin-number") != 0 &&
            strcmp(name, "--filter") != 0 && strcmp(name, "--mean-support") != 0 &&
            strcmp(name, "--log-sigma") != 0 && strcmp(name, "--log-cutoff") != 0 &&
            strcmp(name, "--filter-dims") != 0 && strcmp(name, "--boundary") != 0 &&
            strcmp(name, "--wavelet-family") != 0 && strcmp(name, "--wavelet-subband") != 0 &&
            strcmp(name, "--wavelet-level") != 0 && strcmp(name, "--pooling") != 0 &&
            strcmp(name, "--laws-kernels") != 0 && strcmp(name, "--laws-energy") != 0 &&
            strcmp(name, "--gabor-sigma") != 0 && strcmp(name, "--gabor-lambda") != 0 &&
            strcmp(name, "--gabor-gamma") != 0 && strcmp(name, "--gabor-theta") != 0 &&
            strcmp(name, "--gabor-theta-step") != 0 &&
            strcmp(name, "--simoncelli-level") != 0 && strcmp(name, "--riesz-order") != 0 &&
            strcmp(name, "--write-response") != 0 && strcmp(name, "--response-type") != 0) {
            snprintf(err, errlen, "unknown option %s", name);
            return -1;
        }
        if (i + 1 >= argc) {
            snprintf(err, errlen, "%s needs a value", name);
            return -1;
        }
        const char *value = argv[++i];
        if (strcmp(name, "--family") == 0) {
            if (!radc_is_family(value)) {
                snprintf(err, errlen, "unknown family %s", value);
                return -1;
            }
            o->settings.family = value;
            continue;
        }
        if (strcmp(name, "--texture") == 0) {
            if (strcmp(value, "3d") != 0 && strcmp(value, "2d") != 0 &&
                strcmp(value, "2.5d") != 0 && strcmp(value, "all") != 0) {
                snprintf(err, errlen, "%s: '%s' is not a valid value", name, value);
                return -1;
            }
            o->settings.texture = value;
            continue;
        }
        if (strcmp(name, "--filter") == 0) {
            if (o->settings.filter) {
                snprintf(err, errlen, "only one --filter per run");
                return -1;
            }
            o->settings.filter = value;
            continue;
        }
        if (strcmp(name, "--wavelet-family") == 0) {
            o->settings.wavelet_family = value;
            continue;
        }
        if (strcmp(name, "--wavelet-subband") == 0) {
            o->settings.wavelet_subband = value;
            continue;
        }
        if (strcmp(name, "--laws-kernels") == 0) {
            o->settings.laws_kernels = value;
            continue;
        }
        if (strcmp(name, "--riesz-order") == 0) {
            o->settings.riesz_order = value;
            continue;
        }
        if (strcmp(name, "--pooling") == 0) {
            o->settings.pooling = value;
            continue;
        }
        if (strcmp(name, "--filter-dims") == 0) {
            o->settings.filter_dims = value;
            continue;
        }
        if (strcmp(name, "--boundary") == 0) {
            o->settings.boundary = value;
            continue;
        }
        if (strcmp(name, "--write-response") == 0) {
            o->settings.response_path = value;
            continue;
        }
        if (strcmp(name, "--response-type") == 0) {
            if (strcmp(value, "float32") != 0 && strcmp(value, "float64") != 0) {
                snprintf(err, errlen, "%s: '%s' is not a valid value", name, value);
                return -1;
            }
            o->settings.response_float64 = strcmp(value, "float64") == 0;
            continue;
        }
        if (strcmp(name, "--interpolation") == 0) {
            if (strcmp(value, "linear") != 0 && strcmp(value, "cubic-spline") != 0) {
                snprintf(err, errlen, "%s: '%s' is not a valid value", name, value);
                return -1;
            }
            o->settings.interpolation = value;
            continue;
        }
        if (strcmp(name, "--gabor-theta") == 0 || strcmp(name, "--gabor-theta-step") == 0) {
            int step = strcmp(name, "--gabor-theta-step") == 0;
            if (parse_angle(value, &number) != 0 || (step && !(number > 0))) {
                snprintf(err, errlen, "%s: '%s' is not a valid value", name, value);
                return -1;
            }
            if (step)
                o->settings.gabor_theta_step = number;
            else
                o->settings.gabor_theta = number;
            continue;
        }
        int valid = parse_number(value, &number) == 0;
        if (valid && (strcmp(name, "--interpolate-3d") == 0 ||
                      strcmp(name, "--interpolate-2d") == 0)) {
            int in_plane = name[strlen(name) - 2] == '2';
            if (!isnan(o->settings.spacing) && in_plane != o->settings.in_plane) {
                snprintf(err, errlen, "--interpolate-2d and --interpolate-3d exclude each other");
                return -1;
            }
            o->settings.in_plane = in_plane;
            valid = (o->settings.spacing = number) > 0;
        } else if (valid && strcmp(name, "--reseg-sigma") == 0) {
            valid = (o->settings.reseg_sigma = number) > 0;
        } else if (valid && strcmp(name, "--log-sigma") == 0)
            valid = (o->settings.log_sigma = number) > 0;
        else if (valid && strcmp(name, "--log-cutoff") == 0)
            valid = (o->settings.log_cutoff = number) > 0;
        else if (valid && strcmp(name, "--laws-energy") == 0) {
            valid = number == floor(number) && number >= 0 && number <= 1000;
            if (valid)
                o->settings.laws_energy = (int)number;
        }
        else if (valid && strcmp(name, "--gabor-sigma") == 0)
            valid = (o->settings.gabor_sigma = number) > 0;
        else if (valid && strcmp(name, "--gabor-lambda") == 0)
            valid = (o->settings.gabor_lambda = number) > 0;
        else if (valid && strcmp(name, "--gabor-gamma") == 0)
            valid = (o->settings.gabor_gamma = number) > 0;
        else if (valid && strcmp(name, "--simoncelli-level") == 0)
            valid = parse_count(number, &o->settings.simoncelli_level) == 0;
        else if (valid && strcmp(name, "--wavelet-level") == 0)
            valid = parse_count(number, &o->settings.wavelet_level) == 0;
        else if (valid && strcmp(name, "--mean-support") == 0)
            valid = parse_count(number, &o->settings.mean_support) == 0;
        else if (valid && strcmp(name, "--ivh-bin-number") == 0) {
            valid = parse_count(number, &o->settings.ivh_bins) == 0;
        } else if (valid && strcmp(name, "--ivh-bin-size") == 0) {
            valid = (o->settings.ivh_width = number) > 0;
        } else        if (valid && strcmp(name, "--bin-number") == 0)
            valid = parse_count(number, &o->settings.bins) == 0;
        else if (valid && strcmp(name, "--max-levels") == 0)
            valid = parse_count(number, &o->settings.max_levels) == 0;
        else if (valid && strcmp(name, "--max-pair-voxels") == 0) {
            valid = number == floor(number) && number >= 0 && number <= 1e12;
            if (valid)
                o->settings.max_pair_voxels = number < (double)SIZE_MAX ? (size_t)number : SIZE_MAX;
        }
        else if (valid && strcmp(name, "--bin-size") == 0)
            valid = (o->settings.width = number) > 0;
        else if (valid && strcmp(name, "--bin-min") == 0)
            o->settings.minimum = number;
        else if (valid && strcmp(name, "--reseg-min") == 0)
            o->settings.reseg_min = number;
        else if (valid)
            o->settings.reseg_max = number;
        if (!valid) {
            snprintf(err, errlen, "%s: '%s' is not a valid value", name, value);
            return -1;
        }
    }

    return radc_settings_check(&o->settings, err, errlen);
}

int main(int argc, char **argv)
{
    options o;
    radc_settings_default(&o.settings);
    for (int i = 1; i < argc; i++)
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0) {
            fputs(HELP, stdout);
            fputs(HELP_FILTERS, stdout);
            return 0;
        }
    char err[512] = "";
    if (parse_options(argc, argv, &o, err, sizeof err) != 0) {
        fprintf(stderr, "radc: %s\nTry 'radc --help'.\n", err);
        return 2;
    }

    radc_image img = {0}, mask = {0};
    static radc_table table;
    static char log[RADC_LOG_SIZE];
    int partial = 0, status = 1;

    if (radc_image_read(o.image, &img, err, sizeof err) == 0 &&
        radc_image_read(o.mask, &mask, err, sizeof err) == 0 &&
        radc_run(&img, &mask, &o.settings, &table, &partial, log, sizeof log,
                 err, sizeof err) == 0) {
        fputs(log, stderr);
        /* Everything is computed by now, so a failure leaves no partial CSV. */
        puts("family,feature,code,value");
        for (size_t i = 0; i < table.count; i++)
            printf("%s,%s,%s,%.10g\n", table.row[i].family, table.row[i].name,
                   table.row[i].code, table.row[i].value);
        status = partial ? 3 : 0;
    } else {
        fputs(log, stderr);
        fprintf(stderr, "radc: %s\n", err);
    }

    radc_image_free(&img);
    radc_image_free(&mask);
    return status;
}
