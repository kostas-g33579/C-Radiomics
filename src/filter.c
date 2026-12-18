/* Definitions: IBSI 2 reference manual, arXiv:2006.05470. */
#include "radc/filter.h"
#include "radc/fft.h"
#include "error.h"
#include "fft_convolve.h"
#include "padding.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/*
 * Convolves every line along 'axis' with the kernel of odd length m, in place.
 * Applying a separable filter axis by axis with padding equals padding in all
 * dimensions at once, for each of the four paddings. 'line' holds n + m - 1 values.
 */
static void convolve_axis(double *data, const size_t dim[3], int axis, const double *kernel,
                          long m, radc_padding padding, double *line)
{
    size_t stride = 1;
    for (int a = 0; a < axis; a++)
        stride *= dim[a];
    long n = (long)dim[axis], half = m / 2;
    size_t lines = dim[0] * dim[1] * dim[2] / dim[axis];

    for (size_t l = 0; l < lines; l++) {
        double *start = data + l / stride * stride * dim[axis] + l % stride;
        for (long i = 0; i < n + m - 1; i++) {
            long from = radc_pad_index(i - half, n, padding);
            line[i] = from < 0 ? 0.0 : start[(size_t)from * stride];
        }
        for (long i = 0; i < n; i++) {
            double sum = 0.0;
            /* Convolution: the kernel is read backwards. */
            for (long k = 0; k < m; k++)
                sum += kernel[m - 1 - k] * line[i + k];
            start[(size_t)i * stride] = sum;
        }
    }
}

/*
 * A kernel counts in voxels, so the filtered axes must have the same spacing. This is
 * a rule of this library, not of IBSI; see docs/features.md.
 */
static int check_spacing(const radc_image *in, int in_plane, char *err, size_t errlen)
{
    int axes = in_plane ? 2 : 3;
    double low = fabs(in->spacing[0]), high = low;
    for (int a = 0; a < axes; a++) {
        double s = fabs(in->spacing[a]);
        if (!(s > 0.0) || !isfinite(s))
            return radc_fail(err, errlen, "the image has no valid voxel spacing");
        low = s < low ? s : low;
        high = s > high ? s : high;
    }
    if (high - low <= 1e-5 * high)
        return 0;
    if (in_plane)
        return radc_fail(err, errlen, "2D filtering needs equal in-plane voxel spacing, "
                         "here %.7g x %.7g mm: interpolate to isotropic voxels "
                         "(--interpolate-2d)", in->spacing[0], in->spacing[1]);
    return radc_fail(err, errlen, "3D filtering needs equal voxel spacing on all three "
                     "axes, here %.7g x %.7g x %.7g mm: interpolate to isotropic voxels, "
                     "or use --filter-dims 2d", in->spacing[0], in->spacing[1],
                     in->spacing[2]);
}

/* A copy of 'in' to filter in place. */
static int copy_image(const radc_image *in, radc_image *out)
{
    size_t total = in->nx * in->ny * in->nz;
    *out = *in;
    out->data = malloc(total * sizeof *out->data);
    if (!out->data)
        return -1;
    memcpy(out->data, in->data, total * sizeof *out->data);
    return 0;
}

int radc_filter_mean(const radc_image *in, int support, int in_plane,
                     radc_padding padding, radc_image *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    if (check_spacing(in, in_plane, err, errlen) != 0)
        return -1;
    /* The largest support a NIfTI side could use. */
    if (support < 1 || support > INT16_MAX || support % 2 == 0)
        return radc_fail(err, errlen, "mean filter: the support must be an odd number");

    const size_t dim[3] = {in->nx, in->ny, in->nz};
    size_t longest = dim[0] > dim[1] ? dim[0] : dim[1];
    longest = dim[2] > longest ? dim[2] : longest;
    double *kernel = malloc((size_t)support * sizeof *kernel);
    double *line = malloc((longest + (size_t)support) * sizeof *line);
    if (!kernel || !line || copy_image(in, out) != 0) {
        free(kernel);
        free(line);
        return radc_fail(err, errlen, "mean filter: out of memory");
    }
    for (int k = 0; k < support; k++)
        kernel[k] = 1.0 / support;
    for (int axis = 0; axis < (in_plane ? 2 : 3); axis++)
        convolve_axis(out->data, dim, axis, kernel, support, padding, line);
    free(kernel);
    free(line);
    return 0;
}

#define PI 3.14159265358979323846
/* Largest half width of a kernel axis, and largest dense kernel. */
#define MAX_HALF 16000
#define MAX_KERNEL 10000000

/* Sigma in voxels and half width per axis of the LoG; the z axis is 0 in 2D. */
static int log_axes(const radc_image *in, double sigma, double cutoff, int in_plane,
                    double voxels[3], long half[3], char *err, size_t errlen)
{
    if (!(sigma > 0.0) || !isfinite(sigma) || !(cutoff > 0.0) || !isfinite(cutoff))
        return radc_fail(err, errlen, "LoG: sigma and cutoff must be above 0");
    if (check_spacing(in, in_plane, err, errlen) != 0)
        return -1;
    for (int a = 0; a < 3; a++) {
        voxels[a] = 0.0;
        half[a] = 0;
        if (a == 2 && in_plane)
            continue;
        double spacing = fabs(in->spacing[a]);
        voxels[a] = sigma / spacing;
        double width = floor(cutoff * voxels[a] + 0.5);
        if (!(width <= MAX_HALF))
            return radc_fail(err, errlen, "LoG: the kernel is too large");
        half[a] = (long)width;
    }
    return 0;
}

int radc_filter_log_direct(const radc_image *in, double sigma, double cutoff,
                           int in_plane, radc_padding padding, radc_image *out,
                           size_t size[3], char *err, size_t errlen)
{
    double s[3];
    long half[3];
    memset(out, 0, sizeof *out);
    if (log_axes(in, sigma, cutoff, in_plane, s, half, err, errlen) != 0)
        return -1;
    const long m[3] = {2 * half[0] + 1, 2 * half[1] + 1, 2 * half[2] + 1};
    if ((double)m[0] * m[1] * m[2] > MAX_KERNEL)
        return radc_fail(err, errlen, "LoG: the kernel is too large");
    int axes = in_plane ? 2 : 3;

    double *kernel = malloc((size_t)(m[0] * m[1] * m[2]) * sizeof *kernel);
    long *from[3] = {NULL, NULL, NULL};
    const long dim[3] = {(long)in->nx, (long)in->ny, (long)in->nz};
    int status = kernel && copy_image(in, out) == 0 ? 0 : -1;
    for (int a = 0; a < 3; a++) {
        from[a] = malloc((size_t)(dim[a] + 2 * half[a]) * sizeof *from[a]);
        if (!from[a])
            status = -1;
        else
            for (long i = 0; i < dim[a] + 2 * half[a]; i++)
                from[a][i] = radc_pad_index(i - half[a], dim[a], padding);
    }

    if (status == 0) {
        size_t w = 0;
        for (long kz = -half[2]; kz <= half[2]; kz++)
            for (long ky = -half[1]; ky <= half[1]; ky++)
                for (long kx = -half[0]; kx <= half[0]; kx++) {
                    const long k[3] = {kx, ky, kz};
                    double norm = 1.0, bracket = 0.0, exponent = 0.0;
                    for (int a = 0; a < axes; a++) {
                        double r = (double)k[a] * (double)k[a] / (s[a] * s[a]);
                        norm /= sqrt(2.0 * PI) * s[a];
                        bracket += (1.0 - r) / (s[a] * s[a]);
                        exponent += r / 2.0;
                    }
                    kernel[w++] = -norm * bracket * exp(-exponent);
                }

        size_t at = 0;
        for (long z = 0; z < dim[2]; z++)
            for (long y = 0; y < dim[1]; y++)
                for (long x = 0; x < dim[0]; x++, at++) {
                    double sum = 0.0;
                    for (long kz = 0; kz < m[2]; kz++) {
                        /* Convolution: offsets are taken backwards. */
                        long zz = from[2][z + 2 * half[2] - kz];
                        for (long ky = 0; zz >= 0 && ky < m[1]; ky++) {
                            long yy = from[1][y + 2 * half[1] - ky];
                            if (yy < 0)
                                continue;
                            const double *row = in->data + (zz * dim[1] + yy) * dim[0];
                            const double *g = kernel + (kz * m[1] + ky) * m[0];
                            for (long kx = 0; kx < m[0]; kx++) {
                                long xx = from[0][x + 2 * half[0] - kx];
                                if (xx >= 0)
                                    sum += g[kx] * row[xx];
                            }
                        }
                    }
                    out->data[at] = sum;
                }
    }

    free(kernel);
    for (int a = 0; a < 3; a++)
        free(from[a]);
    if (status != 0) {
        radc_image_free(out);
        return radc_fail(err, errlen, "LoG: out of memory");
    }
    for (int a = 0; size && a < 3; a++)
        size[a] = (size_t)m[a];
    return 0;
}

/*
 * Equation 4.2 is a sum of one term per axis, -g_a''(k_a) times the Gaussians g_b of
 * the other axes, so each term is a separable convolution.
 */
int radc_filter_log(const radc_image *in, double sigma, double cutoff, int in_plane,
                    radc_padding padding, radc_image *out, size_t size[3],
                    char *err, size_t errlen)
{
    double s[3];
    long half[3], longest = 0, line_length = 0;
    memset(out, 0, sizeof *out);
    if (log_axes(in, sigma, cutoff, in_plane, s, half, err, errlen) != 0)
        return -1;
    int axes = in_plane ? 2 : 3;
    const size_t dim[3] = {in->nx, in->ny, in->nz};
    size_t total = in->nx * in->ny * in->nz;
    for (int a = 0; a < 3; a++) {
        long m = 2 * half[a] + 1;
        if (m > longest)
            longest = m;
        if ((long)dim[a] + m - 1 > line_length)
            line_length = (long)dim[a] + m - 1;
    }

    /* Per axis the Gaussian and its second derivative, 'longest' values apart. */
    double *kernels = calloc(6 * (size_t)longest, sizeof *kernels);
    double *line = malloc((size_t)line_length * sizeof *line);
    double *term = malloc(total * sizeof *term);
    double *sum = calloc(total, sizeof *sum);
    if (!kernels || !line || !term || !sum || copy_image(in, out) != 0) {
        free(kernels);
        free(line);
        free(term);
        free(sum);
        return radc_fail(err, errlen, "LoG: out of memory");
    }
    for (int a = 0; a < axes; a++) {
        double *g = kernels + 2 * a * longest, *g2 = g + longest;
        for (long k = -half[a]; k <= half[a]; k++) {
            double r = (double)k * (double)k / (s[a] * s[a]);
            g[k + half[a]] = exp(-r / 2.0) / (sqrt(2.0 * PI) * s[a]);
            g2[k + half[a]] = -(1.0 - r) / (s[a] * s[a]) * g[k + half[a]];
        }
    }

    for (int derived = 0; derived < axes; derived++) {
        memcpy(term, in->data, total * sizeof *term);
        for (int a = 0; a < axes; a++)
            convolve_axis(term, dim, a, kernels + (2 * a + (a == derived)) * longest,
                          2 * half[a] + 1, padding, line);
        /* g2 is the second derivative; equation 4.2 has the sum with this sign. */
        for (size_t i = 0; i < total; i++)
            sum[i] += term[i];
    }
    memcpy(out->data, sum, total * sizeof *sum);

    free(kernels);
    free(line);
    free(term);
    free(sum);
    for (int a = 0; size && a < 3; a++)
        size[a] = (size_t)(2 * half[a] + 1);
    return 0;
}

/*
 * Low- and high-pass decomposition filters (dec_lo, dec_hi) of PyWavelets 1.8.0,
 * MIT licence, see THIRD_PARTY_NOTICES.md.
 */
static const struct wavelet {
    const char *name;
    int length;
    double low[18], high[18];
} WAVELETS[] = {
    {"haar", 2, {0.7071067811865476, 0.7071067811865476},
                {-0.7071067811865476, 0.7071067811865476}},
    {"db2", 4, {-0.12940952255126037, 0.2241438680420134, 0.8365163037378079,
                0.48296291314453416},
               {-0.48296291314453416, 0.8365163037378079, -0.2241438680420134,
                -0.12940952255126037}},
    {"db3", 6, {0.03522629188570953, -0.08544127388202666, -0.13501102001025458,
                0.45987750211849154, 0.8068915093110925, 0.33267055295008263},
               {-0.33267055295008263, 0.8068915093110925, -0.45987750211849154,
                -0.13501102001025458, 0.08544127388202666, 0.03522629188570953}},
    {"coif1", 6, {-0.015655728135791993, -0.07273261951252645, 0.3848648468648578,
                  0.8525720202116004, 0.3378976624574818, -0.07273261951252645},
                 {0.07273261951252645, 0.3378976624574818, -0.8525720202116004,
                  0.3848648468648578, 0.07273261951252645, -0.015655728135791993}},
    {"coif3", 18, {-3.459977319727278e-05, -7.0983302506379e-05, 0.0004662169598204029,
                   0.0011175187708306303, -0.0025745176881367972, -0.009007976136730624,
                   0.015880544863669452, 0.03455502757329774, -0.08230192710629983,
                   -0.07179982161915484, 0.42848347637737, 0.7937772226260872,
                   0.40517690240911824, -0.06112339000297255, -0.06577191128146936,
                   0.023452696142077168, 0.007782596425672746, -0.003793512864380802},
                  {0.003793512864380802, 0.007782596425672746, -0.023452696142077168,
                   -0.06577191128146936, 0.06112339000297255, 0.40517690240911824,
                   -0.7937772226260872, 0.42848347637737, 0.07179982161915484,
                   -0.08230192710629983, -0.03455502757329774, 0.015880544863669452,
                   0.009007976136730624, -0.0025745176881367972, -0.0011175187708306303,
                   0.0004662169598204029, 7.0983302506379e-05, -3.459977319727278e-05}},
};
#define MAX_LEVEL 10

int radc_wavelet_filters(const char *family, double low[18], double high[18])
{
    for (size_t k = 0; k < sizeof WAVELETS / sizeof WAVELETS[0]; k++)
        if (strcmp(family, WAVELETS[k].name) == 0) {
            memcpy(low, WAVELETS[k].low, sizeof WAVELETS[k].low);
            memcpy(high, WAVELETS[k].high, sizeof WAVELETS[k].high);
            return WAVELETS[k].length;
        }
    return 0;
}

/*
 * The kernel of one level, "a trous": 2^(level-1) - 1 zeros after every coefficient
 * (IBSI 2 4.6.2, the second alternative). Its length is even, so one zero is appended
 * to give it a centre (appendix A); 'flip' then reverses it, for a rotation.
 */
static long wavelet_kernel(const struct wavelet *w, char letter, int level, int flip,
                           double *kernel)
{
    long step = 1L << (level - 1), m = w->length * step + 1;
    const double *g = letter == 'L' ? w->low : w->high;
    for (long k = 0; k < m; k++)
        kernel[k] = 0.0;
    for (int k = 0; k < w->length; k++)
        kernel[flip ? m - 1 - k * step : k * step] = g[k];
    return m;
}

/* One orientation: which letter and direction each axis gets, and how often. */
struct orientation {
    char letter[3];
    int flip[3];
    int count;
};

/*
 * The right-angle rotations of a separable filter (IBSI 2 appendix A) are the
 * permutations and flips of its 1D kernels with determinant +1: 4 in 2D, 24 in 3D.
 * Rotations that give the same kernels are computed once.
 */
static int orientations(const char *subband, int axes, int rotate,
                        struct orientation list[24])
{
    static const int PERMUTATIONS[6][4] = { /* axis order, parity */
        {0, 1, 2, 1}, {1, 0, 2, -1}, {0, 2, 1, -1},
        {2, 1, 0, -1}, {1, 2, 0, 1}, {2, 0, 1, 1}};
    int n = 0;
    for (int p = 0; p < (rotate ? axes == 2 ? 2 : 6 : 1); p++)
        for (int flips = 0; flips < (rotate ? 1 << axes : 1); flips++) {
            struct orientation o = {{'L', 'L', 'L'}, {0, 0, 0}, 1};
            int determinant = PERMUTATIONS[p][3];
            for (int a = 0; a < axes; a++) {
                o.letter[a] = subband[PERMUTATIONS[p][a]];
                o.flip[a] = flips >> a & 1;
                if (o.flip[a])
                    determinant = -determinant;
            }
            if (determinant != 1)
                continue;
            int k = 0;
            while (k < n && (memcmp(list[k].letter, o.letter, sizeof o.letter) != 0 ||
                             memcmp(list[k].flip, o.flip, sizeof o.flip) != 0))
                k++;
            if (k < n)
                list[k].count++;
            else
                list[n++] = o;
        }
    return n;
}

/* Adds the response of one orientation, standing for 'count' rotations, to 'out'. */
static void pool(double *out, const double *term, size_t total, int first, int count,
                 radc_pooling pooling)
{
    for (size_t i = 0; i < total; i++) {
        double v = term[i];
        if (pooling == RADC_POOL_AVERAGE)
            out[i] = (first ? 0.0 : out[i]) + count * v;
        else if (first || pooling == RADC_POOL_NONE ||
                 (pooling == RADC_POOL_MAX ? v > out[i] : v < out[i]))
            out[i] = v;
    }
}

int radc_filter_wavelet(const radc_image *in, const char *family, const char *subband,
                        int level, int in_plane, radc_padding padding,
                        radc_pooling pooling, radc_image *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    const struct wavelet *w = NULL;
    for (size_t k = 0; k < sizeof WAVELETS / sizeof WAVELETS[0]; k++)
        if (strcmp(family, WAVELETS[k].name) == 0)
            w = &WAVELETS[k];
    if (!w)
        return radc_fail(err, errlen, "wavelet: the family must be haar, db2, db3, coif1 or coif3");
    int axes = in_plane ? 2 : 3;
    if (strlen(subband) != (size_t)axes || strspn(subband, "LH") != (size_t)axes)
        return radc_fail(err, errlen, "wavelet: the subband must be %d letters L or H "
                         "in %dD, such as %s", axes, axes, in_plane ? "LH" : "LLH");
    if (level < 1 || level > MAX_LEVEL)
        return radc_fail(err, errlen, "wavelet: the level must be 1 to %d", MAX_LEVEL);
    if (check_spacing(in, in_plane, err, errlen) != 0)
        return -1;

    const size_t dim[3] = {in->nx, in->ny, in->nz};
    size_t total = in->nx * in->ny * in->nz, longest = 0;
    for (int a = 0; a < 3; a++)
        longest = dim[a] > longest ? dim[a] : longest;
    size_t size = (size_t)w->length * ((size_t)1 << (level - 1)) + 1;

    struct orientation list[24];
    int n = orientations(subband, axes, pooling != RADC_POOL_NONE, list), weight = 0;
    double *kernel = malloc(size * sizeof *kernel);
    double *line = malloc((longest + size) * sizeof *line);
    double *term = malloc(total * sizeof *term);
    if (!kernel || !line || !term || copy_image(in, out) != 0) {
        free(kernel);
        free(line);
        free(term);
        return radc_fail(err, errlen, "wavelet: out of memory");
    }

    for (int o = 0; o < n; o++) {
        memcpy(term, in->data, total * sizeof *term);
        for (int j = 1; j <= level; j++)
            for (int a = 0; a < axes; a++) {
                long m = wavelet_kernel(w, j < level ? 'L' : list[o].letter[a], j,
                                        list[o].flip[a], kernel);
                convolve_axis(term, dim, a, kernel, m, padding, line);
            }
        weight += list[o].count;
        pool(out->data, term, total, o == 0, list[o].count, pooling);
    }
    if (pooling == RADC_POOL_AVERAGE)
        for (size_t i = 0; i < total; i++)
            out->data[i] /= weight;

    free(kernel);
    free(line);
    free(term);
    return 0;
}

/* IBSI 2 section 4.4: each kernel is its weights divided by the root of 'norm'. */
static const struct laws {
    char name[3];
    int length, norm, weight[5];
} LAWS[] = {
    {"L3", 3, 6, {1, 2, 1}},          {"L5", 5, 70, {1, 4, 6, 4, 1}},
    {"E3", 3, 2, {-1, 0, 1}},         {"E5", 5, 10, {-1, -2, 0, 2, 1}},
    {"S3", 3, 6, {-1, 2, -1}},        {"S5", 5, 6, {-1, 0, 2, 0, -1}},
    {"W5", 5, 10, {-1, 2, 0, -2, 1}}, {"R5", 5, 70, {1, -4, 6, -4, 1}},
};
#define N_LAWS (sizeof LAWS / sizeof LAWS[0])
#define MAX_ENERGY 1000

int radc_filter_laws(const radc_image *in, const char *kernels, int energy,
                     int in_plane, radc_padding padding, radc_pooling pooling,
                     radc_image *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    int axes = in_plane ? 2 : 3;
    /* One character per axis, the index in LAWS, for orientations(). */
    char ids[4] = {0};
    int known = strlen(kernels) == 2 * (size_t)axes;
    for (int a = 0; known && a < axes; a++) {
        size_t k = 0;
        while (k < N_LAWS && strncmp(kernels + 2 * a, LAWS[k].name, 2) != 0)
            k++;
        known = k < N_LAWS;
        ids[a] = (char)('0' + k);
    }
    if (!known)
        return radc_fail(err, errlen, "laws: %dD needs %d kernels of L3 L5 E3 E5 S3 S5 "
                         "W5 R5, such as %s", axes, axes, in_plane ? "L5E5" : "E5L5S5");
    if (energy > MAX_ENERGY)
        return radc_fail(err, errlen, "laws: the energy distance must be at most %d",
                         MAX_ENERGY);
    if (check_spacing(in, in_plane, err, errlen) != 0)
        return -1;

    const size_t dim[3] = {in->nx, in->ny, in->nz};
    size_t total = in->nx * in->ny * in->nz, longest = 0;
    for (int a = 0; a < 3; a++)
        longest = dim[a] > longest ? dim[a] : longest;
    size_t widest = energy < 2 ? 5 : 2 * (size_t)energy + 1;

    struct orientation list[24];
    int n = orientations(ids, axes, pooling != RADC_POOL_NONE, list), weight = 0;
    double *kernel = malloc(widest * sizeof *kernel);
    double *line = malloc((longest + widest) * sizeof *line);
    double *term = malloc(total * sizeof *term);
    if (!kernel || !line || !term || copy_image(in, out) != 0) {
        free(kernel);
        free(line);
        free(term);
        return radc_fail(err, errlen, "laws: out of memory");
    }

    for (int o = 0; o < n; o++) {
        memcpy(term, in->data, total * sizeof *term);
        for (int a = 0; a < axes; a++) {
            const struct laws *g = &LAWS[list[o].letter[a] - '0'];
            for (int k = 0; k < g->length; k++)
                kernel[list[o].flip[a] ? g->length - 1 - k : k] =
                    g->weight[k] / sqrt((double)g->norm);
            convolve_axis(term, dim, a, kernel, g->length, padding, line);
        }
        weight += list[o].count;
        pool(out->data, term, total, o == 0, list[o].count, pooling);
    }
    if (pooling == RADC_POOL_AVERAGE)
        for (size_t i = 0; i < total; i++)
            out->data[i] /= weight;

    /* One energy image, of the pooled response. */
    if (energy >= 0) {
        long m = 2 * (long)energy + 1;
        for (size_t i = 0; i < total; i++)
            out->data[i] = fabs(out->data[i]);
        for (long k = 0; k < m; k++)
            kernel[k] = 1.0 / m;
        for (int a = 0; a < axes; a++)
            convolve_axis(out->data, dim, a, kernel, m, padding, line);
    }

    free(kernel);
    free(line);
    free(term);
    return 0;
}

#define MAX_ORIENTATIONS 3600

/* Equation 4.3 on a grid of m1 x m2 around its centre; k1 is the first index. */
static void gabor_kernel(double sigma, double lambda, double gamma, double theta,
                         long m1, long m2, double *kernel)
{
    for (long j = 0; j < m2; j++)
        for (long i = 0; i < m1; i++) {
            double k1 = (double)(i - m1 / 2), k2 = (double)(j - m2 / 2);
            double r1 = cos(theta) * k1 + sin(theta) * k2;
            double r2 = sin(theta) * k1 - cos(theta) * k2;
            double envelope = exp(-(r1 * r1 + gamma * gamma * r2 * r2) /
                                  (2.0 * sigma * sigma));
            double phase = 2.0 * PI * r1 / lambda;
            kernel[2 * (j * m1 + i)] = envelope * cos(phase);
            kernel[2 * (j * m1 + i) + 1] = envelope * sin(phase);
        }
}

/* Direct convolution of the padded plane 'e', (n1 + m1 - 1) wide, with a kernel. */
static void convolve_plane(const double *e, long n1, long n2, long m1, long m2,
                           const double *kernel, double *out)
{
    long width = n1 + m1 - 1;
    for (long y = 0; y < n2; y++)
        for (long x = 0; x < n1; x++) {
            double re = 0.0, im = 0.0;
            for (long j = 0; j < m2; j++) {
                const double *row = e + (y + m2 - 1 - j) * width + x + m1 - 1;
                const double *g = kernel + 2 * j * m1;
                for (long i = 0; i < m1; i++) {
                    re += g[2 * i] * row[-i];
                    im += g[2 * i + 1] * row[-i];
                }
            }
            out[2 * (y * n1 + x)] = re;
            out[2 * (y * n1 + x) + 1] = im;
        }
}

/*
 * Filters every slice of the plane of axes 'a' and 'b' and adds 'share' times the
 * pooled moduli to 'sum'.
 */
static int gabor_planes(const radc_image *in, const radc_gabor *g, int a, int b,
                        radc_padding padding, int count, double share, double *sum)
{
    const size_t dim[3] = {in->nx, in->ny, in->nz};
    const size_t stride[3] = {1, in->nx, in->nx * in->ny};
    int c = 3 - a - b;
    long n1 = (long)dim[a], n2 = (long)dim[b];
    long m1 = n1 | 1, m2 = n2 | 1; /* equation 4.5 */
    size_t pixels = (size_t)(n1 * n2), taps = (size_t)(m1 * m2);
    /* Within one plane the spacing is that of its first axis (checked equal). */
    double sigma = g->sigma / fabs(in->spacing[a]);
    double lambda = g->lambda / fabs(in->spacing[a]);

    radc_conv *conv = g->direct ? NULL : radc_conv_new(n1, n2, m1, m2);
    if (!g->direct && !conv)
        return -1;
    size_t each = conv ? radc_conv_length(conv) : 2 * taps;
    size_t extended = (size_t)((n1 + m1 - 1) * (n2 + m2 - 1));

    double *kernels = malloc((size_t)count * each * sizeof *kernels);
    double *kernel = malloc(2 * taps * sizeof *kernel);
    double *plane = malloc(pixels * sizeof *plane);
    double *image = malloc((conv ? each : extended) * sizeof *image);
    double *work = conv ? malloc(each * sizeof *work) : NULL;
    double *response = malloc(2 * pixels * sizeof *response);
    double *modulus = malloc(pixels * sizeof *modulus);
    double *pooled = malloc(pixels * sizeof *pooled);
    int status = kernels && kernel && plane && image && (!conv || work) && response &&
                         modulus && pooled ? 0 : -1;

    for (int o = 0; status == 0 && o < count; o++) {
        double theta = g->orientations ? 2.0 * PI * o / g->orientations : g->theta;
        gabor_kernel(sigma, lambda, g->gamma, theta, m1, m2, kernel);
        if (conv)
            status = radc_conv_kernel(conv, kernel, kernels + o * each);
        else
            memcpy(kernels + o * each, kernel, 2 * taps * sizeof *kernel);
    }

    for (size_t s = 0; status == 0 && s < dim[c]; s++) {
        const double *slice = in->data + s * stride[c];
        for (long y = 0; y < n2; y++)
            for (long x = 0; x < n1; x++)
                plane[y * n1 + x] = slice[(size_t)x * stride[a] + (size_t)y * stride[b]];
        if (conv) {
            status = radc_conv_image(conv, plane, padding, image);
        } else {
            for (long y = 0; y < n2 + m2 - 1; y++)
                for (long x = 0; x < n1 + m1 - 1; x++) {
                    long xx = radc_pad_index(x - m1 / 2, n1, padding);
                    long yy = radc_pad_index(y - m2 / 2, n2, padding);
                    image[y * (n1 + m1 - 1) + x] =
                        xx < 0 || yy < 0 ? 0.0 : plane[yy * n1 + xx];
                }
        }
        for (int o = 0; status == 0 && o < count; o++) {
            if (conv)
                status = radc_conv_apply(conv, image, kernels + o * each, work, response);
            else
                convolve_plane(image, n1, n2, m1, m2, kernels + o * each, response);
            for (size_t i = 0; i < pixels; i++)
                modulus[i] = hypot(response[2 * i], response[2 * i + 1]);
            pool(pooled, modulus, pixels, o == 0, 1, g->pooling);
        }
        double scale = share / (g->pooling == RADC_POOL_AVERAGE ? count : 1);
        double *to = sum + s * stride[c];
        for (long y = 0; status == 0 && y < n2; y++)
            for (long x = 0; x < n1; x++)
                to[(size_t)x * stride[a] + (size_t)y * stride[b]] += scale * pooled[y * n1 + x];
    }

    radc_conv_free(conv);
    free(kernels);
    free(kernel);
    free(plane);
    free(image);
    free(work);
    free(response);
    free(modulus);
    free(pooled);
    return status;
}

int radc_filter_gabor(const radc_image *in, const radc_gabor *g, int in_plane,
                      radc_padding padding, radc_image *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    if (!(g->sigma > 0) || !isfinite(g->sigma) || !(g->lambda > 0) || !isfinite(g->lambda) ||
        !(g->gamma > 0) || !isfinite(g->gamma) || (!g->orientations && !isfinite(g->theta)))
        return radc_fail(err, errlen, "gabor: sigma, lambda and gamma must be above 0 and "
                                      "theta a number");
    if (g->orientations < 0 || g->orientations > MAX_ORIENTATIONS)
        return radc_fail(err, errlen, "gabor: 1 to %d orientations", MAX_ORIENTATIONS);
    if (!g->orientations != (g->pooling == RADC_POOL_NONE))
        return radc_fail(err, errlen, "gabor: pooling goes with several orientations");
    if (check_spacing(in, in_plane, err, errlen) != 0)
        return -1;
    if (copy_image(in, out) != 0)
        return radc_fail(err, errlen, "gabor: out of memory");
    size_t total = in->nx * in->ny * in->nz;
    memset(out->data, 0, total * sizeof *out->data);

    /* The modulus at theta + pi equals that at theta: half a turn is enough. */
    int count = !g->orientations ? 1
                : g->orientations % 2 ? g->orientations
                                      : g->orientations / 2;
    static const int PLANES[3][2] = {{0, 1}, {0, 2}, {1, 2}};
    int planes = in_plane ? 1 : 3;
    for (int p = 0; p < planes; p++)
        if (gabor_planes(in, g, PLANES[p][0], PLANES[p][1], padding, count, 1.0 / planes,
                         out->data) != 0) {
            radc_image_free(out);
            return radc_fail(err, errlen, "gabor: out of memory");
        }
    return 0;
}

/*
 * The coordinate of DFT index k on an axis of n voxels: n points from -pi to pi, both
 * ends included, centred as the frequencies are. This is what the IBSI reference maps
 * use; it is not 2 pi k / n (docs/features.md).
 */
static double frequency(size_t k, size_t n)
{
    return n < 2 ? 0.0 : PI * (2.0 * (double)((k + n / 2) % n) / (double)(n - 1) - 1.0);
}

/* What equation 4.11 multiplies a spectrum by at (u, v, w), without (-j)^L. */
static double riesz_gain(const int order[3], double coefficient, double u, double v,
                         double w)
{
    double r = sqrt(u * u + v * v + w * w);
    if (!(r > 0.0))
        return 0.0;
    return coefficient * pow(u / r, order[0]) * pow(v / r, order[1]) * pow(w / r, order[2]);
}

/*
 * Multiplies the spectrum of 'img' by the Simoncelli band of 'level' (0: none) and by
 * the Riesz transform of 'order' (NULL: none), in place; slice by slice if 'in_plane'.
 */
static int fourier_filter(radc_image *img, int level, const int *order, int in_plane,
                          char *err, size_t errlen)
{
    size_t nz = in_plane ? 1 : img->nz, block = img->nx * img->ny * nz;
    size_t total = img->nx * img->ny * img->nz;
    double nyquist = level ? PI / (double)(1L << (level - 1)) : 0.0;
    double coefficient = 1.0;
    int degree = 0;
    for (int a = 0; order && a < 3; a++)
        for (int k = 1; k <= order[a]; k++)
            coefficient *= (double)++degree / k; /* L! / (l1! l2! l3!) */
    coefficient = sqrt(coefficient);
    /* (-j)^L */
    static const double TURN[4][2] = {{1, 0}, {0, -1}, {-1, 0}, {0, 1}};

    double *spectrum = malloc(2 * block * sizeof *spectrum);
    if (!spectrum)
        return radc_fail(err, errlen, "filter: out of memory");
    int status = 0;
    for (size_t start = 0; status == 0 && start < total; start += block) {
        for (size_t i = 0; i < block; i++) {
            spectrum[2 * i] = img->data[start + i];
            spectrum[2 * i + 1] = 0.0;
        }
        status = radc_fft3(spectrum, img->nx, img->ny, nz, 0, err, errlen);
        if (status != 0)
            break;
        size_t i = 0;
        for (size_t z = 0; z < nz; z++)
            for (size_t y = 0; y < img->ny; y++)
                for (size_t x = 0; x < img->nx; x++, i++) {
                    double u = frequency(x, img->nx), v = frequency(y, img->ny);
                    double w = in_plane ? 0.0 : frequency(z, nz);
                    double gain = 1.0;
                    if (level) {
                        double r = sqrt(u * u + v * v + w * w);
                        gain = r >= nyquist / 4.0 && r <= nyquist
                                   ? cos(PI / 2.0 * log2(2.0 * r / nyquist))
                                   : 0.0;
                    }
                    double re = spectrum[2 * i] * gain, im = spectrum[2 * i + 1] * gain;
                    if (order) {
                        double g = riesz_gain(order, coefficient, u, v, w);
                        double p = g * TURN[degree % 4][0], q = g * TURN[degree % 4][1];
                        double t = re * p - im * q;
                        im = re * q + im * p;
                        re = t;
                    }
                    spectrum[2 * i] = re;
                    spectrum[2 * i + 1] = im;
                }
        status = radc_fft3(spectrum, img->nx, img->ny, nz, 1, err, errlen);
        /* The response map is the real part. */
        for (size_t k = 0; status == 0 && k < block; k++)
            img->data[start + k] = spectrum[2 * k];
    }
    free(spectrum);
    return status;
}

/* 'in' extended by margin[a] voxels on both sides of axis a, with the boundary mode. */
static int pad_image(const radc_image *in, const size_t margin[3], radc_padding padding,
                     radc_image *out)
{
    *out = *in;
    out->nx = in->nx + 2 * margin[0];
    out->ny = in->ny + 2 * margin[1];
    out->nz = in->nz + 2 * margin[2];
    out->data = malloc(out->nx * out->ny * out->nz * sizeof *out->data);
    if (!out->data)
        return -1;
    size_t i = 0;
    for (size_t z = 0; z < out->nz; z++) {
        long zz = radc_pad_index((long)z - (long)margin[2], (long)in->nz, padding);
        for (size_t y = 0; y < out->ny; y++) {
            long yy = radc_pad_index((long)y - (long)margin[1], (long)in->ny, padding);
            for (size_t x = 0; x < out->nx; x++, i++) {
                long xx = radc_pad_index((long)x - (long)margin[0], (long)in->nx, padding);
                out->data[i] = xx < 0 || yy < 0 || zz < 0
                                   ? 0.0
                                   : in->data[((size_t)zz * in->ny + (size_t)yy) * in->nx +
                                              (size_t)xx];
            }
        }
    }
    return 0;
}

/* The part of 'padded' that pad_image added the margins to. */
static void crop_margin(const radc_image *padded, const size_t margin[3], radc_image *out)
{
    size_t i = 0;
    for (size_t z = 0; z < out->nz; z++)
        for (size_t y = 0; y < out->ny; y++, i += out->nx)
            memcpy(out->data + i,
                   padded->data + ((z + margin[2]) * padded->ny + y + margin[1]) * padded->nx +
                       margin[0],
                   out->nx * sizeof *out->data);
}

static int check_order(const int order[3], int in_plane)
{
    int sum = 0;
    for (int a = 0; a < 3; a++) {
        if (order[a] < 0 || order[a] > MAX_LEVEL)
            return -1;
        sum += order[a];
    }
    return sum < 1 || sum > MAX_LEVEL || (in_plane && order[2]) ? -1 : 0;
}

/*
 * Every Fourier-domain filter: pads by half the image size (not if periodic), applies
 * the LoG of 'sigma' and 'cutoff' if 'level' is 0, filters in the Fourier domain and
 * crops back.
 */
static int fourier_padded(const radc_image *in, const int *order, int level, double sigma,
                          double cutoff, int in_plane, radc_padding padding,
                          radc_image *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    if (check_spacing(in, in_plane, err, errlen) != 0)
        return -1;

    size_t margin[3] = {0, 0, 0};
    const size_t dim[3] = {in->nx, in->ny, in->nz};
    if (padding != RADC_PAD_PERIODIC)
        for (int a = 0; a < (in_plane ? 2 : 3); a++)
            margin[a] = dim[a] / 2;

    radc_image padded, response = {0};
    if (pad_image(in, margin, padding, &padded) != 0)
        return radc_fail(err, errlen, "filter: out of memory");
    int status = 0;
    if (!level) {
        status = radc_filter_log(&padded, sigma, cutoff, in_plane, padding, &response,
                                 NULL, err, errlen);
        if (status == 0) {
            radc_image_free(&padded);
            padded = response;
        }
    }
    if (status == 0)
        status = fourier_filter(&padded, level, order, in_plane, err, errlen);
    if (status == 0 && copy_image(in, out) != 0)
        status = radc_fail(err, errlen, "filter: out of memory");
    if (status == 0)
        crop_margin(&padded, margin, out);
    radc_image_free(&padded);
    return status;
}

static int check_level(int level, char *err, size_t errlen)
{
    if (level >= 1 && level <= MAX_LEVEL)
        return 0;
    return radc_fail(err, errlen, "simoncelli: the level must be 1 to %d", MAX_LEVEL);
}

static int check_riesz(const int order[3], int in_plane, char *err, size_t errlen)
{
    if (check_order(order, in_plane) == 0)
        return 0;
    return radc_fail(err, errlen, "riesz: the orders must be 0 or more with a sum of "
                                  "1 to %d", MAX_LEVEL);
}

int radc_filter_riesz_log(const radc_image *in, const int order[3], double sigma,
                          double cutoff, int in_plane, radc_padding padding,
                          radc_image *out, char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    if (check_riesz(order, in_plane, err, errlen) != 0)
        return -1;
    return fourier_padded(in, order, 0, sigma, cutoff, in_plane, padding, out, err, errlen);
}

int radc_filter_riesz_simoncelli(const radc_image *in, const int order[3], int level,
                                 int in_plane, radc_padding padding, radc_image *out,
                                 char *err, size_t errlen)
{
    memset(out, 0, sizeof *out);
    if (check_level(level, err, errlen) != 0 ||
        check_riesz(order, in_plane, err, errlen) != 0)
        return -1;
    return fourier_padded(in, order, level, 0.0, 0.0, in_plane, padding, out, err, errlen);
}

int radc_filter_simoncelli(const radc_image *in, int level, int in_plane,
                           radc_padding padding, radc_image *out, char *err,
                           size_t errlen)
{
    memset(out, 0, sizeof *out);
    if (check_level(level, err, errlen) != 0)
        return -1;
    return fourier_padded(in, NULL, level, 0.0, 0.0, in_plane, padding, out, err, errlen);
}
