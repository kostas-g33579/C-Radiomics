/* Definitions: IBSI reference manual, morphological features (HCUG). */
#include "radc/morphology.h"
#include "error.h"
#include "hull.h"
#include "mesh.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#define PI 3.14159265358979323846
#define AEE_TERMS 20 /* the manual stops the Legendre series after nu = 20 */

typedef struct {
    int32_t x, y, z; /* voxel index */
    double value;    /* intensity */
} voxel;

static double square(double x) { return x * x; }

static double distance(const int32_t *a, const int32_t *b, const double half[3])
{
    double sum = 0.0;
    for (int k = 0; k < 3; k++)
        sum += square((a[k] - b[k]) * half[k]);
    return sqrt(sum);
}

/* Eigenvalues of a symmetric 3x3 matrix by Jacobi rotations, in descending order. */
static void eigenvalues(double m[3][3], double out[3])
{
    for (int sweep = 0; sweep < 50; sweep++) {
        if (m[0][1] == 0.0 && m[0][2] == 0.0 && m[1][2] == 0.0)
            break;
        for (int p = 0; p < 2; p++)
            for (int q = p + 1; q < 3; q++) {
                if (fabs(m[p][q]) <= 1e-18 * (fabs(m[p][p]) + fabs(m[q][q]))) {
                    m[p][q] = m[q][p] = 0.0;
                    continue;
                }
                double theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
                double t = copysign(1.0, theta) / (fabs(theta) + sqrt(theta * theta + 1.0));
                double c = 1.0 / sqrt(t * t + 1.0), s = t * c;
                for (int k = 0; k < 3; k++) {
                    double a = m[k][p], b = m[k][q];
                    m[k][p] = c * a - s * b;
                    m[k][q] = s * a + c * b;
                }
                for (int k = 0; k < 3; k++) {
                    double a = m[p][k], b = m[q][k];
                    m[p][k] = c * a - s * b;
                    m[q][k] = s * a + c * b;
                }
            }
    }
    for (int k = 0; k < 3; k++)
        out[k] = m[k][k] > 0.0 ? m[k][k] : 0.0;
    for (int i = 0; i < 2; i++)
        for (int j = i + 1; j < 3; j++)
            if (out[j] > out[i]) {
                double t = out[i];
                out[i] = out[j];
                out[j] = t;
            }
}

/*
 * Surface area of an ellipsoid with semi-axes a >= b >= c > 0 or c = 0 (RDD2).
 * q_nu = (alpha beta)^nu P_nu(x) follows from the Legendre recurrence without
 * dividing by alpha beta, which is 0 for spheroids.
 */
static double ellipsoid_area(double a, double b, double c)
{
    double alpha2 = 1.0 - square(b / a), beta2 = 1.0 - square(c / a);
    double m = (alpha2 + beta2) / 2.0, g = alpha2 * beta2;
    double previous = 1.0, current = m, sum = 1.0;
    for (int nu = 1; nu <= AEE_TERMS; nu++) {
        sum += current / (1.0 - 4.0 * nu * nu);
        double next = ((2 * nu + 1) * m * current - nu * g * previous) / (nu + 1);
        previous = current;
        current = next;
    }
    return 4.0 * PI * a * b * sum;
}

/* Area, volume, diameter and vertex extent of the convex hull of the mesh. */
static int hull_features(const int32_t (*v)[3], size_t n, const double half[3],
                         double *area, double *volume, double *diameter)
{
    size_t (*face)[3] = NULL;
    size_t n_faces = 0;
    if (radc_hull(v, n, &face, &n_faces) != 0)
        return -1;
    unsigned char *on_hull = calloc(n, 1);
    size_t *corner = malloc(n * sizeof *corner);
    if (!on_hull || !corner) {
        free(face);
        free(on_hull);
        free(corner);
        return -1;
    }

    *area = 0.0;
    double signed_volume = 0.0;
    size_t n_corners = 0;
    for (size_t f = 0; f < n_faces; f++) {
        double p[3][3];
        for (int i = 0; i < 3; i++) {
            size_t id = face[f][i];
            for (int k = 0; k < 3; k++)
                p[i][k] = (v[id][k] - v[0][k]) * half[k];
            if (!on_hull[id]) {
                on_hull[id] = 1;
                corner[n_corners++] = id;
            }
        }
        double u[3], w[3], normal[3];
        for (int k = 0; k < 3; k++) {
            u[k] = p[1][k] - p[0][k];
            w[k] = p[2][k] - p[0][k];
        }
        normal[0] = u[1] * w[2] - u[2] * w[1];
        normal[1] = u[2] * w[0] - u[0] * w[2];
        normal[2] = u[0] * w[1] - u[1] * w[0];
        *area += 0.5 * sqrt(square(normal[0]) + square(normal[1]) + square(normal[2]));
        signed_volume += p[0][0] * normal[0] + p[0][1] * normal[1] + p[0][2] * normal[2];
    }
    *volume = fabs(signed_volume) / 6.0;

    /* The two most distant mesh vertices are corners of the hull (L0JK). */
    *diameter = 0.0;
    for (size_t i = 0; i < n_corners; i++)
        for (size_t j = i + 1; j < n_corners; j++)
            *diameter = fmax(*diameter, distance(v[corner[i]], v[corner[j]], half));

    free(face);
    free(on_hull);
    free(corner);
    return 0;
}

/*
 * Moran's I and Geary's C over all pairs of the n voxels, weighted by the inverse
 * distance. The values are offsets from their mean; 'extent' is the size of their
 * bounding box. Weights are tabulated by index offset.
 */
static int autocorrelation(const voxel *v, size_t n, const size_t extent[3],
                           const double spacing[3], double *moran, double *geary)
{
    double *table = malloc(extent[0] * extent[1] * extent[2] * sizeof *table);
    if (!table)
        return -1;
    size_t i = 0;
    for (size_t z = 0; z < extent[2]; z++)
        for (size_t y = 0; y < extent[1]; y++)
            for (size_t x = 0; x < extent[0]; x++, i++)
                table[i] = i ? 1.0 / sqrt(square(x * spacing[0]) + square(y * spacing[1]) +
                                          square(z * spacing[2]))
                             : 0.0;

    double weight = 0.0, product = 0.0, difference = 0.0, variance = 0.0;
    for (size_t a = 0; a < n; a++) {
        variance += square(v[a].value);
        double w_sum = 0.0, p_sum = 0.0, d_sum = 0.0;
        for (size_t b = a + 1; b < n; b++) {
            size_t dx = (size_t)abs(v[b].x - v[a].x);
            size_t dy = (size_t)abs(v[b].y - v[a].y);
            size_t dz = (size_t)abs(v[b].z - v[a].z);
            double w = table[(dz * extent[1] + dy) * extent[0] + dx];
            w_sum += w;
            p_sum += w * v[b].value;
            d_sum += w * square(v[a].value - v[b].value);
        }
        weight += w_sum;
        product += v[a].value * p_sum;
        difference += d_sum;
    }
    free(table);

    /* Each pair was taken once; the factor 2 of both orders cancels. */
    int defined = n > 1 && variance > 0.0;
    *moran = defined ? (double)n / weight * product / variance : NAN;
    *geary = defined ? (double)(n - 1) / (2.0 * weight) * difference / variance : NAN;
    return 0;
}

int radc_morphology_compute(const radc_image *img, const radc_image *morph,
                            const radc_image *intensity, radc_morphology *out,
                            char *err, size_t errlen)
{
    const size_t dim[3] = {img->nx, img->ny, img->nz};
    const radc_image *masks[2] = {morph, intensity};
    for (int m = 0; m < 2; m++)
        if (masks[m]->nx != dim[0] || masks[m]->ny != dim[1] || masks[m]->nz != dim[2])
            return radc_fail(err, errlen, "morphology: image and mask differ in size");

    double spacing[3], half[3];
    for (int k = 0; k < 3; k++) {
        spacing[k] = fabs(img->spacing[k]);
        if (!(spacing[k] > 0.0) || !isfinite(spacing[k]))
            return radc_fail(err, errlen, "morphology: the image has no valid voxel spacing");
        half[k] = spacing[k] / 2.0;
        if (dim[k] > (1 << 18))
            return radc_fail(err, errlen, "morphology: image is too large");
    }
    size_t voxels = dim[0] * dim[1] * dim[2];

    /* Counts and the bounding box of the intensity voxels. */
    size_t n_morph = 0, n_int = 0;
    size_t low[3] = {dim[0], dim[1], dim[2]}, high[3] = {0, 0, 0};
    for (size_t i = 0; i < voxels; i++) {
        n_morph += morph->data[i] > 0.5;
        if (!(intensity->data[i] > 0.5))
            continue;
        if (!isfinite(img->data[i]))
            return radc_fail(err, errlen, "morphology: NaN or infinite value in the ROI");
        n_int++;
        const size_t at[3] = {i % dim[0], i / dim[0] % dim[1], i / dim[0] / dim[1]};
        for (int k = 0; k < 3; k++) {
            low[k] = at[k] < low[k] ? at[k] : low[k];
            high[k] = at[k] > high[k] ? at[k] : high[k];
        }
    }
    if (n_morph == 0 || n_int == 0)
        return radc_fail(err, errlen, "morphology: empty mask");

    /* Mesh. */
    double area, volume;
    radc_mesh_area_volume(morph->data, dim, spacing, &area, &volume);
    int32_t (*vertex)[3] = NULL;
    size_t n_vertex = 0;
    double hull_area, hull_volume, diameter;
    voxel *roi = malloc(n_int * sizeof *roi);
    if (!roi || radc_mesh_vertices(morph->data, dim, &vertex, &n_vertex) != 0 ||
        hull_features((const int32_t (*)[3])vertex, n_vertex, half, &hull_area,
                      &hull_volume, &diameter) != 0) {
        free(roi);
        free(vertex);
        return radc_fail(err, errlen, "morphology: out of memory");
    }

    double box[3];
    for (int k = 0; k < 3; k++) {
        int32_t min = vertex[0][k], max = vertex[0][k];
        for (size_t i = 1; i < n_vertex; i++) {
            min = vertex[i][k] < min ? vertex[i][k] : min;
            max = vertex[i][k] > max ? vertex[i][k] : max;
        }
        box[k] = (max - min) * half[k];
    }
    free(vertex);

    /* Centres of mass and, for the principal axes, the covariance of the voxel
       centres of the morphological mask. The covariance is the sample one (N - 1):
       the digital phantom references of the axis lengths require it. Coordinates are
       relative to the lowest intensity voxel, so a flat ROI stays exactly flat. */
    double mean[3] = {0}, weighted[3] = {0}, sum_value = 0.0, cov[3][3] = {{0}};
    size_t k_int = 0;
    double spread = n_morph > 1 ? (double)(n_morph - 1) : 1.0; /* one voxel: all 0 */
    for (int pass = 0; pass < 2; pass++)
        for (size_t i = 0; i < voxels; i++) {
            const size_t at[3] = {i % dim[0], i / dim[0] % dim[1], i / dim[0] / dim[1]};
            double p[3];
            for (int k = 0; k < 3; k++)
                p[k] = ((double)at[k] - (double)low[k]) * spacing[k];
            if (pass == 0 && intensity->data[i] > 0.5) {
                sum_value += img->data[i];
                for (int k = 0; k < 3; k++)
                    weighted[k] += img->data[i] * p[k];
                roi[k_int++] = (voxel){(int32_t)at[0], (int32_t)at[1], (int32_t)at[2],
                                       img->data[i]};
            }
            if (!(morph->data[i] > 0.5))
                continue;
            for (int k = 0; k < 3; k++) {
                if (pass == 0)
                    mean[k] += p[k] / (double)n_morph;
                else
                    for (int j = 0; j < 3; j++)
                        cov[k][j] += (p[k] - mean[k]) * (p[j] - mean[j]) / spread;
            }
        }

    double mean_value = sum_value / (double)n_int;
    for (size_t i = 0; i < n_int; i++)
        roi[i].value -= mean_value;
    const size_t extent[3] = {high[0] - low[0] + 1, high[1] - low[1] + 1,
                              high[2] - low[2] + 1};
    if (autocorrelation(roi, n_int, extent, spacing, &out->morans_i, &out->gearys_c) != 0) {
        free(roi);
        return radc_fail(err, errlen, "morphology: out of memory");
    }
    free(roi);

    double lambda[3];
    eigenvalues(cov, lambda);
    double a = 2.0 * sqrt(lambda[0]), b = 2.0 * sqrt(lambda[1]), c = 2.0 * sqrt(lambda[2]);

    out->volume_mesh = volume;
    out->volume_voxel_counting = (double)n_morph * spacing[0] * spacing[1] * spacing[2];
    out->surface_area = area;
    out->surface_to_volume_ratio = area / volume;
    out->compactness_1 = volume / (sqrt(PI) * pow(area, 1.5));
    double compactness_2 = 36.0 * PI * square(volume) / (area * area * area);
    out->compactness_2 = compactness_2;
    out->spherical_disproportion = area / cbrt(36.0 * PI * square(volume));
    out->sphericity = cbrt(36.0 * PI * square(volume)) / area;
    out->asphericity = cbrt(1.0 / compactness_2) - 1.0;
    double shift = 0.0;
    for (int k = 0; k < 3; k++)
        shift += square(mean[k] - weighted[k] / sum_value);
    out->centre_of_mass_shift = sum_value != 0.0 ? sqrt(shift) : NAN;
    out->maximum_3d_diameter = diameter;
    out->major_axis_length = 2.0 * a;
    out->minor_axis_length = 2.0 * b;
    out->least_axis_length = 2.0 * c;
    out->elongation = lambda[0] > 0.0 ? sqrt(lambda[1] / lambda[0]) : NAN;
    out->flatness = lambda[0] > 0.0 ? sqrt(lambda[2] / lambda[0]) : NAN;
    out->volume_density_aabb = volume / (box[0] * box[1] * box[2]);
    out->area_density_aabb =
        area / (2.0 * (box[0] * box[1] + box[0] * box[2] + box[1] * box[2]));
    out->volume_density_aee = c > 0.0 ? 3.0 * volume / (4.0 * PI * a * b * c) : NAN;
    out->area_density_aee = b > 0.0 ? area / ellipsoid_area(a, b, c) : NAN;
    out->volume_density_convex_hull = volume / hull_volume;
    out->area_density_convex_hull = area / hull_area;
    out->integrated_intensity = volume * mean_value;
    return 0;
}
