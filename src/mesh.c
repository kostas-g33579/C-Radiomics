/* IBSI reference manual, mesh-based representation (WRJH). */
#include "mesh.h"
#include "marching_cubes_tables.h"

#include <math.h>
#include <stdlib.h>

/* Mask value at (x, y, z); unsigned wrap makes index -1 fail the bound test. */
static int inside(const double *mask, const size_t dim[3], size_t x, size_t y, size_t z)
{
    return x < dim[0] && y < dim[1] && z < dim[2] &&
           mask[(z * dim[1] + y) * dim[0] + x] > 0.5;
}

void radc_mesh_area_volume(const double *mask, const size_t dim[3],
                           const double spacing[3], double *area, double *volume)
{
    const double step[3] = {spacing[2], spacing[1], spacing[0]}; /* z, y, x */
    double sum_area = 0.0, sum_volume = 0.0;

    /* Cube corners run from -1 to the size, which includes the zero padding. */
    for (size_t cz = 0; cz <= dim[2]; cz++)
        for (size_t cy = 0; cy <= dim[1]; cy++)
            for (size_t cx = 0; cx <= dim[0]; cx++) {
                unsigned cube = 0;
                for (int k = 0; k < 8; k++)
                    if (inside(mask, dim, cx - 1 + (size_t)gridAngles[k][2],
                               cy - 1 + (size_t)gridAngles[k][1],
                               cz - 1 + (size_t)gridAngles[k][0]))
                        cube |= 1u << k;
                double sign = 1.0;
                if (cube & 0x80) {
                    cube ^= 0xff;
                    sign = -1.0;
                }
                const double origin[3] = {(double)cz - 1, (double)cy - 1, (double)cx - 1};
                for (const int *t = triTable[cube]; t < triTable[cube] + 15 && *t >= 0; t += 3) {
                    double a[3], b[3], c[3];
                    for (int d = 0; d < 3; d++) {
                        a[d] = (origin[d] + vertList[t[0]][d]) * step[d];
                        b[d] = (origin[d] + vertList[t[1]][d]) * step[d];
                        c[d] = (origin[d] + vertList[t[2]][d]) * step[d];
                    }
                    /* Signed tetrahedron with the origin (RNU0). */
                    sum_volume += sign * ((a[1] * b[2] - b[1] * a[2]) * c[0] +
                                          (a[2] * b[0] - b[2] * a[0]) * c[1] +
                                          (a[0] * b[1] - b[0] * a[1]) * c[2]);
                    double u[3], v[3];
                    for (int d = 0; d < 3; d++) {
                        u[d] = a[d] - c[d];
                        v[d] = b[d] - c[d];
                    }
                    double n0 = u[1] * v[2] - v[1] * u[2];
                    double n1 = u[2] * v[0] - v[2] * u[0];
                    double n2 = u[0] * v[1] - v[0] * u[1];
                    sum_area += 0.5 * sqrt(n0 * n0 + n1 * n1 + n2 * n2);
                }
            }

    *area = sum_area;
    *volume = fabs(sum_volume) / 6.0;
}

int radc_mesh_vertices(const double *mask, const size_t dim[3],
                       int32_t (**vertices)[3], size_t *n)
{
    size_t capacity = 64, count = 0;
    int32_t (*out)[3] = malloc(capacity * sizeof *out);
    if (!out)
        return -1;

    for (size_t z = 0; z < dim[2]; z++)
        for (size_t y = 0; y < dim[1]; y++)
            for (size_t x = 0; x < dim[0]; x++) {
                if (!inside(mask, dim, x, y, z))
                    continue;
                for (int side = 0; side < 6; side++) {
                    int step[3] = {0, 0, 0};
                    step[side / 2] = side % 2 ? 1 : -1;
                    if (inside(mask, dim, x + (size_t)step[0], y + (size_t)step[1],
                               z + (size_t)step[2]))
                        continue;
                    if (count == capacity) {
                        capacity *= 2;
                        int32_t (*grown)[3] = realloc(out, capacity * sizeof *out);
                        if (!grown) {
                            free(out);
                            return -1;
                        }
                        out = grown;
                    }
                    out[count][0] = 2 * (int32_t)x + step[0];
                    out[count][1] = 2 * (int32_t)y + step[1];
                    out[count][2] = 2 * (int32_t)z + step[2];
                    count++;
                }
            }
    *vertices = out;
    *n = count;
    return 0;
}
