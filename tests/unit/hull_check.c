/*
 * Test program for tests/compare_hull.py.
 *   hull_check points       reads "x y z" integer lines from stdin and prints
 *                           "volume area" of their convex hull, or "nan nan".
 *   hull_check mesh <mask>  prints the mesh vertices of a mask, one "x y z" per
 *                           line in half-voxel units, then "spacing sx sy sz".
 */
#include "hull.h"
#include "mesh.h"
#include "radc/image.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int points(void)
{
    size_t n = 0, capacity = 1024;
    int32_t (*p)[3] = malloc(capacity * sizeof *p);
    long x, y, z;
    while (p && scanf("%ld %ld %ld", &x, &y, &z) == 3) {
        if (n == capacity) {
            capacity *= 2;
            int32_t (*grown)[3] = realloc(p, capacity * sizeof *p);
            if (!grown)
                free(p);
            p = grown;
            if (!p)
                break;
        }
        p[n][0] = (int32_t)x;
        p[n][1] = (int32_t)y;
        p[n][2] = (int32_t)z;
        n++;
    }
    if (!p)
        return 1;

    const double unit[3] = {1, 1, 1};
    double area, volume, diameter;
    int status = radc_hull_measure((const int32_t (*)[3])p, n, unit, &area, &volume,
                                   &diameter);
    free(p);
    if (status < 0)
        return 1;
    if (status == 1) {
        fprintf(stderr, "hull_check: %zu degenerate points (fewer than 4, collinear or "
                        "coplanar): volume and area are nan\n", n);
        puts("nan nan");
    } else {
        printf("%.17g %.17g\n", volume, area);
    }
    return 0;
}

static int mesh(const char *path)
{
    radc_image mask;
    char err[256] = "";
    if (radc_image_read(path, &mask, err, sizeof err) != 0) {
        fprintf(stderr, "hull_check: %s\n", err);
        return 1;
    }
    const size_t dim[3] = {mask.nx, mask.ny, mask.nz};
    int32_t (*v)[3] = NULL;
    size_t n = 0;
    int status = radc_mesh_vertices(mask.data, dim, &v, &n);
    if (status == 0) {
        for (size_t i = 0; i < n; i++)
            printf("%d %d %d\n", (int)v[i][0], (int)v[i][1], (int)v[i][2]);
        printf("spacing %.17g %.17g %.17g\n", mask.spacing[0], mask.spacing[1],
               mask.spacing[2]);
    }
    free(v);
    radc_image_free(&mask);
    return status == 0 ? 0 : 1;
}

int main(int argc, char **argv)
{
    if (argc == 2 && strcmp(argv[1], "points") == 0)
        return points();
    if (argc == 3 && strcmp(argv[1], "mesh") == 0)
        return mesh(argv[2]);
    fputs("usage: hull_check points | hull_check mesh <mask>\n", stderr);
    return 2;
}
