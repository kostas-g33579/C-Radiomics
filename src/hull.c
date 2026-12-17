/*
 * Incremental convex hull. Each new point outside the hull replaces the faces it
 * can see with a cone to the horizon edges. A point in the plane of a face does not
 * see it, so coplanar points need no tolerance and give no degenerate triangle.
 */
#include "hull.h"

#include <math.h>
#include <stdlib.h>

typedef struct {
    size_t v[3];
    size_t adj[3];       /* face across the edge v[i] -> v[(i + 1) % 3] */
    int64_t normal[3], d; /* outward: a point is seen if normal . p > d */
    int alive, seen;
} face;

static void cross(const int32_t *a, const int32_t *b, const int32_t *c, int64_t n[3])
{
    int64_t u[3], v[3];
    for (int k = 0; k < 3; k++) {
        u[k] = (int64_t)b[k] - a[k];
        v[k] = (int64_t)c[k] - a[k];
    }
    n[0] = u[1] * v[2] - u[2] * v[1];
    n[1] = u[2] * v[0] - u[0] * v[2];
    n[2] = u[0] * v[1] - u[1] * v[0];
}

static int64_t dot(const int64_t n[3], const int32_t *p)
{
    return n[0] * p[0] + n[1] * p[1] + n[2] * p[2];
}

static void set_face(face *f, const int32_t (*p)[3], size_t a, size_t b, size_t c)
{
    f->v[0] = a;
    f->v[1] = b;
    f->v[2] = c;
    cross(p[a], p[b], p[c], f->normal);
    f->d = dot(f->normal, p[a]);
    f->alive = 1;
    f->seen = 0;
}

/* Index of the edge a -> b in f. */
static int edge_of(const face *f, size_t a, size_t b)
{
    for (int i = 0; i < 3; i++)
        if (f->v[i] == a && f->v[(i + 1) % 3] == b)
            return i;
    return -1;
}

/* Four points that span a volume, as indices into p. */
static int first_tetrahedron(const int32_t (*p)[3], size_t n, size_t q[4])
{
    int64_t normal[3];
    size_t i = 1;
    q[0] = 0;
    while (i < n && p[i][0] == p[0][0] && p[i][1] == p[0][1] && p[i][2] == p[0][2])
        i++;
    if (i >= n)
        return -1;
    q[1] = i;
    for (i = 1; i < n; i++) {
        cross(p[q[0]], p[q[1]], p[i], normal);
        if (normal[0] || normal[1] || normal[2])
            break;
    }
    if (i >= n)
        return -1;
    q[2] = i;
    int64_t d = dot(normal, p[q[0]]);
    for (i = 1; i < n; i++)
        if (dot(normal, p[i]) != d)
            break;
    if (i >= n)
        return -1;
    q[3] = i;
    if (dot(normal, p[i]) > d) { /* make the fourth point lie below the first face */
        size_t t = q[1];
        q[1] = q[2];
        q[2] = t;
    }
    return 0;
}

int radc_hull(const int32_t (*p)[3], size_t n, size_t (**faces)[3], size_t *n_faces)
{
    *faces = NULL;
    *n_faces = 0;
    size_t q[4];
    if (n > SIZE_MAX / (4 * sizeof(face)))
        return -1;
    if (n < 4 || first_tetrahedron(p, n, q) != 0)
        return 1;

    size_t capacity = 4 * n + 16;
    face *f = malloc(capacity * sizeof *f);
    size_t *unused = malloc(capacity * sizeof *unused); /* slots of removed faces */
    size_t *seen = malloc(capacity * sizeof *seen);
    size_t *born = malloc(capacity * sizeof *born);
    size_t *starting = malloc(n * sizeof *starting); /* new face by first vertex */
    int status = -1;
    if (!f || !unused || !seen || !born || !starting)
        goto done;

    static const int corners[4][3] = {{0, 1, 2}, {0, 3, 1}, {1, 3, 2}, {2, 3, 0}};
    for (int i = 0; i < 4; i++)
        set_face(&f[i], p, q[corners[i][0]], q[corners[i][1]], q[corners[i][2]]);
    for (int i = 0; i < 4; i++)
        for (int e = 0; e < 3; e++)
            for (int j = 0; j < 4; j++)
                if (j != i && edge_of(&f[j], f[i].v[(e + 1) % 3], f[i].v[e]) >= 0)
                    f[i].adj[e] = (size_t)j;
    size_t used = 4, n_unused = 0;

    for (size_t point = 0; point < n; point++) {
        size_t n_seen = 0, n_born = 0;
        for (size_t i = 0; i < used; i++)
            if (f[i].alive && dot(f[i].normal, p[point]) > f[i].d) {
                f[i].seen = 1;
                seen[n_seen++] = i;
            }
        for (size_t k = 0; k < n_seen; k++) {
            size_t old = seen[k];
            for (int e = 0; e < 3; e++) {
                size_t outer = f[old].adj[e];
                if (f[outer].seen)
                    continue;
                size_t a = f[old].v[e], b = f[old].v[(e + 1) % 3];
                if (n_unused == 0 && used >= capacity)
                    goto done;
                size_t id = n_unused ? unused[--n_unused] : used++;
                set_face(&f[id], p, a, b, point);
                f[id].adj[0] = outer;
                f[outer].adj[edge_of(&f[outer], b, a)] = id;
                starting[a] = id;
                born[n_born++] = id;
            }
        }
        for (size_t k = 0; k < n_born; k++) {
            size_t id = born[k], next = starting[f[id].v[1]];
            f[id].adj[1] = next;
            f[next].adj[2] = id;
        }
        for (size_t k = 0; k < n_seen; k++) {
            f[seen[k]].alive = 0;
            f[seen[k]].seen = 0;
            unused[n_unused++] = seen[k];
        }
    }

    size_t alive = 0;
    for (size_t i = 0; i < used; i++)
        alive += (size_t)f[i].alive;
    size_t (*out)[3] = malloc(alive * sizeof *out);
    if (!out)
        goto done;
    for (size_t i = 0, k = 0; i < used; i++)
        if (f[i].alive) {
            for (int c = 0; c < 3; c++)
                out[k][c] = f[i].v[c];
            k++;
        }
    *faces = out;
    *n_faces = alive;
    status = 0;
done:
    free(f);
    free(unused);
    free(seen);
    free(born);
    free(starting);
    return status;
}

int radc_hull_measure(const int32_t (*p)[3], size_t n, const double scale[3],
                      double *area, double *volume, double *diameter)
{
    size_t (*faces)[3] = NULL;
    size_t n_faces = 0;
    *area = *volume = *diameter = NAN;
    int status = radc_hull(p, n, &faces, &n_faces);
    if (status != 0)
        return status;
    unsigned char *on_hull = calloc(n, 1);
    size_t *corner = malloc(n * sizeof *corner);
    if (!on_hull || !corner) {
        free(faces);
        free(on_hull);
        free(corner);
        return -1;
    }

    double sum_area = 0.0, sum_volume = 0.0;
    size_t n_corners = 0;
    for (size_t f = 0; f < n_faces; f++) {
        double q[3][3];
        for (int i = 0; i < 3; i++) {
            size_t id = faces[f][i];
            /* Relative to the first point, which limits cancellation. */
            for (int k = 0; k < 3; k++)
                q[i][k] = (double)(p[id][k] - p[0][k]) * scale[k];
            if (!on_hull[id]) {
                on_hull[id] = 1;
                corner[n_corners++] = id;
            }
        }
        double u[3], w[3];
        for (int k = 0; k < 3; k++) {
            u[k] = q[1][k] - q[0][k];
            w[k] = q[2][k] - q[0][k];
        }
        double nx = u[1] * w[2] - u[2] * w[1];
        double ny = u[2] * w[0] - u[0] * w[2];
        double nz = u[0] * w[1] - u[1] * w[0];
        sum_area += 0.5 * sqrt(nx * nx + ny * ny + nz * nz);
        sum_volume += q[0][0] * nx + q[0][1] * ny + q[0][2] * nz;
    }
    *area = sum_area;
    *volume = fabs(sum_volume) / 6.0;

    /* The two most distant points are corners of the hull. */
    double longest = 0.0;
    for (size_t i = 0; i < n_corners; i++)
        for (size_t j = i + 1; j < n_corners; j++) {
            double sum = 0.0;
            for (int k = 0; k < 3; k++) {
                double d = (double)(p[corner[i]][k] - p[corner[j]][k]) * scale[k];
                sum += d * d;
            }
            longest = fmax(longest, sqrt(sum));
        }
    *diameter = longest;

    free(faces);
    free(on_hull);
    free(corner);
    return 0;
}
