#ifndef RADC_DIRECTIONS_H
#define RADC_DIRECTIONS_H

/* The 13 unique 3D directions at Chebyshev distance 1, as (x, y, z) steps. */
static const int radc_directions[13][3] = {
    {0, 0, 1}, {0, 1, 0}, {1, 0, 0}, {0, 1, 1}, {0, 1, -1}, {1, 0, 1}, {1, 0, -1},
    {1, 1, 0}, {1, -1, 0}, {1, 1, 1}, {1, 1, -1}, {1, -1, 1}, {1, -1, -1}
};

/* Indices of the 4 in-plane directions (z step 0) in the table above. */
static const int radc_plane_directions[4] = {1, 2, 7, 8};

#endif
