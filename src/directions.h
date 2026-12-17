#ifndef RADC_DIRECTIONS_H
#define RADC_DIRECTIONS_H

/* The 13 unique 3D directions at Chebyshev distance 1, as (x, y, z) steps. */
static const int radc_directions[13][3] = {
    {0, 0, 1}, {0, 1, 0}, {1, 0, 0}, {0, 1, 1}, {0, 1, -1}, {1, 0, 1}, {1, 0, -1},
    {1, 1, 0}, {1, -1, 0}, {1, 1, 1}, {1, 1, -1}, {1, -1, 1}, {1, -1, -1}
};

#endif
