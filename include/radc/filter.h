#ifndef RADC_FILTER_H
#define RADC_FILTER_H

#include "radc/image.h"

/* Values assumed beyond the image border (IBSI 2, GBYQ). */
typedef enum {
    RADC_PAD_ZERO,     /* Z3VE */
    RADC_PAD_NEAREST,  /* SIJG: the border voxel repeated */
    RADC_PAD_PERIODIC, /* Z7YO: the image repeated */
    RADC_PAD_MIRROR    /* ZDTV: reflected, the border voxel included */
} radc_padding;

/*
 * Mean filter (S60F) over 'support' voxels per axis, odd; in the x-y plane only if
 * 'in_plane'. 'out' gets the size, spacing and geometry of 'in' and is freed by the
 * caller with radc_image_free.
 */
int radc_filter_mean(const radc_image *in, int support, int in_plane,
                     radc_padding padding, radc_image *out, char *err, size_t errlen);

#endif
