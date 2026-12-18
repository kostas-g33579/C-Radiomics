#ifndef RADC_SLICES_H
#define RADC_SLICES_H

/*
 * How the zone and neighbourhood families treat the slices (planes of constant z).
 */
typedef enum {
    RADC_VOLUME,          /* 3D (KOBO): neighbours in all directions */
    RADC_SLICES_AVERAGED, /* 2D (8QNN): features per slice, then their mean */
    RADC_SLICES_MERGED    /* 2.5D (62GR): matrices per slice, merged into one */
} radc_slices;

#endif
