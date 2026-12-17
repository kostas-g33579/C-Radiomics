#ifndef RADC_MORPHOLOGY_H
#define RADC_MORPHOLOGY_H

#include "radc/image.h"

/*
 * Morphological features (HCUG) with their IBSI codes. Lengths are in the units of
 * the image spacing (mm for NIfTI in mm), areas and volumes accordingly. A feature
 * is NaN where it is undefined, for example if the ROI is a single plane of voxel
 * centres (a flat ellipsoid) or has fewer than two voxels (Moran, Geary).
 */
typedef struct {
    double volume_mesh;                /* RNU0 */
    double volume_voxel_counting;      /* YEKZ */
    double surface_area;               /* C0JK */
    double surface_to_volume_ratio;    /* 2PR5 */
    double compactness_1;              /* SKGS */
    double compactness_2;              /* BQWJ */
    double spherical_disproportion;    /* KRCK */
    double sphericity;                 /* QCFX */
    double asphericity;                /* 25C7 */
    double centre_of_mass_shift;       /* KLMA */
    double maximum_3d_diameter;        /* L0JK */
    double major_axis_length;          /* TDIC */
    double minor_axis_length;          /* P9VJ */
    double least_axis_length;          /* 7J51 */
    double elongation;                 /* Q3CK */
    double flatness;                   /* N17B */
    double volume_density_aabb;        /* PBX1, axis-aligned bounding box */
    double area_density_aabb;          /* R59B */
    double volume_density_aee;         /* 6BDE, approximate enclosing ellipsoid */
    double area_density_aee;           /* RDD2 */
    double volume_density_convex_hull; /* R3ER */
    double area_density_convex_hull;   /* 7T7F */
    double integrated_intensity;       /* 99N0 */
    double morans_i;                   /* N365 */
    double gearys_c;                   /* NPT7 */
} radc_morphology;

/* Default limit of intensity voxels for Moran's I and Geary's C. */
#define RADC_MAX_PAIR_VOXELS 20000

/*
 * 'morph' is the morphological mask (shape), 'intensity' the intensity mask (which
 * voxels have their values used); a voxel is inside if its value is above 0.5. The
 * two are the same without re-segmentation. Spacing is taken from 'img'.
 *
 * Moran's I and Geary's C are computed exactly over all pairs of intensity voxels,
 * so their time grows with the square of the voxel count. With more than
 * 'max_pair_voxels' of them, these two are NaN and the rest is computed.
 */
int radc_morphology_compute(const radc_image *img, const radc_image *morph,
                            const radc_image *intensity, size_t max_pair_voxels,
                            radc_morphology *out,
                            char *err, size_t errlen);

#endif
