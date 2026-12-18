#ifndef RADC_IVH_H
#define RADC_IVH_H

#include <stddef.h>

/*
 * Intensity-volume histogram features (P88C), with their IBSI codes. A volume
 * fraction is NaN if the intensity range G has one value; an intensity is NaN if no
 * intensity of G is held by a small enough fraction of the voxels.
 */
typedef struct {
    double volume_at_intensity_fraction_10; /* BC2M, V10 */
    double volume_at_intensity_fraction_90; /* BC2M, V90 */
    double intensity_at_volume_fraction_10; /* GBPN, I10 */
    double intensity_at_volume_fraction_90; /* GBPN, I90 */
    double volume_fraction_difference;      /* DDTU, V10 - V90 */
    double intensity_fraction_difference;   /* CNV2, I10 - I90 */
} radc_ivh;

/* The intensity range and step that were used. */
typedef struct {
    double low, high, step;
} radc_ivh_range;

/*
 * Discrete calibrated intensities (for example CT): all values must be integers.
 * 'low' and 'high' are the re-segmentation bounds, NaN for the ROI minimum or
 * maximum. Step 1.
 */
int radc_ivh_discrete(const double *values, size_t n, double low, double high,
                      radc_ivh *out, radc_ivh_range *used, char *err, size_t errlen);

/*
 * Continuous calibrated intensities (for example PET): bins of 'width' from 'low'
 * to 'high' (NaN: ROI minimum, maximum), each value replaced by its bin centre.
 */
int radc_ivh_fbs(const double *values, size_t n, double width, double low, double high,
                 radc_ivh *out, radc_ivh_range *used, char *err, size_t errlen);

/* Arbitrary units (for example MRI): 'bins' bins over the ROI range; G = [1, bins]. */
int radc_ivh_fbn(const double *values, size_t n, int bins, radc_ivh *out,
                 radc_ivh_range *used, char *err, size_t errlen);

#endif
