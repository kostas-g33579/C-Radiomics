#ifndef RADC_DISCRETISE_H
#define RADC_DISCRETISE_H

#include <stddef.h>

/* Largest number of grey levels accepted. */
#define RADC_MAX_LEVELS (1 << 24)

/*
 * Both functions write n grey levels (1 is the lowest bin) into 'levels' and the
 * number of bins N_g into '*ng'.
 */

/* Fixed bin number (K15C): 'bins' bins between the minimum and maximum. */
int radc_discretise_fbn(const double *values, size_t n, int bins,
                        int *levels, int *ng, char *err, size_t errlen);

/*
 * Fixed bin size (Q3RU): bins of 'width' starting at 'minimum', or at the lowest
 * value if 'minimum' is NaN. No value may lie below 'minimum'.
 */
int radc_discretise_fbs(const double *values, size_t n, double width, double minimum,
                        int *levels, int *ng, char *err, size_t errlen);

#endif
