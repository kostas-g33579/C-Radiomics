#ifndef RADC_PADDING_H
#define RADC_PADDING_H

#include "radc/filter.h"

/* The index inside 0 .. n-1 that position i stands for, or -1 for a zero. */
static inline long radc_pad_index(long i, long n, radc_padding padding)
{
    if (i >= 0 && i < n)
        return i;
    switch (padding) {
    case RADC_PAD_NEAREST:
        return i < 0 ? 0 : n - 1;
    case RADC_PAD_PERIODIC:
        return ((i % n) + n) % n;
    case RADC_PAD_MIRROR: {
        long period = 2 * n, k = ((i % period) + period) % period;
        return k < n ? k : period - 1 - k;
    }
    default:
        return -1;
    }
}

#endif
