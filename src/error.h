#ifndef RADC_ERROR_H
#define RADC_ERROR_H

#include <stdarg.h>
#include <stdio.h>

/* Writes a message into the caller buffer (may be NULL) and returns -1. */
static inline int radc_fail(char *err, size_t errlen, const char *fmt, ...)
{
    if (err && errlen) {
        va_list args;
        va_start(args, fmt);
        vsnprintf(err, errlen, fmt, args);
        va_end(args);
    }
    return -1;
}

#endif
