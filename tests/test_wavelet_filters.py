#!/usr/bin/env python3
"""radc_wavelet_filters against the PyWavelets filter banks, value for value.

usage: test_wavelet_filters.py <radc shared library>

Exit status 77 (skipped) without PyWavelets, 1 on any difference.
"""
import ctypes
import sys

try:
    import pywt
except ImportError:
    print("PyWavelets is not installed: skipped")
    sys.exit(77)


def main():
    library = ctypes.CDLL(sys.argv[1])
    values = ctypes.c_double * 18
    library.radc_wavelet_filters.argtypes = [ctypes.c_char_p, values, values]
    failed = 0
    for family in ("haar", "db2", "db3", "coif1", "coif3"):
        low, high = values(), values()
        length = library.radc_wavelet_filters(family.encode(), low, high)
        bank = pywt.Wavelet(family)
        ok = list(low[:length]) == list(bank.dec_lo) and list(high[:length]) == list(bank.dec_hi)
        failed += not ok
        print("%-6s %2d values %s" % (family, length, "PASS" if ok else "FAIL"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
