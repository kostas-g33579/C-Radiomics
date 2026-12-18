#!/usr/bin/env python3
"""radc_fft3 against NumPy on random 3D arrays, forward and inverse.

usage: test_fft.py <radc shared library>

Exit status 77 (skipped) without NumPy, 1 on any difference.
"""
import ctypes
import sys

try:
    import numpy as np
except ImportError:
    print("NumPy is not installed: skipped")
    sys.exit(77)

# Powers of two, other composites, primes (including large ones) and length 1.
SIZES = [(1, 1, 1), (8, 8, 8), (64, 64, 64), (5, 7, 3), (12, 1, 9), (30, 45, 4),
         (17, 31, 13), (97, 4, 2), (101, 103, 1), (2, 2, 509)]


def main():
    library = ctypes.CDLL(sys.argv[1])
    array = np.ctypeslib.ndpointer(np.complex128, flags="F_CONTIGUOUS,WRITEABLE")
    size = ctypes.c_size_t
    library.radc_fft3.argtypes = [array, size, size, size, ctypes.c_int,
                                  ctypes.c_char_p, size]
    rng = np.random.default_rng(3)
    failed = 0
    for shape in SIZES:
        values = np.asfortranarray(rng.standard_normal(shape) + 1j * rng.standard_normal(shape))
        for inverse, reference in ((0, np.fft.fftn), (1, np.fft.ifftn)):
            got = values.copy(order="F")
            error = ctypes.create_string_buffer(256)
            status = library.radc_fft3(got, *shape, inverse, error, len(error))
            expected = reference(values)
            largest = np.abs(expected).max()
            difference = np.abs(got - expected).max()
            ok = status == 0 and difference <= 1e-12 * largest
            failed += not ok
            print("%-15s %-8s relative difference %.1e %s"
                  % (shape, "inverse" if inverse else "forward", difference / largest,
                     "PASS" if ok else "FAIL"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
