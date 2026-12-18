#!/usr/bin/env python3
"""Gabor through the FFT against direct convolution, on the IBSI 2 digital phantoms.

usage: test_gabor.py <radc shared library> <data folder> [--maps]

Every phantom and boundary mode, on a few central slices (2D) and a central cube
(3D), so that the direct convolution stays quick. With --maps, the direct
convolution of the whole phantoms is also compared with the reference response
maps 4.a.1 to 4.b.2 (about a minute and a half). Exit status 77 (skipped) without
NumPy or the data, 1 on any difference.
"""
import ctypes
import os
import sys
import time

try:
    import numpy as np
except ImportError:
    print("NumPy is not installed: skipped")
    sys.exit(77)

from compare_response import read_nifti

PHANTOMS = ["checkerboard", "empty", "impulse", "noise", "orientation", "pattern_1",
            "pattern_2", "pattern_3", "sphere"]
BOUNDARIES = ["zero", "nearest", "periodic", "mirror"]
# test -> phantom, sigma, lambda, gamma, theta, orientations, dims, boundary
MAPS = {"4.a.1": ("impulse", 10, 4, 0.5, np.pi / 3, 0, "2d", "zero"),
        "4.a.2": ("impulse", 10, 4, 0.5, 0, 8, "3d", "zero"),
        "4.b.1": ("sphere", 20, 8, 2.5, 5 * np.pi / 4, 0, "2d", "mirror"),
        "4.b.2": ("sphere", 20, 8, 2.5, 0, 16, "3d", "mirror")}


def load_library(path):
    library = ctypes.CDLL(path)
    array = np.ctypeslib.ndpointer(np.float64, flags="F_CONTIGUOUS")
    size, double, integer, text = (ctypes.c_size_t, ctypes.c_double, ctypes.c_int,
                                   ctypes.c_char_p)
    library.radc_gabor_response.argtypes = [
        array, size, size, size, double, double, double, double, double, double, double,
        integer, text, text, text, integer, array, text, size]
    return library


def respond(library, image, sigma, lam, gamma, theta, orientations, dims, boundary, direct):
    image = np.asfortranarray(image, dtype=np.float64)
    out = np.zeros(image.shape, order="F")
    error = ctypes.create_string_buffer(256)
    # The phantoms have 2 mm voxels.
    status = library.radc_gabor_response(
        image, *image.shape, 2.0, 2.0, 2.0, sigma, lam, gamma, theta, orientations,
        b"average" if orientations else None, dims.encode(), boundary.encode(), direct,
        out, error, len(error))
    if status != 0:
        sys.exit(error.value.decode())
    return out


def main():
    library, data = load_library(sys.argv[1]), sys.argv[2]
    folder = os.path.join(data, "ibsi_2_digital_phantom")
    if not os.path.isdir(folder):
        print("the IBSI 2 phantoms are not downloaded: skipped")
        return 77
    images = {name: read_nifti(os.path.join(folder, name, "image", name + ".nii.gz"))
              for name in PHANTOMS}
    failed = 0

    worst = 0.0
    for name, image in images.items():
        nx, ny, nz = image.shape
        parts = {"2d": image[:, :, nz // 2 - 1:nz // 2 + 2],
                 "3d": image[nx // 2 - 9:nx // 2 + 9, ny // 2 - 8:ny // 2 + 8,
                             nz // 2 - 7:nz // 2 + 7]}
        for boundary in BOUNDARIES:
            for dims, part in parts.items():
                for theta, orientations in ((1.1, 0), (0.0, 8)):
                    args = (part, 6, 5, 0.5, theta, orientations, dims, boundary)
                    direct = respond(library, *args, 1)
                    fft = respond(library, *args, 0)
                    # Rounding scales with the input, also where the response is small.
                    scale = max(np.abs(direct).max(), np.abs(part).max(), 1.0)
                    worst = max(worst, np.abs(fft - direct).max() / scale)
    ok = worst <= 1e-11
    failed += not ok
    print("direct against FFT, %d phantoms x %d boundaries x 2D, 3D x one, 8 orientations: "
          "largest relative difference %.1e %s"
          % (len(PHANTOMS), len(BOUNDARIES), worst, "PASS" if ok else "FAIL"))

    if "--maps" in sys.argv:
        for test, (name, *settings) in MAPS.items():
            reference = read_nifti(os.path.join(
                data, "ibsi_2_reference", "response_maps",
                test.replace(".", "_") + "-ValidCRM.nii"))
            limit = 0.01 * (reference.max() - reference.min())
            results = {}
            for label, direct in (("direct", 1), ("FFT", 0)):
                start = time.perf_counter()
                results[label] = respond(library, images[name], *settings, direct)
                seconds = time.perf_counter() - start
                largest = np.abs(results[label] - reference).max()
                ok = largest <= limit
                failed += not ok
                print("%s %-6s %7.2f s, largest difference %.3g, allowed %.3g: %s"
                      % (test, label, seconds, largest, limit, "PASS" if ok else "FAIL"))
            print("%s direct against FFT: %.1e"
                  % (test, np.abs(results["direct"] - results["FFT"]).max()))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
