#!/usr/bin/env python3
"""Check that python/radc.py gives what the radc program writes.

usage: test_python.py <radc program> <shared library> <digital phantom folder>

Exit status 77 (skipped) without NumPy, 1 on any difference.
"""
import gzip
import os
import struct
import subprocess
import sys

try:
    import numpy as np
except ImportError:
    print("NumPy is not installed: skipped")
    sys.exit(77)


def read_nifti(path):
    """Enough of NIfTI-1 for the phantom: little-endian, int16 or uint8, no scaling."""
    with gzip.open(path, "rb") as f:
        data = f.read()
    shape = struct.unpack_from("<3h", data, 42)
    datatype = struct.unpack_from("<h", data, 70)[0]
    spacing = struct.unpack_from("<3f", data, 80)
    offset = int(struct.unpack_from("<f", data, 108)[0])
    kind = {2: np.uint8, 4: np.int16}[datatype]
    voxels = np.frombuffer(data, kind, int(np.prod(shape)), offset)
    return voxels.reshape(shape, order="F"), spacing


def text(value):
    return "nan" if value != value else "%.10g" % value


def main():
    program, library, folder = sys.argv[1:4]
    os.environ["RADC_LIBRARY"] = library
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.join(here, "..", "python"))
    import radc

    paths = [os.path.join(folder, "image", "phantom.nii.gz"),
             os.path.join(folder, "mask", "mask.nii.gz")]
    (image, spacing), (mask, _) = map(read_nifti, paths)
    original = image.copy(), mask.copy()
    failed = []

    cases = [
        {},
        {"bin_size": 1.0, "bin_min_roi": True},
        {"bin_number": 6},
        {"bin_size": 1.0, "bin_min": -500.0, "family": "glrlm_3d_merged"},
        # Treats z differently from x and y, so a wrong axis order would show.
        {"interpolate_2d": 1.5, "interpolation": "cubic-spline", "bin_number": 4},
        {"round_intensities": True, "interpolate_3d": 1.0, "interpolation": "linear",
         "reseg_min": 2.0, "reseg_sigma": 2.0, "bin_number": 4},
        {"bin_number": 6, "max_levels": 5},
        {"family": "morphology", "max_pair_voxels": 10},
    ]
    for settings in cases:
        options = []
        for name, value in settings.items():
            options.append("--" + name.replace("_", "-"))
            if value is not True:
                options.append(str(value))
        run = subprocess.run([program, *paths, *options], capture_output=True, text=True)
        result = radc.compute(image, mask, spacing, **settings)
        expected = [line.split(",") for line in run.stdout.splitlines()[1:]]
        got = [[f.family, f.name, f.code, text(f.value)] for f in result.features]
        label = " ".join(options) or "no options"
        if not expected or got != expected:
            failed.append(label + ": features differ")
        if result.notes != run.stderr.splitlines():
            failed.append(label + ": notes differ")
        if result.partial != (run.returncode == 3) or run.returncode not in (0, 3):
            failed.append(label + ": partial state differs")

    if not (np.array_equal(image, original[0]) and np.array_equal(mask, original[1])):
        failed.append("an input array was changed")

    # Voxels around the ROI, whatever they hold, change nothing (the pipeline crops).
    pad = ((7, 2), (0, 5), (3, 4))
    junk = np.random.default_rng(1).integers(-500, 500, np.pad(image, pad).shape)
    inner = tuple(slice(low, low + n) for (low, _), n in zip(pad, image.shape))
    junk[inner] = image
    for settings in ({"bin_number": 6}, {"bin_size": 1.0, "bin_min_roi": True,
                                         "reseg_max": 4.0, "reseg_sigma": 3.0}):
        plain = radc.compute(image, mask, spacing, **settings)
        padded = radc.compute(junk, np.pad(mask, pad), spacing, **settings)
        def inside(result):
            return [text(f.value) for f in result.features if f.family != "local_intensity"]
        if inside(padded) != inside(plain) or padded.notes != plain.notes:
            failed.append("padding changes the result: %r" % settings)

    merged = radc.compute(image, mask, spacing, bin_number=6, family="glcm_3d_merged/IAZD")
    if not (merged.features[0].family == "glcm_3d_merged/IAZD"
            and merged.value("glcm_3d_merged", "ACUI")
            == merged.value("glcm_3d_merged/IAZD", "ACUI")):
        failed.append("aggregation code in family")

    result = radc.compute(image, mask, spacing, family="intensity_statistics")
    if abs(result.value("intensity_statistics", "Q4LE") - 2.15) > 0.005:
        failed.append("Result.value")

    for settings in ({"bin_size": 1.0}, {"bin_number": 0}, {"family": "shape"},
                     {"interpolate_3d": 1.0}, {"interpolation": "nearest"},
                     {"reseg_min": 100.0}, {"bin_size": float("nan"), "bin_min": 0.0}):
        try:
            radc.compute(image, mask, spacing, **settings)
            failed.append("accepted %r" % settings)
        except radc.RadcError as error:
            if not str(error):
                failed.append("no message for %r" % settings)
    for bad in (mask[:-1], mask[:, :, 0]):
        try:
            radc.compute(image, bad, spacing)
            failed.append("accepted a mask of shape %s" % (bad.shape,))
        except radc.RadcError:
            pass

    for line in failed:
        print("FAIL:", line)
    print("%d setting cases, %d failed checks" % (len(cases), len(failed)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
