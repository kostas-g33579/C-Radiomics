#!/usr/bin/env python3
"""IBSI 2 phase 1: compare filtered digital phantoms with the reference response maps.

usage: compare_response.py <radc program> <data folder> <filter>

A test passes if every voxel differs from the reference map by at most 1% of that
map's intensity range (IBSI 2 manual, section 7.1). Exit status 77 (skipped)
without NumPy, 1 on any failure.
"""
import gzip
import os
import struct
import subprocess
import sys
import tempfile

try:
    import numpy as np
except ImportError:
    print("NumPy is not installed: skipped")
    sys.exit(77)


def mean(padding, dims="3d"):
    return ["--filter", "mean", "--mean-support", "15", "--filter-dims", dims,
            "--boundary", padding]


def log(sigma, padding, dims="3d"):
    return ["--filter", "log", "--log-sigma", str(sigma), "--log-cutoff", "4",
            "--filter-dims", dims, "--boundary", padding]


def wavelet(family, subband, level, padding, pooled=False):
    return (["--filter", "wavelet", "--wavelet-family", family, "--wavelet-subband", subband,
             "--wavelet-level", str(level), "--filter-dims", "3d", "--boundary", padding]
            + (["--rotation-invariant", "--pooling", "average"] if pooled else []))


def laws(kernels, padding, dims="3d", pooled=False, energy=None):
    return (["--filter", "laws", "--laws-kernels", kernels, "--filter-dims", dims,
             "--boundary", padding]
            + (["--rotation-invariant", "--pooling", "max"] if pooled else [])
            + (["--laws-energy", str(energy)] if energy is not None else []))


def gabor(sigma, lam, gamma, padding, dims="2d", theta=None, step=None):
    return (["--filter", "gabor", "--gabor-sigma", str(sigma), "--gabor-lambda", str(lam),
             "--gabor-gamma", str(gamma), "--filter-dims", dims, "--boundary", padding]
            + (["--gabor-theta", theta] if theta else
               ["--rotation-invariant", "--gabor-theta-step", step, "--pooling", "average"]))


def simoncelli(level):
    return ["--filter", "simoncelli", "--simoncelli-level", str(level), "--filter-dims", "3d",
            "--boundary", "periodic"]


def riesz(order, padding, *base):
    return ["--filter", *base, "--riesz-order", order, "--filter-dims", "3d",
            "--boundary", padding]


RIESZ_LOG = ("log", "--log-sigma", "3", "--log-cutoff", "4")
RIESZ_SIMONCELLI = ("simoncelli", "--simoncelli-level", "1")


# filter -> (test id of the IBSI 2 manual, digital phantom, radc options)
TESTS = {
    "mean": [("1.a.1", "checkerboard", mean("zero")),
             ("1.a.2", "checkerboard", mean("nearest")),
             ("1.a.3", "checkerboard", mean("periodic")),
             ("1.a.4", "checkerboard", mean("mirror")),
             ("1.b.1", "impulse", mean("zero", "2d"))],
    "log": [("2.a", "impulse", log(3.0, "zero")),
            ("2.b", "checkerboard", log(5.0, "mirror")),
            ("2.c", "checkerboard", log(5.0, "mirror", "2d"))],
    "laws": [("3.a.1", "impulse", laws("E5L5S5", "zero", "3d")),
             ("3.a.2", "impulse", laws("E5L5S5", "zero", "3d", pooled=True)),
             ("3.a.3", "impulse", laws("E5L5S5", "zero", "3d", pooled=True, energy=7)),
             ("3.b.1", "checkerboard", laws("E3W5R5", "mirror", "3d")),
             ("3.b.2", "checkerboard", laws("E3W5R5", "mirror", "3d", pooled=True)),
             ("3.b.3", "checkerboard", laws("E3W5R5", "mirror", "3d", pooled=True, energy=7)),
             ("3.c.1", "checkerboard", laws("L5S5", "mirror", "2d")),
             ("3.c.2", "checkerboard", laws("L5S5", "mirror", "2d", pooled=True)),
             ("3.c.3", "checkerboard", laws("L5S5", "mirror", "2d", pooled=True, energy=7))],
    "gabor": [("4.a.1", "impulse", gabor(10, 4, 0.5, "zero", theta="pi/3")),
              ("4.a.2", "impulse", gabor(10, 4, 0.5, "zero", "3d", step="pi/4")),
              ("4.b.1", "sphere", gabor(20, 8, 2.5, "mirror", theta="5pi/4")),
              ("4.b.2", "sphere", gabor(20, 8, 2.5, "mirror", "3d", step="pi/8"))],
    "simoncelli": [("8.a.%d" % level, "checkerboard", simoncelli(level))
                   for level in (1, 2, 3)],
    "riesz": [("9.a", "impulse", riesz("1,0,0", "zero", *RIESZ_LOG)),
              ("9.b.1", "sphere", riesz("0,2,0", "zero", *RIESZ_LOG)),
              ("10.b.1", "pattern_1", riesz("0,2,0", "nearest", *RIESZ_SIMONCELLI))],
    "wavelet": [("5.a.1", "impulse", wavelet("db2", "LHL", 1, "zero")),
                ("5.a.2", "impulse", wavelet("db2", "LHL", 1, "zero", True)),
                ("6.a.1", "sphere", wavelet("coif1", "HHL", 1, "periodic")),
                ("6.a.2", "sphere", wavelet("coif1", "HHL", 1, "periodic", True)),
                ("7.a.1", "checkerboard", wavelet("haar", "LLL", 2, "mirror", True)),
                ("7.a.2", "checkerboard", wavelet("haar", "HHH", 2, "mirror", True))],
}


def read_nifti(path):
    """Enough of NIfTI-1 for these files: little-endian, 3D."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rb") as f:
        data = f.read()
    shape = struct.unpack_from("<3h", data, 42)
    kind = {2: "<u1", 4: "<i2", 8: "<i4", 16: "<f4", 64: "<f8", 256: "<i1", 512: "<u2"}
    dtype = np.dtype(kind[struct.unpack_from("<h", data, 70)[0]])
    offset = int(struct.unpack_from("<f", data, 108)[0])
    slope, inter = struct.unpack_from("<2f", data, 112)
    values = np.frombuffer(data, dtype, int(np.prod(shape)), offset).astype(np.float64)
    if slope != 0 and np.isfinite(slope):
        values = slope * values + inter
    return values.reshape(shape, order="F")


def main():
    program, data, name = sys.argv[1:4]
    phantoms = os.path.join(data, "ibsi_2_digital_phantom")
    failed = 0
    for test, phantom, options in TESTS[name]:
        reference = read_nifti(os.path.join(
            data, "ibsi_2_reference", "response_maps",
            test.replace(".", "_") + "-ValidCRM.nii"))
        with tempfile.TemporaryDirectory() as folder:
            out = os.path.join(folder, "response.nii")
            run = subprocess.run(
                [program, os.path.join(phantoms, phantom, "image", phantom + ".nii.gz"),
                 os.path.join(phantoms, phantom, "mask", "mask.nii.gz"),
                 "--family", "intensity_statistics", *options,
                 "--write-response", out, "--response-type", "float64"],
                capture_output=True, text=True)
            if run.returncode != 0:
                print("%s FAIL: %s" % (test, run.stderr.strip()))
                failed += 1
                continue
            response = read_nifti(out)
        limit = 0.01 * (reference.max() - reference.min())
        if response.shape != reference.shape:
            print("%s FAIL: size %s, reference %s" % (test, response.shape, reference.shape))
            failed += 1
            continue
        difference = np.abs(response - reference)
        ok = difference.max() <= limit
        failed += not ok
        print("%s %-13s largest difference %.3g, allowed %.3g, voxels over %d: %s"
              % (test, phantom, difference.max(), limit, (difference > limit).sum(),
                 "PASS" if ok else "FAIL"))
    print("%d of %d passed" % (len(TESTS[name]) - failed, len(TESTS[name])))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
