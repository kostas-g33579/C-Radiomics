#!/usr/bin/env python3
"""Read what radc writes with nibabel and compare data and geometry.

usage: test_nifti_roundtrip.py <radc program>

A mean filter of support 1 leaves every value as it is, so the response must equal
the input. Exit status 77 (skipped) without nibabel, 1 on any difference.
"""
import os
import subprocess
import sys
import tempfile

try:
    import nibabel as nib
    import numpy as np
except ImportError:
    print("nibabel is not installed: skipped")
    sys.exit(77)


def affine(angle, spacing, origin):
    """A rotation about z with a flipped third axis, which needs qfac = -1."""
    c, s = np.cos(angle), np.sin(angle)
    out = np.eye(4)
    out[:3, :3] = np.array([[c, -s, 0], [s, c, 0], [0, 0, -1]]) @ np.diag(spacing)
    out[:3, 3] = origin
    return out


def main():
    radc = sys.argv[1]
    failed = []
    rng = np.random.default_rng(1)
    data = rng.uniform(-1000, 1000, (7, 6, 5)).astype(np.float32)
    mask = np.zeros(data.shape, np.uint8)
    mask[2:5, 1:4, 1:4] = 1
    sform = affine(0.3, (1.2, 1.2, 2.5), (-90.0, 12.0, 40.0))
    qform = affine(-0.2, (1.2, 1.2, 2.5), (5.0, -7.0, 3.0))

    with tempfile.TemporaryDirectory() as folder:
        def path(name):
            return os.path.join(folder, name)

        for name, values in (("image.nii", data), ("mask.nii", mask)):
            image = nib.Nifti1Image(values, sform)
            image.set_qform(qform, code=1)
            image.set_sform(sform, code=2)
            image.header.set_xyzt_units("mm")
            nib.save(image, path(name))
        source = nib.load(path("image.nii"))

        def write(out, *options, dims="2d"):
            run = subprocess.run(
                [radc, path("image.nii"), path("mask.nii"), "--filter", "mean",
                 "--mean-support", "1", "--filter-dims", dims, "--boundary", "zero",
                 "--family", "intensity_statistics", "--write-response", path(out), *options],
                capture_output=True, text=True)
            if run.returncode != 0:
                sys.exit("radc failed: " + run.stderr)
            return nib.load(path(out))

        # Thick slices cannot be filtered in 3D.
        run = subprocess.run(
            [radc, path("image.nii"), path("mask.nii"), "--filter", "mean",
             "--mean-support", "1", "--filter-dims", "3d", "--boundary", "zero",
             "--family", "intensity_statistics"], capture_output=True, text=True)
        if run.returncode != 1 or "isotropic voxels, or use --filter-dims 2d" not in run.stderr:
            failed.append("3d on thick slices: " + run.stderr)

        for out, options, dtype in (("a.nii", (), np.float32),
                                    ("b.nii.gz", ("--response-type", "float64"), np.float64)):
            result = write(out, *options)
            if result.get_data_dtype() != dtype:
                failed.append(out + ": type %s" % result.get_data_dtype())
            if not np.array_equal(result.get_fdata(), data.astype(np.float64)):
                failed.append(out + ": data")
            for label, get in (("qform", "get_qform"), ("sform", "get_sform")):
                got, code = getattr(result.header, get)(coded=True)
                expected, expected_code = getattr(source.header, get)(coded=True)
                if code != expected_code or not np.allclose(got, expected, atol=1e-5):
                    failed.append("%s: %s" % (out, label))
            for field in ("pixdim", "xyzt_units"):
                if not np.allclose(result.header[field][:4] if field == "pixdim"
                                   else result.header[field],
                                   source.header[field][:4] if field == "pixdim"
                                   else source.header[field]):
                    failed.append("%s: %s" % (out, field))

        # After interpolation both grids must stay centred on the same point.
        result = write("c.nii", "--interpolate-3d", "0.5", "--interpolation", "linear", dims="3d")
        for get in ("get_qform", "get_sform"):
            old = getattr(source.header, get)() @ np.append((np.array(data.shape) - 1) / 2, 1)
            new = getattr(result.header, get)() @ np.append((np.array(result.shape) - 1) / 2, 1)
            if not np.allclose(old, new, atol=1e-4):
                failed.append("interpolated %s: centre moved %s" % (get, new - old))
        if not np.allclose(result.header.get_zooms()[:3], 0.5):
            failed.append("interpolated spacing")

    for line in failed:
        print("FAIL:", line)
    print("%d failed checks" % len(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
