#!/usr/bin/env python3
"""Check the discretisation options of the radc CLI and what it writes to stderr."""
import os
import re
import struct
import subprocess
import sys
import tempfile


def main():
    radc, image, mask = sys.argv[1:4]
    failed = []

    def run(*options):
        return subprocess.run([radc, image, mask, *options], capture_output=True, text=True)

    def other(err):
        """stderr without the intensity-volume histogram settings line."""
        return "".join(line for line in err.splitlines(True)
                       if not line.startswith(("radc: intensity-volume histogram:", "radc: IVH:")))

    def check(name, ok):
        if not ok:
            failed.append(name)

    def csv_only(out):
        lines = out.splitlines()
        return (lines[:1] == ["family,feature,code,value"]
                and all(line.startswith(("intensity_", "morphology,", "local_intensity,", "glcm_", "glrlm_", "glszm_", "gldzm_", "ngtdm_", "ngldm_")) for line in lines[1:]))

    r = run()
    check("no bin option", r.returncode == 0 and csv_only(r.stdout)
          and "intensity_histogram" not in r.stdout and "glcm_" not in r.stdout
          and "glrlm_" not in r.stdout and "glszm_" not in r.stdout
          and other(r.stderr).count("\n") == 1
          and "skipped intensity_histogram, glcm_3d_averaged, glcm_3d_merged, "
          "glrlm_3d_averaged, glrlm_3d_merged, glszm_3d, gldzm_3d, ngtdm_3d, ngldm_3d:" in r.stderr
          and "bin option is necessary" in r.stderr)

    r = run("--family", "intensity_statistics")
    check("statistics requested", r.returncode == 0 and r.stderr == "")

    for options, setting in (
            (("--bin-number", "6"), "fixed bin number 6, ROI range 1 to 6"),
            (("--bin-size", "1", "--bin-min", "-500"), "minimum -500 (user-set)"),
            (("--bin-size", "1", "--bin-min-roi"), "minimum 1 (ROI minimum)")):
        r = run(*options)
        check(setting, r.returncode == 0 and csv_only(r.stdout)
              and "intensity_histogram" in r.stdout
              and other(r.stderr).count("\n") == 1 and setting in r.stderr)

    for options in (
            ("--bin-size", "1"),
            ("--bin-size", "1", "--bin-min", "0", "--bin-min-roi"),
            ("--bin-number", "6", "--bin-min", "0"),
            ("--bin-min-roi",),
            ("--bin-size", "1", "--bin-min"),
            ("--family", "intensity_histogram"),
            ("--family", "glcm_3d_merged")):
        r = run(*options)
        check("rejects " + " ".join(options), r.returncode == 2 and r.stdout == "")

    # Re-segmentation removes the 7 voxels of level 6 and reports it.
    r = run("--reseg-max", "4", "--bin-size", "1", "--bin-min", "1")
    check("re-segmentation", r.returncode == 0
          and "range -inf to 4, 7 of 74 voxels removed" in r.stderr
          and "ROI maximum in bin 4, upper bound 4 in bin 4" in r.stderr
          and "intensity_statistics,maximum,84IY,4\n" in r.stdout)
    r = run("--reseg-min", "2", "--reseg-max", "1")
    check("empty range", r.returncode == 2 and r.stdout == "")

    # Over the GLCM limit: only those families are skipped, exit status 3.
    r = run("--bin-number", "6", "--max-levels", "5")
    check("level limit", r.returncode == 3 and csv_only(r.stdout)
          and "intensity_histogram" in r.stdout and "glcm_" not in r.stdout
          and "glrlm_" not in r.stdout and "skipped glrlm_3d_merged:" in r.stderr
          and "glszm_" not in r.stdout and "skipped glszm_3d:" in r.stderr
          and "gldzm_" not in r.stdout and "skipped gldzm_3d:" in r.stderr
          and "ngtdm_" not in r.stdout and "skipped ngtdm_3d:" in r.stderr
          and "ngldm_" not in r.stdout and "skipped ngldm_3d:" in r.stderr
          and "skipped glcm_3d_averaged: glcm: 6 grey levels, the limit is 5" in r.stderr
          and "skipped glcm_3d_merged:" in r.stderr)
    check("at the limit", run("--bin-number", "6", "--max-levels", "6").returncode == 0)

    # A ROI without neighbouring voxels: nan rows and a note.
    with tempfile.TemporaryDirectory() as folder:
        paths = [os.path.join(folder, name) for name in ("image.nii", "mask.nii")]
        for path, voxels in zip(paths, ((1, 0, 2), (1, 0, 1))):
            header = bytearray(352)
            struct.pack_into("<i", header, 0, 348)
            struct.pack_into("<4h", header, 40, 3, 3, 1, 1)
            struct.pack_into("<h", header, 70, 2)  # uint8
            struct.pack_into("<3f", header, 80, 1.0, 1.0, 1.0)  # spacing
            struct.pack_into("<f", header, 108, 352.0)
            header[344:348] = b"n+1\0"
            with open(path, "wb") as f:
                f.write(bytes(header) + bytes(voxels))
        r = subprocess.run([radc, *paths, "--bin-number", "2"],
                           capture_output=True, text=True)
        rows = [line for line in r.stdout.splitlines() if line.startswith("glcm_")]
        check("no neighbours", r.returncode == 0 and len(rows) == 50
              and all(line.endswith(",nan") for line in rows)
              and "glcm_3d_averaged is nan" in r.stderr
              and "glcm_3d_merged is nan" in r.stderr
              and "ngtdm_3d is nan" in r.stderr)
        # Two slices, one with a single grey level: its correlation is left out.
        for path, voxels in zip(paths, ((1, 2, 1, 1), (1, 1, 1, 1))):
            with open(path, "rb") as f:
                header = bytearray(f.read(352))
            struct.pack_into("<4h", header, 40, 3, 2, 1, 2)
            with open(path, "wb") as f:
                f.write(bytes(header) + bytes(voxels))
        left = subprocess.run([radc, *paths, "--bin-number", "2", "--family", "glcm_2d_averaged"],
                              capture_output=True, text=True)
        check("left out note", left.returncode == 0
              and "glcm_2d_averaged: correlation left out of the mean for 1 undefined value\n"
              in left.stderr
              and "glcm_2d_averaged/BTW3,correlation,NI2N,-1\n" in left.stdout
              and "contrast left out" not in left.stderr)

        for path, voxels in zip(paths, ((1, 0, 2), (1, 0, 1))):
            with open(path, "rb") as f:
                header = bytearray(f.read(352))
            struct.pack_into("<4h", header, 40, 3, 3, 1, 1)
            with open(path, "wb") as f:
                f.write(bytes(header) + bytes(voxels))

        # This ROI is in one slice; the phantom spans several and gets no note.
        note = "3D texture features dominated by through-plane directions"
        check("one slice note", r.stderr.count(note) == 1
              and note not in run("--bin-number", "6").stderr)
        for family, expected in (("glcm_3d_merged", 1), ("glrlm_3d_averaged", 1),
                                 ("glszm_3d", 0), ("gldzm_3d", 0), ("ngtdm_3d", 0), ("ngldm_3d", 0), ("intensity_histogram", 0)):
            r = subprocess.run([radc, *paths, "--bin-number", "2", "--family", family],
                               capture_output=True, text=True)
            check("one slice note, " + family, r.stderr.count(note) == expected)

    # Interpolation: the 5 x 4 x 4 voxels of 2 mm become 10 x 8 x 8 of 1 mm.
    r = run("--interpolate-3d", "1", "--interpolation", "linear", "--family", "morphology")
    check("interpolation", r.returncode == 0
          and "3D to 1 mm, linear, grid 10 x 8 x 8" in r.stderr)
    r = run("--interpolate-2d", "1", "--interpolation", "cubic-spline",
            "--family", "intensity_statistics")
    check("in-plane interpolation", r.returncode == 0 and "grid 10 x 8 x 4" in r.stderr)
    r = run("--reseg-sigma", "1", "--family", "intensity_statistics")
    check("outliers", r.returncode == 0 and "standard deviations" in r.stderr)
    for options in (("--interpolate-3d", "1"), ("--interpolation", "linear"),
                    ("--interpolate-3d", "1", "--interpolate-2d", "1", "--interpolation", "linear"),
                    ("--interpolate-3d", "0", "--interpolation", "linear"),
                    ("--interpolate-3d", "1", "--interpolation", "nearest"),
                    ("--reseg-sigma", "0")):
        r = run(*options)
        check("rejects " + " ".join(options), r.returncode == 2 and r.stdout == "")

    # The voxel limit of Moran and Geary: the phantom ROI has 74 voxels.
    r = run("--family", "morphology", "--max-pair-voxels", "73")
    rows = [line.split(",") for line in r.stdout.splitlines()[1:]]
    check("pair limit", r.returncode == 3 and len(rows) == 25
          and [row[1] for row in rows if row[3] == "nan"] == ["morans_i", "gearys_c"]
          and "74 voxels in the ROI, --max-pair-voxels is 73" in r.stderr)
    r = run("--family", "morphology", "--max-pair-voxels", "74")
    check("at the pair limit", r.returncode == 0 and ",nan" not in r.stdout and r.stderr == "")
    r = run("--max-pair-voxels", "1.5")
    check("bad pair limit", r.returncode == 2)

    # Morphology needs no bin option.
    r = run("--family", "morphology")
    check("morphology alone", r.returncode == 0 and r.stderr == ""
          and r.stdout.count("\nmorphology,") == 25)

    # Every error names its cause and points to the help.
    for options, message in (
            (("--colour",), "unknown option --colour"),
            (("--bin-number",), "--bin-number needs a value"),
            (("--bin-number", "0"), "--bin-number: '0' is not a valid value"),
            (("--family", "shape"), "unknown family shape"),
            (("--bin-size", "1"), "--bin-size needs --bin-min M or --bin-min-roi"),
            (("--bin-number", "4", "--bin-size", "1"), "exclude each other"),
            (("--reseg-min", "2", "--reseg-max", "1"), "--reseg-min is above --reseg-max")):
        r = run(*options)
        check(message, r.returncode == 2 and r.stdout == "" and message in r.stderr
              and "Try 'radc --help'." in r.stderr)

    # The help and docs/cli.md list every option and family.
    shown = subprocess.run([radc, "--help"], capture_output=True, text=True)
    short = subprocess.run([radc, "-h"], capture_output=True, text=True)
    check("help", shown.returncode == 0 and shown.stderr == "" and shown.stdout == short.stdout)
    docs = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "docs", "cli.md")
    with open(docs, encoding="utf-8") as f:
        reference = f.read()
    options = ("--help", "--family", "--round-intensities", "--reseg-min", "--reseg-max",
               "--bin-number", "--bin-size", "--bin-min", "--bin-min-roi", "--max-levels",
               "--max-pair-voxels", "--reseg-sigma", "--interpolate-3d",
               "--interpolate-2d", "--interpolation", "--ivh-bin-size", "--ivh-bin-number", "--texture", "--filter", "--mean-support", "--log-sigma", "--log-cutoff", "--wavelet-family", "--wavelet-subband",
               "--wavelet-level", "--rotation-invariant", "--pooling",
               "--laws-kernels", "--laws-energy",
               "--gabor-sigma", "--gabor-lambda", "--gabor-gamma", "--gabor-theta", "--gabor-theta-step",
               "--simoncelli-level", "--riesz-order",
               "--filter-dims", "--boundary", "--write-response", "--response-type")
    labels = {line.split(",")[0]
              for line in run("--bin-number", "6").stdout.splitlines()[1:]}
    check("aggregation codes", {label for label in labels if "/" in label} == {
        "glcm_3d_averaged/ITBB", "glcm_3d_merged/IAZD", "glrlm_3d_averaged/ITBB",
        "glrlm_3d_merged/IAZD", "glszm_3d/KOBO", "gldzm_3d/KOBO", "ngtdm_3d/KOBO",
        "ngldm_3d/KOBO"})
    for label in labels:
        r = run("--bin-number", "6", "--family", label)
        check("--family " + label, r.returncode == 0 and len(r.stdout.splitlines()) > 1
              and all(line.startswith(label + ",") for line in r.stdout.splitlines()[1:]))
        check("documented label " + label, "/" not in label or label in reference)
    check("wrong code", run("--bin-number", "6", "--family", "glcm_3d_merged/ITBB").returncode == 2)
    families = {label.split("/")[0] for label in labels}
    check("family count", len(families) == 13)
    for name in (*options, *sorted(families)):
        check("documented: " + name, name in shown.stdout and name in reference)
    for name in set(re.findall(r"--[a-z][a-z0-9-]*", shown.stdout)):
        check("unexpected option in help: " + name, name in options)

    # The intensity-volume histogram: discrete by default, or binned as asked.
    for options, setting in (((), "IVH: no discretisation, integer intensities used directly, range 1 to 6"),
                             (("--ivh-bin-size", "2"), "fixed bin size 2, range 2 to 6"),
                             (("--ivh-bin-number", "1000"), "fixed bin number 1000, range 1 to 1000")):
        r = run("--family", "intensity_volume_histogram", *options)
        check(setting, r.returncode == 0 and setting in r.stderr
              and len(r.stdout.splitlines()) == 7)
    r = run("--ivh-bin-size", "2", "--ivh-bin-number", "10")
    check("two ivh options", r.returncode == 2 and "exclude each other" in r.stderr)

    # Texture aggregation: 3D by default, the others on request or by name.
    def families_of(*options):
        r = run("--bin-number", "6", *options)
        return {line.split(",")[0] for line in r.stdout.splitlines()[1:]
                if line.startswith(("glcm", "glrlm", "glszm", "gldzm", "ngtdm", "ngldm"))}

    counts = {None: 8, "3d": 8, "2d": 8, "2.5d": 8, "all": 24}
    for value, expected in counts.items():
        options = () if value is None else ("--texture", value)
        check("--texture %s" % value, len(families_of(*options)) == expected)
    for label in families_of("--texture", "all"):
        name = label.split("/")[0]
        check("help and docs list " + name, name in shown.stdout and label in reference)
    check("by name", families_of("--family", "glszm_2d") == {"glszm_2d/8QNN"})
    check("bad texture", run("--texture", "4d").returncode == 2)

    # A filter has no defaults and only one is taken.
    whole = ("--filter", "mean", "--mean-support", "3", "--filter-dims", "3d",
             "--boundary", "mirror")
    r = run(*whole, "--family", "intensity_statistics")
    check("filter", r.returncode == 0
          and "radc: filter: mean, support 3, 3D, mirror padding" in r.stderr
          and "intensity_statistics,mean,Q4LE,2.148648649" not in r.stdout)
    for options, message in (
            (whole[:2], "needs --mean-support, --filter-dims and --boundary"),
            (whole[:6], "needs --mean-support, --filter-dims and --boundary"),
            (whole + ("--filter", "mean"), "only one --filter per run"),
            (("--filter", "median") + whole[2:], "unknown filter median"),
            (whole[:3] + ("4",) + whole[4:], "--mean-support must be an odd number"),
            (whole[:5] + ("4d",) + whole[6:], "--filter-dims must be 2d or 3d"),
            (whole[:7] + ("wrap",), "--boundary must be"),
            (("--boundary", "zero"), "need --filter"),
            (("--mean-support", "3"), "--mean-support needs --filter mean"),
            (("--log-sigma", "2"), "--log-sigma needs --filter log"),
            (("--filter", "wavelet", "--wavelet-family", "haar") + whole[4:],
             "needs --wavelet-family, --wavelet-subband, --wavelet-level"),
            (("--wavelet-level", "1"), "--wavelet-level needs --filter wavelet"),
            (("--filter", "laws") + whole[4:], "--filter laws needs --laws-kernels"),
            (("--laws-energy", "7"), "--laws-energy needs --filter laws"),
            (("--gabor-sigma", "4"), "--gabor-sigma needs --filter gabor"),
            (("--riesz-order", "1,0,0"), "--riesz-order needs --filter log or simoncelli"),
            (whole + ("--riesz-order", "1,0,0"), "goes with --filter log or simoncelli, not mean"),
            (("--filter", "simoncelli", "--simoncelli-level", "1", "--riesz-order", "1,0") + whole[4:],
             "one order per filtered axis"),
            (("--filter", "simoncelli") + whole[4:], "needs --simoncelli-level"),
            (whole + ("--simoncelli-level", "1"), "--simoncelli-level does not belong to --filter mean"),
            (whole + ("--gabor-theta", "1"), "--gabor-theta does not belong to --filter mean"),
            (("--filter", "gabor", "--gabor-sigma", "4") + whole[4:],
             "needs --gabor-sigma, --gabor-lambda, --gabor-gamma"),
            (("--filter", "gabor", "--gabor-sigma", "4", "--gabor-lambda", "4",
              "--gabor-gamma", "1") + whole[4:], "needs --gabor-theta, or"),
            (("--filter", "gabor", "--gabor-sigma", "4", "--gabor-lambda", "4",
              "--gabor-gamma", "1", "--rotation-invariant", "--pooling", "max",
              "--gabor-theta-step", "1") + whole[4:], "must divide a full turn"),
            (("--filter", "gabor", "--gabor-theta", "pi/0") + whole[4:], "is not a valid value"),
            (whole + ("--laws-energy", "7"), "--laws-energy does not belong to --filter mean"),
            (("--filter", "laws", "--laws-kernels", "L5E5E5", "--laws-energy", "-1") + whole[4:],
             "is not a valid value"),
            (whole + ("--wavelet-level", "1"), "--wavelet-level does not belong to --filter mean"),
            (whole + ("--rotation-invariant", "--pooling", "max"), "do not belong to --filter mean"),
            (("--pooling", "max"), "need --filter"),
            (("--filter", "wavelet", "--wavelet-family", "haar", "--wavelet-subband", "LLH",
              "--wavelet-level", "1", "--rotation-invariant") + whole[4:], "need each other"),
            (("--filter", "log", "--log-sigma", "2") + whole[4:],
             "needs --log-sigma, --log-cutoff, --filter-dims and --boundary"),
            (("--filter", "log", "--log-sigma", "0", "--log-cutoff", "4") + whole[4:],
             "is not a valid value"),
            (whole + ("--log-sigma", "2"), "--log-sigma does not belong to --filter mean"),
            (whole + ("--gabor-lambda", "2"), "--gabor-lambda does not belong to --filter mean"),
            (whole + ("--mean-sigma", "2"), "unknown option --mean-sigma"),
            (("--write-response", "x.nii"), "need --filter"),
            (whole + ("--response-type", "float64"), "--response-type needs --write-response"),
            (whole + ("--response-type", "int16"), "is not a valid value")):
        r = run(*options)
        check("filter: " + message, r.returncode == 2 and r.stdout == "" and message in r.stderr)
    r = run(*whole, "--write-response", os.path.join("no_such_folder", "x.nii"))
    check("unwritable response", r.returncode == 1 and r.stdout == "" and "cannot write" in r.stderr)

    # A set minimum above the data is an error, with no partial CSV.
    r = run("--bin-size", "1", "--bin-min", "2")
    check("minimum above ROI", r.returncode == 1 and r.stdout == "")

    for name in failed:
        print("FAIL:", name)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
