#!/usr/bin/env python3
"""Run radc on the IBSI 2 validation images with the settings of the manual.

usage: validation_run.py <radc program> [--data data] [--patients 1-51] [--jobs N]

Settings: IBSI 2 reference manual (arXiv:2006.05470), tables 6.4 (image processing)
and 6.5 (filters). One CSV per patient and modality, in the teams' layout, is written
to <data>/radc_validation/; files already there are kept, so a run can be resumed.
The largest images need about 5 GB of memory per job. Standard library only.
"""
import argparse
import concurrent.futures
import csv
import io
import os
import subprocess
import sys
import time

# Table 6.4. No image is cropped; MR and PET are not rounded.
INTERPOLATE = ["--interpolation", "cubic-spline", "--interpolate-3d"]
PREPARATION = {
    "CT": INTERPOLATE + ["1", "--round-intensities", "--reseg-min", "-200", "--reseg-max", "200"],
    "MR_T1": INTERPOLATE + ["1", "--reseg-min", "0"],
    "PET": INTERPOLATE + ["3", "--reseg-min", "0"],
}


def filtered(name, *options, dims="3d"):
    return ["--filter", name, *options, "--filter-dims", dims, "--boundary", "mirror"]


def wavelet(subband, level, pooling):
    return filtered("wavelet", "--wavelet-family", "coif3", "--wavelet-subband", subband,
                    "--wavelet-level", level, "--rotation-invariant", "--pooling", pooling)


# Table 6.5, by ID. The Gabor test is one orientation of the 2D (axial) filter.
FILTERS = {
    1: [],
    2: filtered("mean", "--mean-support", "3"),
    3: filtered("log", "--log-sigma", "3", "--log-cutoff", "4"),
    4: filtered("laws", "--laws-kernels", "S5E5L5", "--laws-energy", "5",
                "--rotation-invariant", "--pooling", "max"),
    5: filtered("gabor", "--gabor-sigma", "3", "--gabor-lambda", "3", "--gabor-gamma", "1",
                "--gabor-theta", "-5pi/8", dims="2d"),
    6: wavelet("LHH", "1", "average"),
    7: wavelet("HHH", "2", "max"),
    8: filtered("simoncelli", "--simoncelli-level", "1"),
    9: filtered("simoncelli", "--simoncelli-level", "2"),
}
# Secondary only (docs/validation.md): Simoncelli without the mirror padding.
EXTRA = {name: FILTERS[k][:-1] + ["periodic"] for name, k in (("8_periodic", 8), ("9_periodic", 9))}
# radc feature name -> the teams' feature_tag.
TAGS = {
    "mean": "stat_mean", "variance": "stat_var", "skewness": "stat_skew",
    "excess_kurtosis": "stat_kurt", "median": "stat_median", "minimum": "stat_min",
    "p10": "stat_p10", "p90": "stat_p90", "maximum": "stat_max",
    "interquartile_range": "stat_iqr", "range": "stat_range",
    "mean_absolute_deviation": "stat_mad", "robust_mean_absolute_deviation": "stat_rmad",
    "median_absolute_deviation": "stat_medad", "coefficient_of_variation": "stat_cov",
    "quartile_coefficient_of_dispersion": "stat_qcod", "energy": "stat_energy",
    "root_mean_square": "stat_rms",
}


def features(radc, folder, modality, options):
    """feature_tag -> the value as radc prints it."""
    command = [radc, os.path.join(folder, modality + "_image.nii.gz"),
               os.path.join(folder, modality + "_mask.nii.gz"),
               "--family", "intensity_statistics", *PREPARATION[modality], *options]
    run = subprocess.run(command, capture_output=True, text=True)
    if run.returncode not in (0, 3):
        raise RuntimeError("radc failed (%d): %s\n%s"
                           % (run.returncode, run.stderr.strip(), " ".join(command)))
    return {TAGS[row["feature"]]: row["value"] for row in csv.DictReader(io.StringIO(run.stdout))}


def one(radc, data, patient, modality):
    name = "STS_%03d" % patient
    out = os.path.join(data, "radc_validation", "%s_%s.csv" % (name, modality))
    if os.path.exists(out):
        return out, 0.0
    start = time.time()
    folder = os.path.join(data, "ibsi_validation", "nifti", name)
    settings = {**FILTERS, **EXTRA}
    columns = {k: features(radc, folder, modality, options) for k, options in settings.items()}
    with open(out + ".part", "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["feature_tag", "family"] + ["ID_%s" % k for k in settings])
        for tag in TAGS.values():
            writer.writerow([tag, "Statistics"] + [columns[k].get(tag, "") for k in settings])
    os.replace(out + ".part", out)
    return out, time.time() - start


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("radc")
    parser.add_argument("--data", default="data")
    parser.add_argument("--patients", default="1-51")
    parser.add_argument("--jobs", type=int, default=1)
    arguments = parser.parse_args()
    first, _, last = arguments.patients.partition("-")
    os.makedirs(os.path.join(arguments.data, "radc_validation"), exist_ok=True)

    work = [(patient, modality) for patient in range(int(first), int(last or first) + 1)
            for modality in PREPARATION]
    failed = 0
    with concurrent.futures.ThreadPoolExecutor(arguments.jobs) as pool:
        running = {pool.submit(one, arguments.radc, arguments.data, *w): w for w in work}
        for done, future in enumerate(concurrent.futures.as_completed(running), 1):
            try:
                out, seconds = future.result()
                print("%3d/%d %s %.0f s" % (done, len(work), os.path.basename(out), seconds),
                      flush=True)
            except RuntimeError as error:
                failed += 1
                print("%3d/%d STS_%03d %s: %s" % (done, len(work), *running[future], error),
                      flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
