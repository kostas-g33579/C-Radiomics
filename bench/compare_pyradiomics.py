#!/usr/bin/env python3
"""Compare radc with PyRadiomics on BraTS cases: feature values and run time.

usage: compare_pyradiomics.py --data FOLDER [--cases 10] [--modality t1c]
                              [--jobs 4] [--repeats 3] [--out bench/results]

FOLDER holds GLI/training/<case>/ and MEN/training/<case>/ with BraTS file names.
The raw image (no normalisation) and the whole tumour (every label above 0) are
used, with bin width 25. Of each cohort, the first --cases cases by name with at
most 4096 grey levels (the radc default limit) are taken; raw MRI has no fixed
scale, and some cases exceed it many times over. Left-out cases are reported. Needs
NumPy, SimpleITK, PyRadiomics, Matplotlib and build/libradc.so. Writes summary CSV
files, a figure and report.md to --out; no image data and no per-case values.
"""
import argparse
import csv
import glob
import logging
import math
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor

# One thread everywhere, set before NumPy is loaded.
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
import SimpleITK as sitk

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "python"))
import radc  # noqa: E402

BIN_WIDTH = 25.0
radc_level_limit = 4096  # RADC_GLCM_MAX_LEVELS

# (radc family, PyRadiomics class) pairs that do the same job, for timing.
FAMILIES = [
    ("intensity_statistics", "firstorder"),
    ("morphology", "shape"),
    ("glcm_3d_averaged", "glcm"),
    ("glrlm_3d_averaged", "glrlm"),
    ("glszm_3d", "glszm"),
    ("ngtdm_3d", "ngtdm"),
    ("ngldm_3d", "gldm"),
]


def table(family, text):
    """PyRadiomics name -> (radc family, radc feature name), from 'Name name' lines."""
    out = {}
    for line in text.split("\n"):
        if line.strip():
            theirs, ours = line.split()
            out[theirs] = (family, ours)
    return out


# Features both tools define. GLCM and GLRLM: PyRadiomics averages over directions.
MATCHES = {}
MATCHES.update({"firstorder_" + k: v for k, v in table("intensity_statistics", """
Mean mean
Median median
Minimum minimum
Maximum maximum
10Percentile p10
90Percentile p90
Range range
InterquartileRange interquartile_range
Energy energy
MeanAbsoluteDeviation mean_absolute_deviation
RobustMeanAbsoluteDeviation robust_mean_absolute_deviation
RootMeanSquared root_mean_square
Skewness skewness
Kurtosis excess_kurtosis
Variance variance
""").items()})
MATCHES.update({"firstorder_" + k: v for k, v in table("intensity_histogram", """
Entropy entropy
Uniformity uniformity
""").items()})
MATCHES.update({"shape_" + k: v for k, v in table("morphology", """
MeshVolume volume_mesh
VoxelVolume volume_voxel_counting
SurfaceArea surface_area
SurfaceVolumeRatio surface_to_volume_ratio
Sphericity sphericity
Maximum3DDiameter maximum_3d_diameter
MajorAxisLength major_axis_length
MinorAxisLength minor_axis_length
LeastAxisLength least_axis_length
Elongation elongation
Flatness flatness
""").items()})
MATCHES.update({"glcm_" + k: v for k, v in table("glcm_3d_averaged", """
Autocorrelation autocorrelation
JointAverage joint_average
ClusterProminence cluster_prominence
ClusterShade cluster_shade
ClusterTendency cluster_tendency
Contrast contrast
Correlation correlation
DifferenceAverage difference_average
DifferenceEntropy difference_entropy
DifferenceVariance difference_variance
JointEnergy angular_second_moment
JointEntropy joint_entropy
Imc1 information_correlation_1
Imc2 information_correlation_2
Idm inverse_difference_moment
Idmn normalised_inverse_difference_moment
Id inverse_difference
Idn normalised_inverse_difference
InverseVariance inverse_variance
MaximumProbability joint_maximum
SumAverage sum_average
SumEntropy sum_entropy
SumSquares joint_variance
""").items()})
MATCHES.update({"glrlm_" + k: v for k, v in table("glrlm_3d_averaged", """
ShortRunEmphasis short_runs_emphasis
LongRunEmphasis long_runs_emphasis
LowGrayLevelRunEmphasis low_grey_level_run_emphasis
HighGrayLevelRunEmphasis high_grey_level_run_emphasis
ShortRunLowGrayLevelEmphasis short_run_low_grey_level_emphasis
ShortRunHighGrayLevelEmphasis short_run_high_grey_level_emphasis
LongRunLowGrayLevelEmphasis long_run_low_grey_level_emphasis
LongRunHighGrayLevelEmphasis long_run_high_grey_level_emphasis
GrayLevelNonUniformity grey_level_non_uniformity
GrayLevelNonUniformityNormalized normalised_grey_level_non_uniformity
RunLengthNonUniformity run_length_non_uniformity
RunLengthNonUniformityNormalized normalised_run_length_non_uniformity
RunPercentage run_percentage
GrayLevelVariance grey_level_variance
RunVariance run_length_variance
RunEntropy run_entropy
""").items()})
MATCHES.update({"glszm_" + k: v for k, v in table("glszm_3d", """
SmallAreaEmphasis small_zone_emphasis
LargeAreaEmphasis large_zone_emphasis
LowGrayLevelZoneEmphasis low_grey_level_zone_emphasis
HighGrayLevelZoneEmphasis high_grey_level_zone_emphasis
SmallAreaLowGrayLevelEmphasis small_zone_low_grey_level_emphasis
SmallAreaHighGrayLevelEmphasis small_zone_high_grey_level_emphasis
LargeAreaLowGrayLevelEmphasis large_zone_low_grey_level_emphasis
LargeAreaHighGrayLevelEmphasis large_zone_high_grey_level_emphasis
GrayLevelNonUniformity grey_level_non_uniformity
GrayLevelNonUniformityNormalized normalised_grey_level_non_uniformity
SizeZoneNonUniformity zone_size_non_uniformity
SizeZoneNonUniformityNormalized normalised_zone_size_non_uniformity
ZonePercentage zone_percentage
GrayLevelVariance grey_level_variance
ZoneVariance zone_size_variance
ZoneEntropy zone_size_entropy
""").items()})
MATCHES.update({"ngtdm_" + k: v for k, v in table("ngtdm_3d", """
Coarseness coarseness
Contrast contrast
Busyness busyness
Complexity complexity
Strength strength
""").items()})
MATCHES.update({"gldm_" + k: v for k, v in table("ngldm_3d", """
SmallDependenceEmphasis low_dependence_emphasis
LargeDependenceEmphasis high_dependence_emphasis
LowGrayLevelEmphasis low_grey_level_count_emphasis
HighGrayLevelEmphasis high_grey_level_count_emphasis
SmallDependenceLowGrayLevelEmphasis low_dependence_low_grey_level_emphasis
SmallDependenceHighGrayLevelEmphasis low_dependence_high_grey_level_emphasis
LargeDependenceLowGrayLevelEmphasis high_dependence_low_grey_level_emphasis
LargeDependenceHighGrayLevelEmphasis high_dependence_high_grey_level_emphasis
GrayLevelNonUniformity grey_level_non_uniformity
DependenceNonUniformity dependence_count_non_uniformity
DependenceNonUniformityNormalized normalised_dependence_count_non_uniformity
GrayLevelVariance grey_level_variance
DependenceVariance dependence_count_variance
DependenceEntropy dependence_count_entropy
""").items()})


def load(case, modality):
    """SimpleITK images for PyRadiomics, [x, y, z] arrays for radc, and the bin edge."""
    name = os.path.basename(case)
    image = sitk.ReadImage(os.path.join(case, "%s-%s.nii.gz" % (name, modality)))
    mask = sitk.Cast(sitk.ReadImage(os.path.join(case, name + "-seg.nii.gz")) > 0,
                     sitk.sitkUInt8)
    mask.CopyInformation(image)
    values = sitk.GetArrayFromImage(image).astype(np.float64).transpose(2, 1, 0)
    inside = sitk.GetArrayFromImage(mask).astype(np.float64).transpose(2, 1, 0)
    # PyRadiomics puts bin edges at multiples of the width.
    edge = math.floor(values[inside > 0].min() / BIN_WIDTH) * BIN_WIDTH
    return image, mask, values, inside, image.GetSpacing(), edge


MESH = ("PyRadiomics meshes with a 128-case table that leaves gaps at ambiguous "
        "faces; radc uses all 256 cases")
AXES = "the voxel covariance is divided by N there, by N - 1 here"
ISOLATED = ("a ROI voxel without a neighbour is counted there, left out here as IBSI "
            "requires")
# Why a feature differs. A difference without an entry is reported as unexplained.
EXPLAINED = {"firstorder_Kurtosis": "PyRadiomics does not subtract 3"}
EXPLAINED.update({"shape_" + n: MESH for n in
                  ("MeshVolume", "SurfaceArea", "SurfaceVolumeRatio", "Sphericity")})
EXPLAINED.update({"shape_%sAxisLength" % n: AXES for n in ("Major", "Minor", "Least")})
EXPLAINED.update({"ngtdm_" + n: ISOLATED for n in
                  ("Coarseness", "Contrast", "Busyness", "Complexity", "Strength")})


def find_cases(data, count, modality):
    """The cases to use, and (name, grey levels) of those left out."""
    cases, left_out = [], []
    for cohort in ("GLI", "MEN"):
        chosen = 0
        for folder in sorted(glob.glob(os.path.join(data, cohort, "training", "*", ""))):
            if chosen == count:
                break
            case = os.path.normpath(folder)
            _image, _mask, values, inside, _spacing, edge = load(case, modality)
            levels = int((values[inside > 0].max() - edge) // BIN_WIDTH) + 1
            if levels > radc_level_limit:
                left_out.append((os.path.basename(case), levels))
                continue
            cases.append(case)
            chosen += 1
        if chosen < count:
            sys.exit("only %d usable cases in %s" % (chosen, cohort))
    return cases, left_out


def extractor(classes):
    from radiomics import featureextractor
    logging.getLogger("radiomics").setLevel(logging.ERROR)
    # Without the diagnostics (image hashes and so on), which radc does not compute.
    e = featureextractor.RadiomicsFeatureExtractor(binWidth=BIN_WIDTH,
                                                   additionalInfo=False)
    e.disableAllFeatures()
    for name in classes:
        e.enableFeatureClassByName(name)
    return e


def run_radc(values, inside, spacing, edge, family=None):
    return radc.compute(values, inside, spacing, family=family, bin_size=BIN_WIDTH,
                        bin_min=edge, max_pair_voxels=0)


def compare_case(job):
    """Relative difference of every matched feature of one case."""
    case, modality = job
    sitk.ProcessObject.SetGlobalDefaultNumberOfThreads(1)
    image, mask, values, inside, spacing, edge = load(case, modality)
    theirs = extractor([c for _, c in FAMILIES]).execute(image, mask)
    ours = {(f.family.split("/")[0], f.name): f.value
            for f in run_radc(values, inside, spacing, edge).features}
    voxels = int(inside.sum())
    rows = {}
    for name, key in MATCHES.items():
        a, b = ours[key], float(np.real(theirs["original_" + name]))
        raw = abs(a - b) / max(abs(a), abs(b), 1e-30)
        # The two documented differences of definition, undone to check what is left.
        if name == "firstorder_Kurtosis":
            b -= 3.0
        if name in ("shape_MajorAxisLength", "shape_MinorAxisLength", "shape_LeastAxisLength"):
            b *= math.sqrt(voxels / (voxels - 1.0))
        rest = abs(a - b) / max(abs(a), abs(b), 1e-30)
        rows[name] = (raw, rest)
    counts = (len(ours), sum(k.startswith("original_") for k in theirs))
    return voxels, rows, counts


def time_case(case, modality, repeats):
    """
    Shortest of 'repeats' runs, in seconds, for every family pair and for one call
    with everything. That last one computes more in radc than in PyRadiomics.
    """
    image, mask, values, inside, spacing, edge = load(case, modality)
    out = {}
    for ours, theirs in FAMILIES + [(None, None)]:
        e = extractor([theirs] if theirs else [c for _, c in FAMILIES])
        best = [math.inf, math.inf]
        for _ in range(repeats):
            start = time.perf_counter()
            run_radc(values, inside, spacing, edge, ours)
            best[0] = min(best[0], time.perf_counter() - start)
            start = time.perf_counter()
            e.execute(image, mask)
            best[1] = min(best[1], time.perf_counter() - start)
        out[theirs or "one call, all"] = best
    return out


def figure(path, timing, cases):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, secondary, grid = "#1a1a1a", "#666666", "#e6e6e6"
    labels = [row[0] for row in timing]
    y = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(8, 5), dpi=160)
    for offset, column, colour, name in ((-0.19, 1, "#257de0", "radc"),
                                         (0.19, 2, "#f47230", "PyRadiomics")):
        values = [row[column] for row in timing]
        bars = ax.barh(y + offset, values, height=0.34, color=colour, label=name)
        ax.bar_label(bars, labels=["%.0f" % v if v >= 10 else "%.1f" % v for v in values],
                     padding=3, fontsize=8, color=ink)
    ax.set_yticks(y, labels, color=ink)
    ax.invert_yaxis()
    ax.set_xlabel("milliseconds per case (median of %d cases, one thread)" % cases,
                  color=secondary)
    ax.tick_params(colors=secondary, length=0)
    ax.xaxis.grid(True, color=grid, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#c2c2c2")
    ax.set_title("Run time by feature family", color=ink, loc="left", pad=26)
    ax.legend(frameon=False, labelcolor=ink, loc="lower left", bbox_to_anchor=(0, 1),
              ncols=2, borderaxespad=0.2)
    ax.margins(x=0.08)
    fig.tight_layout()
    fig.savefig(path, facecolor="white")


def write_csv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0],
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--data", required=True, help="folder with GLI/ and MEN/")
    parser.add_argument("--cases", type=int, default=10, help="cases per cohort")
    parser.add_argument("--modality", default="t1c", help="t1c, t1n, t2w or t2f")
    parser.add_argument("--jobs", type=int, default=4,
                        help="parallel processes for the value comparison (not for timing)")
    parser.add_argument("--repeats", type=int, default=3,
                        help="timing runs per case; the shortest counts")
    parser.add_argument("--out", default=os.path.join(HERE, "results"), help="output folder")
    args = parser.parse_args()

    import radiomics
    cases, left_out = find_cases(args.data, args.cases, args.modality)
    os.makedirs(args.out, exist_ok=True)

    with ProcessPoolExecutor(args.jobs) as pool:
        compared = list(pool.map(compare_case, [(c, args.modality) for c in cases]))
    values = []
    for name in MATCHES:
        raw = max(rows[name][0] for _, rows, _ in compared)
        rest = max(rows[name][1] for _, rows, _ in compared)
        why = EXPLAINED.get(name, "unexplained") if raw > 1e-6 else ""
        values.append((name, "%s/%s" % MATCHES[name], "%.3g" % raw, "%.3g" % rest, why))
    write_csv(os.path.join(args.out, "values.csv"),
              ["pyradiomics", "radc", "max_relative_difference",
               "after_known_definition_differences", "cause"], values)
    print("values: %d features compared on %d cases" % (len(values), len(cases)), flush=True)

    sitk.ProcessObject.SetGlobalDefaultNumberOfThreads(1)
    timed = [time_case(c, args.modality, args.repeats) for c in cases]
    timing = []
    for label in [c for _, c in FAMILIES] + ["one call, all"]:
        ours, theirs = (1000 * float(np.median([t[label][i] for t in timed])) for i in (0, 1))
        timing.append((label, ours, theirs))
    write_csv(os.path.join(args.out, "timing.csv"),
              ["family", "radc_ms", "pyradiomics_ms"],
              [(n, "%.1f" % a, "%.1f" % b) for n, a, b in timing])
    figure(os.path.join(args.out, "timing.png"), timing, len(cases))

    voxels = [v for v, _, _ in compared]
    agree = sum(float(r[2]) <= 1e-6 for r in values)
    unexplained = sum(r[4] == "unexplained" for r in values)
    with open(os.path.join(args.out, "report.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write("Cases: %d glioma and %d meningioma, %s, ROI %d to %d voxels (median %d).\n"
                % (args.cases, args.cases, args.modality, min(voxels), max(voxels),
                   int(np.median(voxels))))
        for name, levels in left_out:
            f.write("Left out: %s, %d grey levels at bin width %g.\n"
                    % (name, levels, BIN_WIDTH))
        f.write("Versions: PyRadiomics %s, SimpleITK %s, NumPy %s, Python %s.\n"
                % (radiomics.__version__, sitk.Version_VersionString(), np.__version__,
                   platform.python_version()))
        f.write("Features compared: %d. Equal to 1e-6: %d. Different for a known cause: "
                "%d. Unexplained: %d.\n\n"
                % (len(values), agree, len(values) - agree - unexplained, unexplained))
        f.write("| PyRadiomics features | Largest relative difference | Cause |\n"
                "|---|---|---|\n")
        causes = {}
        for name, _, raw, _rest, why in values:
            if why:
                causes.setdefault(why, []).append((name, float(raw)))
        for why, rows in causes.items():
            f.write("| %s | %.2g | %s |\n" % (", ".join(n for n, _ in rows),
                                             max(d for _, d in rows), why))
        f.write("\n| Family | radc (ms) | PyRadiomics (ms) | Ratio |\n|---|---|---|---|\n")
        for label, ours, theirs in timing:
            f.write("| %s | %.0f | %.0f | %.1f |\n" % (label, ours, theirs, theirs / ours))
        f.write("\nMedian per case, one thread, images already loaded. In the last row radc "
                "computes %d\nvalues and PyRadiomics %d. radc works on the whole image; "
                "PyRadiomics first crops to the\nROI. Each single-family time includes the "
                "preparation every call repeats.\n" % compared[0][2])
    print(open(os.path.join(args.out, "report.md"), encoding="utf-8").read())


if __name__ == "__main__":
    main()
