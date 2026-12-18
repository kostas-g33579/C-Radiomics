#!/usr/bin/env python3
"""The IBSI 2 validation analysis (Whybra et al., Radiology 2024;310:e231319).

usage: validation_icc.py [data folder]

Reproduces the paper's count of reproducible features from the nine teams' results
(scripts/fetch_validation_data.sh). Written from the method in the authors' script
results/analysis_with_tolerance.R at the commit the paper names:

- A team's value of a feature and filter counts only if its phase 2 value (3D
  configuration, last submission) is within tolerance of the phase 2 consensus. The
  tolerance is a tenth of the interquartile range of the feature over the authors'
  image perturbations; the consensus is the value most teams agree on within it.
- Three hand-made exclusions: S-IBEX filters 8 and 9; Qurit SERA filter 7 and all CT.
- A filter whose values in a file are all 0 was not submitted.
- ICC(2,1): two-way random effects, absolute agreement, single rater, with the lower
  95% bound of McGraw and Wong. Two or fewer teams give no value.

Needs NumPy and SciPy.
"""
import csv
import glob
import math
import os
import sys

import numpy as np
from scipy.stats import f as f_distribution

FILTERS = range(1, 10)
MODALITIES = ["CT", "PET", "MR"]
# Phase 2 "Metric Name" -> phase 3 feature_tag.
FEATURES = {
    "Mean": "stat_mean", "Variance": "stat_var", "Skewness": "stat_skew",
    "(Excess) kurtosis": "stat_kurt", "Median": "stat_median", "Minimum": "stat_min",
    "10th percentile": "stat_p10", "90th percentile": "stat_p90", "Maximum": "stat_max",
    "Interquartile range": "stat_iqr", "Range": "stat_range",
    "Mean absolute deviation": "stat_mad", "Robust mean absolute deviation": "stat_rmad",
    "Median absolute deviation": "stat_medad", "Coefficient of variation": "stat_cov",
    "Quartile coefficient of dispersion": "stat_qcod", "Energy": "stat_energy",
    "Root mean square": "stat_rms",
}
TAGS = list(FEATURES.values())
# The teams with phase 3 results, by folder; phase 2 columns use the same names.
TEAMS = ["CERR", "Cardiff University", "King's College London", "NCT Dresden",
         "Qurit SERA", "UCSF", "USZ", "UdeS", "Veneto Institute of Oncology"]
LAST_PHASE_2 = "20230111.csv"


def number(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return math.nan
    return value if math.isfinite(value) else math.nan


def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        first = f.readline()
        f.seek(0)
        return list(csv.DictReader(f, delimiter=";" if first.count(";") > first.count(",") else ","))


def phase_2_tolerances(folder):
    """(configuration, tag) -> a tenth of the interquartile range over perturbations."""
    out = {}
    for k in FILTERS:
        rows = read_csv(os.path.join(folder, "%d.B_perturb_features.csv" % k))
        for tag in TAGS:
            column = tag if tag in rows[0] else next(c for c in rows[0] if c.endswith("_" + tag))
            values = np.array([number(r[column]) for r in rows])
            low, high = np.percentile(values[np.isfinite(values)], [25, 75])
            out["%d.B" % k, tag] = 0.1 * (high - low)
    return out


def phase_2_valid(data):
    """(team, filter, tag) for which the team matched the phase 2 consensus."""
    rows = read_csv(os.path.join(data, "phase_2", LAST_PHASE_2))
    tolerances = phase_2_tolerances(os.path.join(data, "phase_2", "20220922_perturbations"))
    teams = [c for c in rows[0] if c not in ("Filter ID", "Metric Category", "Metric Name")]
    valid = set()
    for row in rows:
        config, name = row["Filter ID"], row["Metric Name"]
        if row["Metric Category"] != "Statistics" or not config.endswith(".B"):
            continue
        k = int(config.split(".")[0])
        if k not in FILTERS or name not in FEATURES:
            continue
        given = [(t, number(row[t])) for t in teams]
        given = [(t, x) for t, x in given if not math.isnan(x)]
        if not given:
            continue
        # Three significant digits, counted from the most common power of ten.
        powers = [int(math.floor(math.log10(abs(x)))) if x != 0 else 0 for _, x in given]
        power = min(set(powers), key=lambda p: (-powers.count(p), p))
        rounded = [(t, 10.0 ** power * float("%.3g" % (x / 10.0 ** power))) for t, x in given]
        tolerance = tolerances[config, FEATURES[name]]
        if math.isfinite(tolerance):
            scaled = round(tolerance / 10.0 ** power, 2) or 0.01
            tolerance = scaled * 10.0 ** power
        else:
            tolerance = 0.0
        values = [x for _, x in rounded]
        unique = list(dict.fromkeys(values))
        consensus = max(unique, key=lambda u: (sum(u - tolerance <= x <= u + tolerance for x in values),
                                               values.count(u)))
        valid.update((t, k, FEATURES[name]) for t, x in rounded
                     if consensus - tolerance <= x <= consensus + tolerance)
    return valid


def read_phase_3(folder):
    """An array [patient, modality, filter, feature] of one team's values, NaN if absent."""
    patients = {}
    for path in sorted(glob.glob(os.path.join(folder, "STS_*.csv"))):
        parts = os.path.basename(path)[:-4].split("_")
        rows = {r["feature_tag"]: r for r in read_csv(path) if r["family"] == "Statistics"}
        block = np.full((9, len(TAGS)), np.nan)
        for k in FILTERS:
            column = [number(rows.get(tag, {}).get("ID_%d" % k)) for tag in TAGS]
            if not all(x == 0 for x in column):
                block[k - 1] = column
        patient = int(parts[1]) - 1
        patients[patient, MODALITIES.index(parts[2])] = block
    out = np.full((51, 3, 9, len(TAGS)), np.nan)
    for (patient, modality), block in patients.items():
        out[patient, modality] = block
    return out


def load_teams(data):
    """[team, patient, modality, filter, feature] with the paper's exclusions applied."""
    valid = phase_2_valid(data)
    out = np.stack([read_phase_3(os.path.join(data, "phase_3", t)) for t in TEAMS])
    for i, team in enumerate(TEAMS):
        for k in FILTERS:
            for j, tag in enumerate(TAGS):
                if (team, k, tag) not in valid:
                    out[i, :, :, k - 1, j] = np.nan
    ibex, qurit = TEAMS.index("Veneto Institute of Oncology"), TEAMS.index("Qurit SERA")
    out[ibex, :, :, 7:9] = np.nan
    out[qurit, :, :, 6] = np.nan
    out[qurit, :, MODALITIES.index("CT")] = np.nan
    return out


def icc_lower(values):
    """Lower 95% bound of ICC(2,1) of a [team, patient] array; NaN if not defined."""
    have = np.isfinite(values)
    values = values[have.any(axis=1)][:, have.any(axis=0)]
    have = np.isfinite(values)
    k, n = values.shape
    if k <= 2 or n < 2:
        return math.nan
    if np.all(values[have] == values[have][0]):
        return 1.0
    x = np.where(have, values, 0.0)
    mu = x.sum() / have.sum()
    patient = x.sum(axis=0) / have.sum(axis=0) - mu
    team = x.sum(axis=1) / have.sum(axis=1) - mu
    error = np.where(have, values - mu - patient - team[:, None], 0.0)
    msb = (have * patient ** 2).sum() / (n - 1)
    msj = (have * team[:, None] ** 2).sum() / (k - 1)
    mse = (error ** 2).sum() / ((n - 1) * (k - 1))
    if msb == 0 and mse == 0:
        return 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        icc = (msb - mse) / (msb + (k - 1) * mse + k / n * (msj - mse))
        a = (k * icc * msj / mse + n * (1 + (k - 1) * icc) - k * icc)
        v = ((k - 1) * (n - 1) * a ** 2 /
             ((n - 1) * k ** 2 * icc ** 2 * (msj / mse) ** 2 +
              (n * (1 + (k - 1) * icc) - k * icc) ** 2))
        q = f_distribution.ppf(0.975, n - 1, v)
        low = n * (msb - q * mse) / (q * (k * msj + (k * n - k - n) * mse) + n * msb)
    if icc == 1.0 and not math.isfinite(low):
        return 1.0
    return float(low)


def lower_bounds(teams):
    """[modality, filter, feature] lower bounds from a [team, patient, ...] array."""
    out = np.full(teams.shape[2:], np.nan)
    for index in np.ndindex(out.shape):
        out[index] = icc_lower(teams[(slice(None), slice(None)) + index])
    return out


def categories(low):
    """Counts of unknown, poor, moderate, good and excellent features."""
    known = low[np.isfinite(low)]
    return {"unknown": int(low.size - known.size), "poor": int((known < 0.5).sum()),
            "moderate": int(((known >= 0.5) & (known < 0.75)).sum()),
            "good": int(((known >= 0.75) & (known < 0.9)).sum()),
            "excellent": int((known >= 0.9).sum())}


def main():
    data = sys.argv[1] if len(sys.argv) > 1 else "data"
    low = lower_bounds(load_teams(os.path.join(data, "ibsi_2_data_analysis")))
    counts = categories(low)
    reproducible = counts["good"] + counts["excellent"]
    print("features: %d; %s" % (low.size, ", ".join("%s %d" % c for c in counts.items())))
    print("lower 95%% bound of 0.75 or more: %d (the paper: 458 of 486)" % reproducible)
    return 0 if reproducible == 458 else 1


if __name__ == "__main__":
    sys.exit(main())
