#!/usr/bin/env python3
"""Apply the M9 pass rules (docs/PLAN.md) to the radc and team results.

usage: validation_report.py [data folder] [--periodic] [--floor R] [--csv FILE] [--figure FILE]

radc is added to the nine teams as a tenth member. --periodic takes the secondary
Simoncelli columns (docs/validation.md) for filters 8 and 9. --floor R is the post hoc
analysis, not a pass rule: differences below R of the value count as none, so the MAD
of rule c is at least R times the median, and a rule a failure is dropped if radc's
median relative difference from the team median is below R. --csv writes one summary
line per feature; it holds no team values. --figure needs matplotlib.
"""
import argparse
import csv
import os
import warnings

import numpy as np

from validation_icc import FILTERS, MODALITIES, TAGS, TEAMS, load_teams, lower_bounds, \
    number, read_csv

NAMES = {1: "none", 2: "mean", 3: "LoG", 4: "Laws", 5: "Gabor", 6: "wavelet LHH 1",
         7: "wavelet HHH 2", 8: "Simoncelli 1", 9: "Simoncelli 2"}


def load_radc(data, periodic):
    """[patient, modality, filter, feature] from <data>/radc_validation."""
    out = np.full((51, 3, 9, len(TAGS)), np.nan)
    for patient in range(51):
        for m, modality in enumerate(MODALITIES):
            name = "STS_%03d_%s.csv" % (patient + 1, "MR_T1" if modality == "MR" else modality)
            rows = {r["feature_tag"]: r for r in read_csv(os.path.join(data, "radc_validation", name))}
            for k in FILTERS:
                column = "ID_%d%s" % (k, "_periodic" if periodic and k >= 8 else "")
                out[patient, m, k - 1] = [number(rows[t][column]) for t in TAGS]
    return out


def category(low):
    """0 poor to 3 excellent; -1 if there is no bound."""
    return np.where(np.isfinite(low), np.digitize(np.nan_to_num(low), [0.5, 0.75, 0.9]), -1)


def assess(teams, radc, floor=0.0):
    """The quantities of rules a, b and c, each [modality, filter, feature]."""
    ten = np.concatenate([teams, radc[None]])
    nine_low, ten_low = lower_bounds(teams), lower_bounds(ten)
    effects = np.stack([ten_low - lower_bounds(np.delete(ten, i, axis=0))
                        for i in range(len(ten))])
    # A team with no value for a feature changes nothing by leaving and has no effect.
    present = np.isfinite(teams).any(axis=1)
    team_effects = np.where(present, effects[:-1], np.inf)
    lowest = team_effects.min(axis=0)
    radc_effect = effects[-1]
    a_fail = np.isfinite(radc_effect) & np.isfinite(lowest) & (radc_effect < lowest - 1e-12)
    b_worse = (category(nine_low) >= 0) & (category(ten_low) < category(nine_low))

    # Features with no team value give "All-NaN slice" warnings.
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        median = np.nanmedian(teams, axis=0)
        mad = np.nanmedian(np.abs(teams - median), axis=0)
        mad = np.maximum(mad, np.maximum(max(1e-6, floor) * np.abs(median), 1e-12))
        z = (radc - median) / mad
        relative = np.abs(radc - median) / np.maximum(np.abs(median), 1e-12)
        have = np.isfinite(z)
        patients = have.sum(axis=0)
        fraction = np.where(patients, (np.abs(np.where(have, z, 0)) > 3).sum(axis=0) /
                            np.maximum(patients, 1), np.nan)
        difference = np.nanmedian(np.where(have, relative, np.nan), axis=0)
    if floor:
        a_fail &= ~(difference < floor)
    return {"teams": present.sum(axis=0), "nine": nine_low, "ten": ten_low,
            "radc_effect": radc_effect, "lowest_team_effect": lowest, "a_fail": a_fail,
            "b_worse": b_worse, "flagged_fraction": fraction, "c_flag": fraction > 0.5,
            "relative_difference": difference}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("data", nargs="?", default="data")
    parser.add_argument("--periodic", action="store_true")
    parser.add_argument("--floor", type=float, default=0.0)
    parser.add_argument("--csv")
    parser.add_argument("--figure")
    arguments = parser.parse_args()
    teams = load_teams(os.path.join(arguments.data, "ibsi_2_data_analysis"))
    radc = load_radc(arguments.data, arguments.periodic)
    r = assess(teams, radc, arguments.floor)

    assessed = np.isfinite(r["ten"])
    print("radc values missing: %d of %d" % ((~np.isfinite(radc)).sum(), radc.size))
    print("features with a bound: 9 teams %d, with radc %d"
          % (np.isfinite(r["nine"]).sum(), assessed.sum()))
    for label, low in (("9 teams", r["nine"]), ("with radc", r["ten"])):
        c = category(low)
        print("  %-10s poor %d, moderate %d, good %d, excellent %d, none %d"
              % ((label,) + tuple((c == k).sum() for k in (0, 1, 2, 3, -1))))
    print("rule a, effect below every team's: %d" % r["a_fail"].sum())
    print("rule b, moved to a worse category: %d" % r["b_worse"].sum())
    print("rule c, |z| > 3 for most patients: %d" % r["c_flag"].sum())
    far = r["c_flag"] & (r["relative_difference"] > 1e-3)
    print("  of these, median difference from the team median above 0.1 %%: %d" % far.sum())

    print("\n%-15s %6s %6s %6s %6s %6s" % ("filter", "teams", "a", "b", "c", "c>0.1%"))
    for k in FILTERS:
        i = (slice(None), k - 1)
        print("%d %-13s %6s %6d %6d %6d %6d"
              % (k, NAMES[k], "%d-%d" % (r["teams"][i].min(), r["teams"][i].max()),
                 r["a_fail"][i].sum(), r["b_worse"][i].sum(), r["c_flag"][i].sum(), far[i].sum()))
    for label, mask in (("a", r["a_fail"]), ("b", r["b_worse"])):
        for m, k, j in zip(*np.nonzero(mask)):
            print("rule %s: %-3s filter %d %-9s teams %d, bound %.4f -> %.4f, effect %.4f vs %.4f, "
                  "median difference %.3g"
                  % (label, MODALITIES[m], k + 1, TAGS[j][5:], r["teams"][m, k, j],
                     r["nine"][m, k, j], r["ten"][m, k, j], r["radc_effect"][m, k, j],
                     r["lowest_team_effect"][m, k, j], r["relative_difference"][m, k, j]))

    if arguments.csv:
        with open(arguments.csv, "w", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(["modality", "filter", "feature", *r])
            for m, k, j in np.ndindex(r["ten"].shape):
                writer.writerow([MODALITIES[m], k + 1, TAGS[j][5:]] +
                                ["%.6g" % r[key][m, k, j] for key in r])
    if arguments.figure:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plot
        figure, axes = plot.subplots(1, 3, figsize=(10, 3.6), sharex=True, sharey=True)
        for m, axis in enumerate(axes):
            axis.plot([0, 1], [0, 1], color="0.7", linewidth=1)
            axis.scatter(r["nine"][m].ravel(), r["ten"][m].ravel(), s=9)
            axis.set_title(MODALITIES[m])
            axis.set_xlabel("ICC lower bound, 9 teams")
        axes[0].set_ylabel("with radc added")
        figure.tight_layout()
        figure.savefig(arguments.figure, dpi=130)


if __name__ == "__main__":
    main()
