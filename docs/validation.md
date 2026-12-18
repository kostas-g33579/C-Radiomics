# IBSI 2 validation (phase 3)

Our own comparison of `radc` with the results the IBSI teams published; not an IBSI
certification. Plan and pass rules: docs/PLAN.md, M9, committed before any comparison.

## Reproducing the paper

`scripts/validation_icc.py` gives the paper's counts from the teams' values: 458 of
486 features with a lower 95% bound of 0.75 or more, 19 below 0.50.

## Settings

Tables 6.4 and 6.5 of the manual (arXiv:2006.05470), as in
`scripts/validation_run.py`: mirror boundary for every filter; the Gabor filter is
the axial 2D one.

## Settings check on patient 1 (before the full run)

One patient, all three modalities, against the median of the teams whose values count.

- No filter, mean, Laws, Gabor and both Coiflet 3 wavelets agree with the median to
  about 1e-5 (relative).
- **LoG:** the teams form two groups that differ in the mean of the response (CT
  0.0667 or 0.0614). `radc` agrees with NCT Dresden, Qurit SERA and USZ to about six
  digits; CERR, Cardiff, King's College London, UdeS and the Veneto Institute form
  the other group. Both pass IBSI's own references. The boundary mode does not matter
  here. Nothing was changed.
- **Simoncelli:** with `periodic` padding `radc` reproduces NCT Dresden to about six
  digits; with the manual's `mirror`, which `radc` implements by padding half the image
  (docs/features.md), it lies outside the teams. So at least that team did not pad.

Decided before the full run: the pass rules apply to the settings above, unchanged.
The Simoncelli filters are also computed with periodic padding and reported as a
secondary result, chosen after seeing patient 1.

## Results (all 51 patients, 2026-12-19)

**radc does not pass all three rules.** The rules were not changed after the results.

| Feature agreement (486 features) | Nine teams | With radc added |
|---|---|---|
| Lower 95% bound of the ICC 0.75 or more | 458 | 459 |
| Below 0.50 | 19 | 20 |

| Rule | Features failing | With periodic Simoncelli (secondary) |
|---|---|---|
| a. radc's effect below every team's | 36 | 19 |
| b. Moved to a worse category | 1 | 1 |
| c. Outside 3 MAD of the teams for most patients | 137 | 50 |

![ICC lower bounds with and without radc](validation/icc.png)

Per filter (main result). "Teams" is how many of the nine have a value that counts.

| Filter | Teams | a | b | c |
|---|---|---|---|---|
| none | 8-9 | 6 | 0 | 0 |
| mean | 8-9 | 4 | 0 | 0 |
| LoG | 7-8 | 0 | 0 | 36 |
| Laws | 7-8 | 0 | 0 | 0 |
| Gabor | 7-8 | 4 | 0 | 13 |
| Coiflet 3 LHH, level 1 | 6-8 | 0 | 0 | 0 |
| Coiflet 3 HHH, level 2 | 5 | 1 | 0 | 0 |
| Simoncelli, level 1 | 1-4 | 11 | 1 | 43 |
| Simoncelli, level 2 | 2-4 | 10 | 0 | 45 |

## What the failures are

- **Simoncelli, mirror padding (88 of the c flags, most of the large a failures, the
  b failure).** radc's padding rule for mirror is its own (docs/features.md). Teams
  evidently did not pad this way: with periodic padding only 1 c flag remains. Few
  teams count here (1 to 4), so the comparison is also weak.
- **LoG (36 c flags).** The teams are split in two groups that differ mainly in the
  mean of the response; radc agrees with one of them (see the settings check). The
  median lies in the other group. Typical difference 0.35%, at most 10%.
- **Differences in the last digits (13 Gabor c flags, 14 of the a failures).** The
  teams agree with each other even more closely than radc agrees with them: the Gabor
  flags are differences of about 1e-5 of the value, and 14 of the a failures concern
  features that differ from the median by less than 1e-5. The rules as fixed count
  them.
- Of the 36 a failures, 16 have an effect less than 0.0001 below the lowest team's,
  and 7 more than 0.01 (all Simoncelli).

Per-feature numbers: validation/features.csv and validation/features_periodic.csv.
They hold ICC bounds and summaries, no team values.

## Reproducing this

    scripts/fetch_validation_data.sh
    python3 scripts/validation_icc.py data
    python3 scripts/validation_run.py build/radc --jobs 2     # about half an hour
    python3 scripts/validation_report.py data --csv features.csv

Needs NumPy and SciPy (matplotlib for `--figure`). The largest images need about 5 GB
of memory per job.
