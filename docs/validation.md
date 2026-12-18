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
