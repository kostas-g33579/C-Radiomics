# Reference values: source

The `ibsi1_config_*.csv` files belong to the CT phantom (CC BY-NC 3.0,
non-commercial) and are not covered by the licence of the code; see THIRD_PARTY_NOTICES.md.

- Values: IBSI reference manual, chapter "Image features", data set "dig. phantom".
  https://ibsi.readthedocs.io/en/latest/03_Image_features.html
- Paper: Zwanenburg A. et al. The Image Biomarker Standardization Initiative.
  Radiology 2020;295(2):328-338. doi:10.1148/radiol.2020191145
- Values are given to 3 significant digits. Tolerance 0 means: match after rounding
  to 3 significant digits.
- Added so far: intensity-based statistics (18 features), checked against the page
  on 2026-12-17. Other families: add from the same page, one family per commit.
- Added: intensity histogram (23 features), from the same page on 2026-12-17.
  The web page prints 1PR8 for both the minimum and the 10th percentile. The codes
  for the 10th (GPMT) and 90th (OZ0C) percentiles follow arXiv:1612.07003.
- Added: GLCM, 3D averaged (ITBB) and 3D merged (IAZD), 25 features each, from the
  same page on 2026-12-17. Codes checked against arXiv:1612.07003.
- Added: GLRLM, 3D averaged (ITBB) and 3D merged (IAZD), 16 features each, from the
  same page on 2026-12-17. Codes checked against arXiv:1612.07003.
- Added: GLSZM, 3D (KOBO), 16 features, from the same page on 2026-12-17. The page
  gives no code for small zone emphasis; 5QRC is from arXiv:1612.07003.
- Added: GLDZM, 3D (KOBO), 16 features, from the same page on 2026-12-17. Codes
  checked against arXiv:1612.07003.
- Added: NGTDM, 3D (KOBO), 5 features, from the same page on 2026-12-17. Codes
  checked against arXiv:1612.07003.
- Added: NGLDM, 3D (KOBO), 17 features, distance 1, alpha 0, from the same page on
  2026-12-17. Codes checked against arXiv:1612.07003.

## ibsi1_config_a.csv

- IBSI 1 CT phantom, configuration A, from the same page on 2026-12-17: intensity
  statistics (18) and intensity histogram (23), with the tolerances given there.
  A tolerance shown as a dash is 0.
- Settings: https://ibsi.readthedocs.io/en/latest/05_Reference_data_sets.html

## Morphology

- 25 features in each CSV, from the same page on 2026-12-17, with the tolerances
  given there (the digital phantom has non-zero tolerances for this family). Codes
  checked against arXiv:1612.07003. Features without reference values (oriented
  bounding box, minimum volume enclosing ellipsoid) are not included.

## ibsi1_config_b.csv to ibsi1_config_e.csv

- IBSI 1 CT phantom, from the same page on 2026-12-17, extracted by script with the
  tolerances given there. Each table was matched to a feature by its position and
  accepted only if its digital phantom value equals the verified one.
- B: intensity statistics, intensity histogram, morphology (its textures are 2D).
- C, D, E: also all 3D texture families.
- Not included: configuration C, compactness 1 (SKGS). The web page shows a dash
  instead of a value (consensus "moderate"). The arXiv PDF appears to list 0.0326,
  but its table gives no clear tolerance.

## Local intensity

- 2 features per data set, digital phantom and configurations A to E, from the
  "Image features" page on 2026-12-18. All 12 pass.

## Intensity-volume histogram

- 6 values per data set (4 codes; BC2M and GBPN each have a 10% and a 90% value),
  digital phantom and configurations A to E, extracted by script from the "Image
  features" page on 2026-12-18. AUC (9CMM) has no reference values.

## 2D and 2.5D texture

- Digital phantom and configurations A and B, from the "Image features" page on
  2026-12-18, extracted by script. Each table is matched to a feature by position
  and accepted only if its 3D digital phantom value equals the verified one.

## ibsi2_phase2_*.csv

- IBSI 2 phase 2 feature values, converted from reference_values.csv of
  https://github.com/theibsi/ibsi_2_reference_data (CC0-1.0) on 2026-12-18. The
  names are those of radc; values and tolerances are unchanged. 1.A and 1.B are
  the unfiltered tests, 2.A and 2.B the mean filter, 3.A and 3.B the LoG, 4.A and 4.B the Laws kernels,
  5.A and 5.B the Gabor filter,
  6.A to 7.B the Daubechies 3 wavelet, 8.A to 9.B Simoncelli.
- Response maps (phase 1) are downloaded, not stored here.
