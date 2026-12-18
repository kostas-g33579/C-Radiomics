# C_Radiomics: project plan

## 1. Goal

A small C11 library and CLI that calculates radiomics features exactly as the
Image Biomarker Standardisation Initiative (IBSI) defines them, and proves it with
automatic tests against the IBSI reference values.

Portfolio value: precise numerical C code, a published standard, reproducible tests,
and a later comparison with PyRadiomics (the tool used in the author's MSc thesis).

## 2. Scope

In scope (v1):
- Read 3D NIfTI-1 images and masks (.nii, .nii.gz).
- Feature families, in this order: intensity-based statistics, intensity histogram,
  GLCM (3D), GLRLM (3D), GLSZM, GLDZM, NGTDM, NGLDM, morphology.
- CLI that writes one CSV row per feature: family, feature, IBSI code, value.
- Tests against the IBSI 1 digital phantom.

Out of scope (v1):
- Image filters (IBSI 2) until M8.
- Features without IBSI reference values (oriented bounding box, minimum volume
  ellipsoid, area under the intensity-volume curve).
- DICOM input. NIfTI only.
- GPU code.

## 3. Environment

- Windows 11 PC, WSL2 Ubuntu, or any Linux.
  Note: in WSL, builds on the Windows drives (/mnt/c) are slower than on the WSL file
  system.
- Packages: `sudo apt install build-essential cmake ninja-build zlib1g-dev python3 git`
- Build: `cmake -S . -B build -G Ninja && cmake --build build`
- Test: `scripts/fetch_ibsi_data.sh` once, then `ctest --test-dir build --output-on-failure`

## 4. Architecture

    include/radc/        public headers (API)
      image.h            radc_image struct, NIfTI read, ROI extraction
      intensity.h        intensity statistics
      ...                one header per feature family
    src/                 one .c file per header
    apps/radc.c          CLI: radc <image> <mask> [--family NAME]
                       [--bin-number N |
                        --bin-size W (--bin-min M | --bin-min-roi)]
                       [--round-intensities] [--reseg-min A] [--reseg-max B]
                       [--reseg-sigma K] [--interpolate-2d S | --interpolate-3d S
                       --interpolation M] > out.csv   (full list: docs/cli.md)
    tests/
      reference/         IBSI reference CSV + SOURCE.md
      compare_reference.py   runs the CLI, compares with the CSV, exit 1 on any fail
      unit/              (optional) C unit tests for helpers (percentile, matrices)
    scripts/             data download, helpers
    bench/               M6: PyRadiomics comparison (Python)
    python/              M6: Python bindings
    docs/                this plan, feature notes

Design rules:
- C11, no dependency except zlib and libm.
- Image data in double, x fastest (NIfTI order), scaling (scl_slope, scl_inter)
  applied at read time.
- Library functions do not print and do not exit. They return 0 or -1 and write
  an error message into a caller buffer.
- One struct per feature family, fields named after the feature, IBSI code in a
  short comment.
- CLI prints values with %.10g. Rounding happens only in the test script.
- No default discretisation (IBSI defines none). Without a bin option the CLI names
  the skipped families on stderr.
- Fixed bin size needs an explicit lower bound: --bin-min M or --bin-min-roi.
- The discretisation settings used are written to stderr. stdout holds only the CSV.
- A texture family over --max-levels (default 4096) is skipped with a reason on stderr;
  the others are written and the exit status is 3.

## 5. IBSI digital phantom: facts for the tests

Checked on 2026-12-17 in https://github.com/theibsi/data_sets and
https://ibsi.readthedocs.io/en/latest/05_Reference_data_sets.html
- Files: nifti/image/phantom.nii.gz and nifti/mask/mask.nii.gz.
  Do not use the DICOM version: its mask is deprecated (wrong spacing).
- Size 5 x 4 x 4 voxels, datatype int16, spacing 2.0 x 2.0 x 2.0 mm, vox_offset 352.
- Grey levels 2 and 5 are absent; 1 is the lowest and 6 the highest in the ROI.
- No image processing before features. Discretisation: fixed bin size 1 or fixed
  bin number 6; both leave the phantom unchanged.
- GLCM: symmetric, Chebyshev distance 1.
- Morphological and intensity masks are identical.
- License: CC BY 4.0 (cite Zwanenburg et al., arXiv:1612.07003).

## 6. Milestones

Mark a task done with [x] in this file when its test passes.

### M0. Skeleton and build
- [x] CMakeLists.txt: library `radc`, executable `radc`, warnings -Wall -Wextra -Wpedantic,
      CTest test that runs tests/compare_reference.py.
- [x] LICENSE (MIT), README with build steps.
- [x] tests/compare_reference.py: stdlib only. Arguments --radc --image --mask
      --reference [--family]. Compare by family and IBSI code. Match rule: equal after rounding
      both to 3 significant digits, or |diff| <= tolerance. Print a table with
      code, expected, got, PASS/FAIL. Report reference codes missing from the output
      as FAIL.
Done when: empty CLI builds, and the test runs and reports all features as missing.

### M1. NIfTI reader and intensity statistics (18 features)
- [x] src/nifti_io.c: NIfTI-1 single file (magic "n+1"), both byte orders,
      datatypes uint8/int8/int16/uint16/int32/uint32/float32/float64, skip extensions
      up to vox_offset, apply scl_slope/scl_inter (slope 0 = no scaling), read via
      zlib gzread (this reads .nii and .nii.gz). Reject 4D with nt > 1.
- [x] src/roi.c: voxel values where mask > 0.5; error on size mismatch or empty ROI.
- [x] src/intensity.c: the 18 features in tests/reference/ibsi1_digital_phantom.csv.
      Definitions to check in the IBSI manual before coding:
      - variance, skewness, kurtosis use biased moments (divide by N);
        kurtosis is excess kurtosis (minus 3); if variance is 0, skewness = kurtosis = 0.
      - percentile method: linear interpolation (NumPy default). IBSI prescribes none;
        on the phantom, nearest rank gives the same values.
      - robust MAD uses only values between P10 and P90 (inclusive).
      - median absolute deviation (N72L) is the mean of |x - median|.
Done when: all 18 intensity features PASS on the digital phantom.

### M2. Intensity histogram features
- [x] Discretisation module: fixed bin number (FBN) and fixed bin size (FBS).
- [x] Intensity histogram family: add its reference rows to the CSV first.
Done when: all IH features with reference values PASS.

### M3. Texture matrices, 3D
- [x] GLCM: 13 directions, distance 1, symmetric. Two aggregation methods first:
      "3D averaged" and "3D merged". Add reference rows per method.
- [x] GLRLM: same aggregation methods.
- [x] GLSZM (26-connectivity).
- [x] GLDZM.
- [x] NGTDM.
- [x] NGLDM.
Done when: each family PASS before the next one starts.

### M3b. IBSI CT configuration A: first IBSI-referenced test of discretisation
The digital phantom is unchanged by both discretisation methods, so it does not
test the binning. Configuration A: 2D, no interpolation, re-segmentation
-500..400 HU, no outlier filtering, FBS 25 HU.
Source: https://ibsi.readthedocs.io/en/latest/05_Reference_data_sets.html
- [x] Fetch script for the IBSI 1 CT phantom (NIfTI image and GTV-1 mask). Convert
      to at least 32-bit float and round to the nearest integer, as IBSI requires.
- [x] Range re-segmentation of the intensity mask (bounds included). GLDZM keeps
      taking its distances from the morphological mask. With fixed bin
      size, decide N_g as below.
- [x] One N_g for the intensity histogram and the GLCM. Before comparing, print the
      bin of the ROI maximum and the bin of the upper range bound.
      - If they differ: test both rules against the config A reference values, keep
        the one that passes, and record the codes in docs/features.md.
      - If they are equal: inconclusive. Use the highest bin in the ROI and mark it
        in docs/features.md as not proven by IBSI data.
      - If both fail: check re-segmentation and 2D handling before changing N_g.
      Note: by Q3RU the bound 400 HU is in bin floor(900 / 25) + 1 = 37. 36 is the
      number of whole 25 HU intervals, and the config A reference for 3NCY.
- [x] Reference rows for config A with their tolerances: intensity statistics and
      intensity histogram. Keep them apart from the digital phantom rows.
- Texture features of config A are aggregated in 2D and are not part of this step.
Result: all 41 pass. N_g: both rules pass, so the highest ROI bin is used, marked
as not proven (docs/features.md).
Done when: the config A intensity statistics and intensity histogram features PASS
with --bin-size 25 --bin-min -500.

### M4. Morphology
- [x] Mesh from the mask (marching cubes), volume, surface area, then the shape
      features that depend on them. Check the mesh method in the IBSI manual first;
      morphology values depend on it.
Result: the 25 features with reference values pass on the digital phantom and on
config A (command reference: docs/cli.md).
Later: run the pair loop of Moran's I and Geary's C in parallel with OpenMP.
Done when: morphology features with reference values PASS.

### M5. CT phantom configurations (optional)
- [x] Interpolation (trilinear, cubic spline; 2D and 3D) and intensity outlier
      filtering, checked against SciPy where possible.
- [x] Config B: intensity statistics, intensity histogram, morphology.
- [x] Config C, D, E: the same and all 3D texture families.
- Not done: 2D texture values of A and B.
Result: B 66 of 66, C 201 of 201, D and E 202 of 202.
Done when: the reference values of B to E that apply to the implemented methods PASS.

### M6. Python bindings and PyRadiomics comparison
- [x] Python bindings: ctypes (python/radc.py, docs/python.md).
- [x] bench/: run both tools on public BraTS cases, compare values and time.
      Document where they differ and why (for example PyRadiomics kurtosis is not
      excess kurtosis).
Done when: a table and a figure in README.

### M7. IBSI 1 completion
Status of every IBSI 1 family and aggregation method (IBSI codes in brackets):
- [x] Morphology, 3D: the 25 features with reference values.
- [x] Local intensity: local and global intensity peak.
- [x] Intensity statistics, 3D.
- [x] Intensity histogram, 3D.
- [x] Intensity-volume histogram (6 values; AUC has no reference values).
- [x] GLCM and GLRLM, 3D averaged (ITBB) and 3D merged (IAZD).
- [x] GLCM and GLRLM, 2D averaged (BTW3) and 2D slice-merged (SUJT).
- [x] GLCM and GLRLM, 2.5D direction-merged (JJUI) and 2.5D merged (ZW7Z).
- [x] GLSZM, GLDZM, NGTDM, NGLDM, 3D (KOBO).
- [x] GLSZM, GLDZM, NGTDM, NGLDM, 2D (8QNN) and 2.5D (62GR).

Order: local intensity, intensity-volume histogram, 2D, 2.5D. Reference rows first,
one family per commit. Test against the digital phantom and configurations A to E
(the 2D and 2.5D values are those of A and B).
Result (2026-12-18): all 1803 reference values of the feature chapter pass.
Note: the 2D and 2.5D methods of all six texture families went into one commit, not
one per family. From M8, keep one family per commit.
Done when: every family and method with reference values PASS.

### M8. IBSI 2 convolutional filters
Done 2026-12-18; released as v0.2.0.
Manual: arXiv:2006.05470. Paper: Whybra P. et al., Radiology 2024;310:e231319.

Sources and licences (found 2026-12-17, to be confirmed in the first task):
- Reference response maps (phase 1) and feature values (phase 2):
  https://github.com/theibsi/ibsi_2_reference_data, CC0-1.0.
- IBSI 2 digital phantoms: theibsi/data_sets, ibsi_2_digital_phantom, CC BY 4.0.
- IBSI 2 CT phantom: theibsi/data_sets, ibsi_2_ct_radiomics_phantom, CC BY-NC 3.0
  (non-commercial).

Decisions (2026-12-18):
- Filters have no defaults: filter, its parameters and the padding mode are all
  required. One filter per CLI run.
- --write-response saves the filtered image as NIfTI-1 with the geometry of the
  input; float32 by default, float64 on request.
- A filter is done when all its phase 1 response maps PASS and all phase 2 reference
  values that exist PASS (a missing value is not a failure).
- Phase 1 match criterion, from the manual (section 7.1): every voxel differs from
  the reference map by at most 1% of that map's intensity range.

Tasks, in this order, one filter family per commit:
- [x] Record the sources and licences above (tests/reference/SOURCE.md,
      THIRD_PARTY_NOTICES.md) and extend the fetch script.
- [x] NIfTI writer and --write-response, with a round-trip test (our reader and
      nibabel).
- [x] Mean filter: 5 of 5 phase 1 maps, phase 2 values 2.A and 2.B (and 1.A, 1.B
      without a filter, which test the preparation).
- [x] Laplacian of Gaussian: 3 of 3 phase 1 maps, phase 2 values 3.A and 3.B; dense
      reference and separable version.
- [x] Separable wavelets, including decomposed: phase 1 maps 5.a.1 to 7.a.2, phase 2
      values 6.A to 7.B.
- [x] Laws kernels: phase 1 maps 3.a.1 to 3.c.3, phase 2 values 4.A and 4.B.
- [x] FFT step, before Gabor (decided 2026-12-18): the manual's Gabor kernel is as
      large as the image, and Simoncelli needs an FFT anyway. pocketfft (BSD-3-Clause,
      THIRD_PARTY_NOTICES.md). Forward and inverse tested against NumPy on random 3D
      arrays, sizes that are not powers of 2 included. FFT convolution: pad with the
      --boundary mode by half the kernel width, zero-pad, crop; tested equal to
      direct convolution for every mode.
- [x] Gabor: maps 4.a.1 to 4.b.2 and values 5.A and 5.B. Direct filtering first, as the reference, then the FFT path; both must
      agree within floating-point error on all phase 1 phantoms and boundary modes.
      FFT is used by default; direct stays for tests only. Timing of both in README.
- [x] Non-separable wavelets (Simoncelli), in the frequency domain as the manual
      implements them: maps 8.a.1 to 8.a.3, values 8.A to 9.B, all with periodic padding.
- [x] Riesz transform, of LoG and Simoncelli: maps 9.a, 9.b.1 and 10.b.1. There are
      no phase 2 values: "phase 1 verified only". Padding for Simoncelli: half the
      image size, for every Fourier-domain filter and non-periodic mode (decided
      2026-12-18).

### M9. Validation
IBSI 2 phase 3 (manual arXiv:2006.05470 section 6.3, tables 6.4 and 6.5; Whybra et
al., Radiology 2024;310:e231319): 51 soft-tissue sarcoma patients, CT, PET and T1w MR,
9 filter settings, 18 intensity statistics, 486 features. It measures agreement
between teams, not against reference values. Our own comparison, not a certification.

Sources (found 2026-12-19):
- Images and masks: theibsi/data_sets, ibsi_validation, CC BY 3.0, about 300 MB
  (NIfTI); cite as its README says.
- Team results: https://github.com/theibsi/ibsi_2_data_analysis, results/phase_3,
  commit fde70ca (the one the paper names), 9 teams. That repository has no licence:
  team values are downloaded when needed and never committed. Filter settings 7 to 9
  were not submitted by every team.

This plan and the pass rules are committed before any comparison is run.

Tasks, in this order:
- [x] Coiflet 3, coefficients from PyWavelets with attribution; unit test: exactly
      equal to the PyWavelets filter bank.
- [x] Fetch script for the images and for the team results at the pinned commit
      (scripts/fetch_validation_data.sh).
- [x] Reproduce the paper first (done 2026-12-19, scripts/validation_icc.py: 458 of
      486, and 19 below 0.50, as the paper says): the ICC of the 9 teams must give 458 of 486 features
      with a lower 95% bound above 0.75. Take the ICC form (ICC(2,1) or ICC(2,k)) and
      the handling of missing teams from their code or paper; do not copy the code. If
      the count is not reproduced, stop and report.
- [x] Settings check: one patient per modality against the team median. If a
      difference is systematic, find the teams' settings and document them; do not
      tune.
- [x] Run all 51 patients x 3 modalities; publish only our summary tables and figures.
      Result 2026-12-19 (docs/validation.md): radc does not pass all three rules
      (a 36, b 1, c 137 features).

Pass rules, fixed before the results (2026-12-19):
- a. Leave one out, per feature, among ten members (radc and the nine teams): the
  effect of a member is the ICC lower 95% bound with all ten minus the bound without
  that member. radc fails a feature if its effect is below the lowest effect of the
  nine teams. Helping more than any team is not a failure.
- b. No feature moves to a worse category when radc is added to the nine teams
  (categories of the paper: below 0.50, 0.50 to 0.75, 0.75 to 0.90, above 0.90).
- c. Systematic error: z = (radc - team median) / team MAD per feature and patient;
  MAD is the unscaled median absolute deviation from the median, taken as at least
  1e-6 of the size of the median (and at least 1e-12). A feature is flagged if
  |z| > 3 for more than half of the patients that have team values.
- Missing team values are handled as in the paper's method.

## 7. Testing rules

- Every feature family adds its reference rows to the CSV in the same commit as
  its code, with the source in tests/reference/SOURCE.md.
- Never change a reference value to make a test pass.
- Golden files (tests/golden/) hold the full CSV for both phantoms. Update one only
  on purpose, in the same commit as its cause, with the reason in the commit message.
- Valgrind or AddressSanitizer run on the phantom before each milestone is closed:
  `cmake -B build-asan -DCMAKE_C_FLAGS="-fsanitize=address,undefined -g"`

## 8. Git and GitHub

- Small commits, one topic each. Message style: "intensity: add robust MAD (1128)".
- Make the repo public after M1 passes, with the PASS table in the README.
- Later: GitHub Actions workflow (Ubuntu, build + ctest).

## 9. Open decisions

- License: BSD-3-Clause for the code from 0.4.0 (decided 2026-12-18; MIT up to
  0.2.0, AGPL-3.0-or-later for 0.3.0). Data stays under its own licences, not
  committed.
- Project name: decided, C_Radiomics.
- Python binding method: decided, ctypes (standard library, no build step for the
  wrapper). CMake builds libradc.so; one flat C function (include/radc/bindings.h)
  takes arrays and plain settings and returns values with family, name and IBSI
  code. No struct crosses the boundary.

## 10. References

- Zwanenburg A, et al. The Image Biomarker Standardization Initiative.
  Radiology 2020;295:328-338. doi:10.1148/radiol.2020191145
- Zwanenburg A, Leger S, Vallieres M, Lock S. Image biomarker standardisation
  initiative, reference manual. arXiv:1612.07003
- IBSI documentation: https://ibsi.readthedocs.io
- IBSI data sets: https://github.com/theibsi/data_sets
- NIfTI-1 format: https://nifti.nimh.nih.gov/nifti-1
- van Griethuysen JJM, et al. Computational Radiomics System to Decode the
  Radiographic Phenotype (PyRadiomics). Cancer Research 2017;77(21):e104-e107.
  doi:10.1158/0008-5472.CAN-17-0339
