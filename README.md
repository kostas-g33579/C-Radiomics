# C_Radiomics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25393998.svg)](https://doi.org/10.5281/zenodo.25393998)

A C11 library and command-line tool that calculates radiomics features as defined by
the Image Biomarker Standardisation Initiative (IBSI), with automatic tests against
the IBSI reference values.

Status: every IBSI 1 feature that has a reference value is implemented, in every
aggregation method, and passes, and so do the IBSI 2 filter references. See
[IBSI 1 coverage](#ibsi-1-coverage) and [IBSI 2 coverage](#ibsi-2-coverage).
License: BSD 3-Clause (LICENSE), for the
code; see [License](#license). The CT phantom reference values and golden file are for
non-commercial use only (CC BY-NC 3.0); see THIRD_PARTY_NOTICES.md.

## IBSI 1 coverage

All 1803 reference values of the IBSI reference manual's feature chapter pass:

| Data set | Preparation | Reference values |
|---|---|---|
| Digital phantom | none | 482 |
| CT phantom, configuration A | 2D, -500..400 HU, 25 HU bins | 346 |
| CT phantom, configuration B | 2D, 2 mm, -500..400 HU, 32 bins | 346 |
| CT phantom, configuration C | 3D, 2 mm, -1000..400 HU, 25 HU bins | 209 |
| CT phantom, configuration D | 3D, 2 mm, 3 sigma, 32 bins | 210 |
| CT phantom, configuration E | 3D, 2 mm cubic spline, -1000..400 HU and 3 sigma, 32 bins | 210 |

Feature families: morphology, local intensity, intensity statistics, intensity
histogram, intensity-volume histogram, GLCM, GLRLM, GLSZM, GLDZM, NGTDM and NGLDM.
Aggregation: 2D, 2.5D and 3D, averaged and merged.

What this does and does not say:

- A value passes if it equals the reference to 3 significant digits or lies within
  the IBSI tolerance.
- This is our own test against the published values. IBSI does not certify software.
- Features without a reference value are not implemented: oriented minimum bounding
  box, minimum volume enclosing ellipsoid, area under the intensity-volume curve.
- One value is missing from the page (configuration C, compactness 1).
- The convolutional filters of IBSI 2 are listed separately, below.

## IBSI 2 coverage

All 33 reference response maps of the digital phantoms (phase 1) and all 323
reference feature values of the CT phantom (phase 2) pass:

| Filter | Phase 1 maps | Phase 2 tests |
|---|---|---|
| none (preparation) | | 1.A, 1.B |
| Mean | 5 | 2.A, 2.B |
| Laplacian of Gaussian | 3 | 3.A, 3.B |
| Laws kernels | 9 | 4.A, 4.B |
| Gabor | 4 | 5.A, 5.B |
| Separable wavelets | 6 | 6.A to 7.B |
| Simoncelli | 3 | 8.A to 9.B |
| Riesz transform: **phase 1 verified only** | 3 | none published |

Limits, detailed in docs/features.md:

- The Simoncelli frequency grid follows the reference maps, not the manual's text.
  Map 8.a.1 passes with a larger difference than the others, for a reason not found.
- Non-periodic padding of Fourier-domain filters is our own rule. For Simoncelli
  alone it is verified only through 10.b.1.
- Riesz filter steering is not offered. As above, this is our own test, not a
  certification.

## License

Copyright (c) 2026 Konstantinos Plomaritis

BSD 3-Clause: you may use, change and redistribute the code, also commercially and in
closed products, if you keep the copyright notice and license text and do not use the
author's name to endorse your product. See the [license text](https://github.com/kostas-g33579/C-Radiomics/blob/main/LICENSE).

Earlier versions stay available under their licenses: up to 0.2.0 MIT, 0.3.0
AGPL-3.0-or-later.
Third-party code and data keep their own licenses: THIRD_PARTY_NOTICES.md.

## Install with pip (Linux x86_64)

    pip install radc

gives the `radc` command and the Python module (`import radc`), with NumPy.

From Python, with images read by [nibabel](https://nipy.org/nibabel/)
(`pip install nibabel`):

```python
import nibabel as nib
import radc

image = nib.load("image.nii.gz")
mask = nib.load("mask.nii.gz")
result = radc.compute(image.get_fdata(), mask.get_fdata(),
                      spacing=image.header.get_zooms()[:3],
                      bin_number=32)

print(result.value("intensity_statistics", "mean"))
for feature in result.features[:5]:
    print(feature.family, feature.name, feature.code, feature.value)
```

The same from the shell:

    radc image.nii.gz mask.nii.gz --bin-number 32 > features.csv

Bin settings have no default. More in
[docs/python.md](https://github.com/kostas-g33579/C-Radiomics/blob/main/docs/python.md) and
[docs/cli.md](https://github.com/kostas-g33579/C-Radiomics/blob/main/docs/cli.md).

## Download (Linux x86_64)

Each [release](https://github.com/kostas-g33579/C-Radiomics/releases) from 0.4.0 has an
archive and its SHA-256 checksum:

    sha256sum -c c-radiomics-<version>-linux-x86_64.tar.gz.sha256
    tar -xzf c-radiomics-<version>-linux-x86_64.tar.gz
    c-radiomics-<version>-linux-x86_64/bin/radc --help

- `bin/radc` is linked statically and needs nothing installed.
- `lib/libradc.so` and `python/radc.py` (needs NumPy) are built on Ubuntu 22.04 and
  need that system's C library (glibc 2.35) or a newer one, and zlib.
- `lib/libradc.a` with `include/` is for C programs; link with `-lradc -lz -lm`.

## IBSI 2 validation phase

Our comparison with the nine teams of the IBSI 2 validation study (51 patients, CT, PET
and MR): adding radc leaves the number of reproducible features about the same (459 of
486; 458 for the teams alone), but radc **did not pass all the rules we set in advance**,
mainly through its mirror padding of the Simoncelli filter and a LoG variant on which
the teams themselves are split. Details: [docs/validation.md](https://github.com/kostas-g33579/C-Radiomics/blob/main/docs/validation.md).

## Build (Linux / WSL2)

    sudo apt install build-essential cmake ninja-build zlib1g-dev python3
    sudo apt install python3-numpy python3-scipy python3-nibabel python3-pywt    # optional: Python use and tests
    cmake -S . -B build -G Ninja
    cmake --build build
    scripts/fetch_ibsi_data.sh
    ctest --test-dir build --output-on-failure

## Usage

    build/radc --help
    build/radc <image> <mask> > out.csv
    build/radc <image> <mask> --bin-number 32 > out.csv
    build/radc <image> <mask> --bin-size 25 --bin-min -500 > out.csv
    build/radc <image> <mask> --bin-size 25 --bin-min-roi > out.csv

Histogram and texture features need discretised intensities. There is no default method or bin
number, because IBSI defines none and the best choice depends on the modality.
Without a bin option, those families are skipped and named on stderr.
Texture features are aggregated in 3D by default. `--texture 2d`, `2.5d` or `all`
adds or selects the slice-wise methods, and `--family` writes one family only; all
names are in [docs/cli.md](https://github.com/kostas-g33579/C-Radiomics/blob/main/docs/cli.md). The CSV appends the IBSI aggregation code to
texture families, as in `glcm_3d_merged/IAZD`.

Local intensity is computed without any option, and so is the intensity-volume
histogram for integer intensities; for other values give `--ivh-bin-size` or
`--ivh-bin-number`.

**For MRI and other arbitrary units, set `--ivh-bin-number` (IBSI suggests 1000) or
`--ivh-bin-size` on purpose.** MRI files often hold integers, and without an option
those are used directly, as if they were calibrated values.

`--bin-size` needs a lower bound: `--bin-min M`, a set value (IBSI strongly
recommends one, for example -500 HU for CT or 0 SUV for PET), or `--bin-min-roi`,
the lowest intensity in the ROI. The settings used are written to stderr; report
them with the results. The CSV on stdout holds only the features.

`--reseg-min A` and `--reseg-max B` keep only voxels with intensity in the range
(bounds included) in the intensity mask, and `--round-intensities` rounds values to
integers first. Both are reported on stderr. IBSI CT configuration A:

    build/radc <image> <mask> --round-intensities --reseg-min -500 --reseg-max 400 \
        --bin-size 25 --bin-min -500 --max-pair-voxels 200000 > out.csv

`--max-levels N` limits the grey levels of all texture families (default 4096). It guards
against configuration errors, such as a bin size that is too small, not against
running out of memory: the GLCM matrix takes N x N x 8 bytes (128 MiB at 4096, 2 GiB
at 16384), and a raised limit is not checked against the memory available. Over the
limit, those families are skipped with a reason on stderr and the other
families are still written.

When the ROI lies in a single slice, the direction-based families, GLCM and GLRLM,
get a note on stderr and their values are written unchanged. In GLRLM, runs of length
1 along the through-plane directions dominate. GLCM leaves those directions out, as
they have no voxel pairs.

`--max-pair-voxels N` (default 20000) limits Moran's I and Geary's C, which compare
every pair of voxels, so their time grows with the square of the ROI size (about 9 s
for 115,000 voxels). Above the limit these two features are `nan`, with a note on
stderr, the other morphology features are computed, and the exit status is 3. Raise
the limit to compute them.

Exit status: 0 complete, 1 error, 2 wrong usage, 3 partial result (a family or
a feature was left out because of a failure or a limit).

All options, output and exit statuses: [docs/cli.md](https://github.com/kostas-g33579/C-Radiomics/blob/main/docs/cli.md). Use from Python
(NumPy arrays): [docs/python.md](https://github.com/kostas-g33579/C-Radiomics/blob/main/docs/python.md).

## Results on the IBSI 1 digital phantom

The tables below list the 3D families first implemented. All 482 values, including
local intensity, the intensity-volume histogram and 2D and 2.5D texture, are in
`tests/reference/ibsi1_digital_phantom.csv`.

Intensity-based statistics:

| IBSI code | Feature | Reference | Result |
|---|---|---|---|
| Q4LE | mean | 2.15 | PASS |
| ECT3 | variance | 3.05 | PASS |
| KE2A | skewness | 1.08 | PASS |
| IPH6 | excess kurtosis | -0.355 | PASS |
| Y12H | median | 1 | PASS |
| 1GSF | minimum | 1 | PASS |
| QG58 | p10 | 1 | PASS |
| 8DWT | p90 | 4 | PASS |
| 84IY | maximum | 6 | PASS |
| SALO | interquartile range | 3 | PASS |
| 2OJQ | range | 5 | PASS |
| 4FUA | mean absolute deviation | 1.55 | PASS |
| 1128 | robust mean absolute deviation | 1.11 | PASS |
| N72L | median absolute deviation | 1.15 | PASS |
| 7TET | coefficient of variation | 0.812 | PASS |
| 9S40 | quartile coefficient of dispersion | 0.6 | PASS |
| N8CA | energy | 567 | PASS |
| 5ZWQ | root mean square | 2.77 | PASS |

Intensity histogram:

| IBSI code | Feature | Reference | Result |
|---|---|---|---|
| X6K6 | mean | 2.15 | PASS |
| CH89 | variance | 3.05 | PASS |
| 88K1 | skewness | 1.08 | PASS |
| C3I7 | excess kurtosis | -0.355 | PASS |
| WIFQ | median | 1 | PASS |
| 1PR8 | minimum | 1 | PASS |
| GPMT | p10 | 1 | PASS |
| OZ0C | p90 | 4 | PASS |
| 3NCY | maximum | 6 | PASS |
| AMMC | mode | 1 | PASS |
| WR0O | interquartile range | 3 | PASS |
| 5Z3W | range | 5 | PASS |
| D2ZX | mean absolute deviation | 1.55 | PASS |
| WRZB | robust mean absolute deviation | 1.11 | PASS |
| 4RNL | median absolute deviation | 1.15 | PASS |
| CWYJ | coefficient of variation | 0.812 | PASS |
| SLWD | quartile coefficient of dispersion | 0.6 | PASS |
| TLU2 | entropy | 1.27 | PASS |
| BJ5W | uniformity | 0.512 | PASS |
| 12CE | maximum histogram gradient | 8 | PASS |
| 8E6O | maximum histogram gradient intensity | 3 | PASS |
| VQB3 | minimum histogram gradient | -50 | PASS |
| RHQZ | minimum histogram gradient intensity | 1 | PASS |

GLCM, 3D:

| IBSI code | Feature | Averaged | Merged | Result |
|---|---|---|---|---|
| GYBY | joint maximum | 0.503 | 0.509 | PASS |
| 60VM | joint average | 2.14 | 2.15 | PASS |
| UR99 | joint variance | 3.1 | 3.13 | PASS |
| TU9B | joint entropy | 2.4 | 2.57 | PASS |
| TF7R | difference average | 1.43 | 1.38 | PASS |
| D3YU | difference variance | 3.06 | 3.21 | PASS |
| NTRS | difference entropy | 1.56 | 1.64 | PASS |
| ZGXS | sum average | 4.29 | 4.3 | PASS |
| OEEB | sum variance | 7.07 | 7.41 | PASS |
| P6QZ | sum entropy | 1.92 | 2.11 | PASS |
| 8ZQL | angular second moment | 0.303 | 0.291 | PASS |
| ACUI | contrast | 5.32 | 5.12 | PASS |
| 8S9J | dissimilarity | 1.43 | 1.38 | PASS |
| IB1Z | inverse difference | 0.677 | 0.688 | PASS |
| NDRX | normalised inverse difference | 0.851 | 0.856 | PASS |
| WF0Z | inverse difference moment | 0.618 | 0.631 | PASS |
| 1QCO | normalised inverse difference moment | 0.898 | 0.902 | PASS |
| E8JP | inverse variance | 0.0604 | 0.0574 | PASS |
| NI2N | correlation | 0.157 | 0.183 | PASS |
| QWB0 | autocorrelation | 5.06 | 5.19 | PASS |
| DG8W | cluster tendency | 7.07 | 7.41 | PASS |
| 7NFM | cluster shade | 16.6 | 17.4 | PASS |
| AE86 | cluster prominence | 145 | 147 | PASS |
| R8DG | information correlation 1 | -0.157 | -0.0288 | PASS |
| JN9H | information correlation 2 | 0.52 | 0.269 | PASS |

GLRLM, 3D:

| IBSI code | Feature | Averaged | Merged | Result |
|---|---|---|---|---|
| 22OV | short runs emphasis | 0.705 | 0.729 | PASS |
| W4KF | long runs emphasis | 3.06 | 2.76 | PASS |
| V3SW | low grey level run emphasis | 0.603 | 0.607 | PASS |
| G3QZ | high grey level run emphasis | 9.7 | 9.64 | PASS |
| HTZT | short run low grey level emphasis | 0.352 | 0.372 | PASS |
| GD3A | short run high grey level emphasis | 8.54 | 8.67 | PASS |
| IVPO | long run low grey level emphasis | 2.39 | 2.16 | PASS |
| 3KUM | long run high grey level emphasis | 17.6 | 15.6 | PASS |
| R5YN | grey level non uniformity | 21.8 | 281 | PASS |
| OVBL | normalised grey level non uniformity | 0.43 | 0.43 | PASS |
| W92Y | run length non uniformity | 26.9 | 328 | PASS |
| IC23 | normalised run length non uniformity | 0.513 | 0.501 | PASS |
| 9ZK5 | run percentage | 0.68 | 0.68 | PASS |
| 8CE5 | grey level variance | 3.46 | 3.48 | PASS |
| SXLW | run length variance | 0.574 | 0.598 | PASS |
| HJ9O | run entropy | 2.43 | 2.62 | PASS |

GLSZM, 3D:

| IBSI code | Feature | Reference | Result |
|---|---|---|---|
| 5QRC | small zone emphasis | 0.255 | PASS |
| 48P8 | large zone emphasis | 550 | PASS |
| XMSY | low grey level zone emphasis | 0.253 | PASS |
| 5GN9 | high grey level zone emphasis | 15.6 | PASS |
| 5RAI | small zone low grey level emphasis | 0.0256 | PASS |
| HW1V | small zone high grey level emphasis | 2.76 | PASS |
| YH51 | large zone low grey level emphasis | 503 | PASS |
| J17V | large zone high grey level emphasis | 1490 | PASS |
| JNSA | grey level non uniformity | 1.4 | PASS |
| Y1RO | normalised grey level non uniformity | 0.28 | PASS |
| 4JP3 | zone size non uniformity | 1 | PASS |
| VB3A | normalised zone size non uniformity | 0.2 | PASS |
| P30P | zone percentage | 0.0676 | PASS |
| BYLV | grey level variance | 2.64 | PASS |
| 3NSA | zone size variance | 331 | PASS |
| GU8N | zone size entropy | 2.32 | PASS |

GLDZM, 3D (all zones of the phantom are at distance 1; unit tests cover other
distances):

| IBSI code | Feature | Reference | Result |
|---|---|---|---|
| 0GBI | small distance emphasis | 1 | PASS |
| MB4I | large distance emphasis | 1 | PASS |
| S1RA | low grey level zone emphasis | 0.253 | PASS |
| K26C | high grey level zone emphasis | 15.6 | PASS |
| RUVG | small distance low grey level emphasis | 0.253 | PASS |
| DKNJ | small distance high grey level emphasis | 15.6 | PASS |
| A7WM | large distance low grey level emphasis | 0.253 | PASS |
| KLTH | large distance high grey level emphasis | 15.6 | PASS |
| VFT7 | grey level non uniformity | 1.4 | PASS |
| 7HP3 | normalised grey level non uniformity | 0.28 | PASS |
| V294 | zone distance non uniformity | 5 | PASS |
| IATH | normalised zone distance non uniformity | 1 | PASS |
| VIWW | zone percentage | 0.0676 | PASS |
| QK93 | grey level variance | 2.64 | PASS |
| 7WT1 | zone distance variance | 0 | PASS |
| GBDU | zone distance entropy | 1.92 | PASS |

NGTDM, 3D:

| IBSI code | Feature | Reference | Result |
|---|---|---|---|
| QCDE | coarseness | 0.0296 | PASS |
| 65HE | contrast | 0.584 | PASS |
| NQ30 | busyness | 6.54 | PASS |
| HDEZ | complexity | 13.5 | PASS |
| 1X9X | strength | 0.763 | PASS |

NGLDM, 3D:

| IBSI code | Feature | Reference | Result |
|---|---|---|---|
| SODN | low dependence emphasis | 0.045 | PASS |
| IMOQ | high dependence emphasis | 109 | PASS |
| TL9H | low grey level count emphasis | 0.693 | PASS |
| OAE7 | high grey level count emphasis | 7.66 | PASS |
| EQ3F | low dependence low grey level emphasis | 0.00963 | PASS |
| JA6D | low dependence high grey level emphasis | 0.736 | PASS |
| NBZI | high dependence low grey level emphasis | 102 | PASS |
| 9QMG | high dependence high grey level emphasis | 235 | PASS |
| FP8K | grey level non uniformity | 37.9 | PASS |
| 5SPA | normalised grey level non uniformity | 0.512 | PASS |
| Z87G | dependence count non uniformity | 4.86 | PASS |
| OKJI | normalised dependence count non uniformity | 0.0657 | PASS |
| 6XV8 | dependence count percentage | 1 | PASS |
| 1PFV | grey level variance | 3.05 | PASS |
| DNX2 | dependence count variance | 22.1 | PASS |
| FCBV | dependence count entropy | 4.4 | PASS |
| CAS9 | dependence count energy | 0.0533 | PASS |

Morphology (digital phantom and CT configuration A):

| IBSI code | Feature | Phantom | Config A | Result |
|---|---|---|---|---|
| RNU0 | volume mesh | 556 | 358000 | PASS |
| YEKZ | volume voxel counting | 592 | 359000 | PASS |
| C0JK | surface area | 388 | 35700 | PASS |
| 2PR5 | surface to volume ratio | 0.698 | 0.0996 | PASS |
| SKGS | compactness 1 | 0.0411 | 0.03 | PASS |
| BQWJ | compactness 2 | 0.599 | 0.319 | PASS |
| KRCK | spherical disproportion | 1.19 | 1.46 | PASS |
| QCFX | sphericity | 0.843 | 0.683 | PASS |
| 25C7 | asphericity | 0.186 | 0.463 | PASS |
| KLMA | centre of mass shift | 0.672 | 52.9 | PASS |
| L0JK | maximum 3d diameter | 13.1 | 125 | PASS |
| TDIC | major axis length | 11.4 | 92.7 | PASS |
| P9VJ | minor axis length | 9.31 | 81.5 | PASS |
| 7J51 | least axis length | 8.54 | 70.1 | PASS |
| Q3CK | elongation | 0.816 | 0.879 | PASS |
| N17B | flatness | 0.749 | 0.756 | PASS |
| PBX1 | volume density aabb | 0.869 | 0.486 | PASS |
| R59B | area density aabb | 0.866 | 0.725 | PASS |
| 6BDE | volume density aee | 1.17 | 1.29 | PASS |
| RDD2 | area density aee | 1.36 | 1.71 | PASS |
| R3ER | volume density convex hull | 0.961 | 0.827 | PASS |
| 7T7F | area density convex hull | 1.03 | 1.18 | PASS |
| 99N0 | integrated intensity | 1200 | 4.81e+06 | PASS |
| N365 | morans i | 0.0397 | 0.0322 | PASS |
| NPT7 | gearys c | 0.974 | 0.863 | PASS |

## Results on the IBSI 1 CT phantom, configuration A

2D, no interpolation, re-segmentation -500..400 HU, fixed bin size 25 HU. Checked:
intensity statistics, intensity histogram and morphology. Its local intensity,
intensity-volume histogram and 2D and 2.5D texture values pass too; all values are in
`tests/reference/ibsi1_config_a.csv`.

| Family | IBSI code | Feature | Reference | Tolerance | Result |
|---|---|---|---|---|---|
| statistics | Q4LE | mean | 13.4 | 1.1 | PASS |
| statistics | ECT3 | variance | 14200 | 400 | PASS |
| statistics | KE2A | skewness | -2.47 | 0.05 | PASS |
| statistics | IPH6 | excess kurtosis | 5.96 | 0.24 | PASS |
| statistics | Y12H | median | 46 | 0.3 | PASS |
| statistics | 1GSF | minimum | -500 | 0 | PASS |
| statistics | QG58 | p10 | -129 | 8 | PASS |
| statistics | 8DWT | p90 | 95 | 0 | PASS |
| statistics | 84IY | maximum | 377 | 9 | PASS |
| statistics | SALO | interquartile range | 56 | 0.5 | PASS |
| statistics | 2OJQ | range | 877 | 9 | PASS |
| statistics | 4FUA | mean absolute deviation | 73.6 | 1.4 | PASS |
| statistics | 1128 | robust mean absolute deviation | 27.7 | 0.8 | PASS |
| statistics | N72L | median absolute deviation | 64.3 | 1 | PASS |
| statistics | 7TET | coefficient of variation | 8.9 | 4.98 | PASS |
| statistics | 9S40 | quartile coefficient of dispersion | 0.636 | 0.008 | PASS |
| statistics | N8CA | energy | 1.65e+09 | 2e+07 | PASS |
| statistics | 5ZWQ | root mean square | 120 | 2 | PASS |
| histogram | X6K6 | mean | 21.1 | 0.1 | PASS |
| histogram | CH89 | variance | 22.8 | 0.6 | PASS |
| histogram | 88K1 | skewness | -2.46 | 0.05 | PASS |
| histogram | C3I7 | excess kurtosis | 5.9 | 0.24 | PASS |
| histogram | WIFQ | median | 22 | 0 | PASS |
| histogram | 1PR8 | minimum | 1 | 0 | PASS |
| histogram | GPMT | p10 | 15 | 0.4 | PASS |
| histogram | OZ0C | p90 | 24 | 0 | PASS |
| histogram | 3NCY | maximum | 36 | 0.4 | PASS |
| histogram | AMMC | mode | 23 | 0 | PASS |
| histogram | WR0O | interquartile range | 2 | 0 | PASS |
| histogram | 5Z3W | range | 35 | 0.4 | PASS |
| histogram | D2ZX | mean absolute deviation | 2.94 | 0.06 | PASS |
| histogram | WRZB | robust mean absolute deviation | 1.18 | 0.04 | PASS |
| histogram | 4RNL | median absolute deviation | 2.58 | 0.05 | PASS |
| histogram | CWYJ | coefficient of variation | 0.227 | 0.004 | PASS |
| histogram | SLWD | quartile coefficient of dispersion | 0.0455 | 0 | PASS |
| histogram | TLU2 | entropy | 3.36 | 0.03 | PASS |
| histogram | BJ5W | uniformity | 0.15 | 0.002 | PASS |
| histogram | 12CE | maximum histogram gradient | 11000 | 100 | PASS |
| histogram | 8E6O | maximum histogram gradient intensity | 21 | 0 | PASS |
| histogram | VQB3 | minimum histogram gradient | -10100 | 100 | PASS |
| histogram | RHQZ | minimum histogram gradient intensity | 24 | 0 | PASS |

## Preparing the CT configurations

Options for configurations A to E: [docs/cli.md](https://github.com/kostas-g33579/C-Radiomics/blob/main/docs/cli.md). Values and
tolerances: `tests/reference/`.

## Comparison with PyRadiomics

20 BraTS 2023 cases (raw T1c, whole tumour, bin width 25), 102 features that both
tools define: 89 agree to 1 part in a million, 13 differ for a known cause, none is
unexplained.

| PyRadiomics features | Largest relative difference | Cause |
|---|---|---|
| firstorder_Kurtosis | 1.4 | PyRadiomics does not subtract 3 |
| shape_MeshVolume, shape_SurfaceArea, shape_SurfaceVolumeRatio, shape_Sphericity | 0.0018 | PyRadiomics meshes with a 128-case table that leaves gaps at ambiguous faces; radc uses all 256 cases |
| shape_MajorAxisLength, shape_MinorAxisLength, shape_LeastAxisLength | 0.0012 | the voxel covariance is divided by N there, by N - 1 here |
| ngtdm_Coarseness, ngtdm_Contrast, ngtdm_Busyness, ngtdm_Complexity, ngtdm_Strength | 0.0001 | a ROI voxel without a neighbour is counted there, left out here as IBSI requires |

Run time, median per case on one thread, images already loaded:

![Run time of radc and PyRadiomics by feature family](https://raw.githubusercontent.com/kostas-g33579/C-Radiomics/main/bench/results/timing.png)

| Family | radc (ms) | PyRadiomics (ms) | Ratio |
|---|---|---|---|
| firstorder | 88 | 235 | 2.7 |
| shape | 99 | 352 | 3.6 |
| glcm | 87 | 723 | 8.3 |
| glrlm | 87 | 236 | 2.7 |
| glszm | 88 | 232 | 2.6 |
| ngtdm | 84 | 227 | 2.7 |
| gldm | 85 | 227 | 2.7 |
| one call, all | 129 | 928 | 7.2 |

Median per case, one thread, images already loaded. In the last row radc computes
210 values and PyRadiomics 107. Both crop to the ROI first. Each single-family time
includes the preparation every call repeats.

Cases: 10 glioma and 10 meningioma, t1c, ROI 417 to 212699 voxels (median 27272).
Left out: BraTS-MEN-00016-000, 28545 grey levels at bin width 25. Versions:
PyRadiomics 3.1.1.dev111+g8ed579383, SimpleITK 2.6.0, NumPy 2.5.5, Python 3.14.4.
The case rule skips cases above the radc limit of 4096 grey levels, because raw MRI
has no fixed intensity scale.

To rerun (BraTS data needed, see the licence of the challenge; not stored here):

    python3 bench/compare_pyradiomics.py --data <folder with GLI/ and MEN/>

It needs PyRadiomics, SimpleITK, NumPy and Matplotlib, and `build/libradc.so`.
Results: `bench/results/`. Data: Baid U. et al., arXiv:2107.02314 (glioma); LaBella D.
et al., arXiv:2305.07642 (meningioma).

## Filter timing

Laplacian of Gaussian, sigma 1.5 mm, cutoff 4 (kernel 13 x 13 x 13 voxels), on the
CT phantom interpolated to 1 mm (200 x 197 x 180 voxels), mirror padding. One thread,
AMD Ryzen 7 7700, WSL2, release build. Filtering only, without reading or features.

| Version | Time |
|---|---|
| Separable, used by `radc` | 0.35 s |
| Dense 3D convolution, the test reference | 9.0 s |

The largest voxel difference between them is 2.8e-12, on values up to 631.

Gabor, sigma 5 mm, lambda 2 mm, gamma 1.5, axial planes, on the CT phantom as it is
(204 x 201 x 60 voxels, kernel 205 x 201), mirror padding, same machine.

| Version | Orientations | Time |
|---|---|---|
| Through the FFT, used by `radc` | 1 | 0.22 s |
| Through the FFT, used by `radc` | 16, pooled (8 computed) | 0.98 s |
| Direct convolution, the test reference | 1 | 59 s |

The largest voxel difference between direct and FFT is 9.1e-12, on values up to 2120.

## Data

Test data, from https://github.com/theibsi/data_sets (not stored in this repo):

- IBSI 1 digital phantom, CC BY 4.0.
- IBSI 1 CT radiomics phantom, CC BY-NC 3.0 (non-commercial use only). Cite Lambin P.
  Radiomics Digital Phantom, CancerData (2016), doi:10.17195/candat.2016.08.1.

## References

- Zwanenburg A, et al. Radiology 2020;295:328-338. doi:10.1148/radiol.2020191145
- IBSI reference manual, arXiv:1612.07003
