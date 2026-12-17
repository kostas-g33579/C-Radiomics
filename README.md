# C_Radiomics

A C11 library and command-line tool that calculates radiomics features as defined by
the Image Biomarker Standardisation Initiative (IBSI), with automatic tests against
the IBSI reference values.

Status: NIfTI-1 reading intensity-based statistics and the intensity
histogram work. See docs/PLAN.md.
License: MIT.

## Build (Linux / WSL2)

    sudo apt install build-essential cmake ninja-build zlib1g-dev python3
    cmake -S . -B build -G Ninja
    cmake --build build
    scripts/fetch_ibsi_data.sh
    ctest --test-dir build --output-on-failure

## Usage

    build/radc <image> <mask> > out.csv
    build/radc <image> <mask> --bin-number 32 > out.csv
    build/radc <image> <mask> --bin-size 25 --bin-min -500 > out.csv
    build/radc <image> <mask> --bin-size 25 --bin-min-roi > out.csv

Histogram features need discretised intensities. There is no default method or bin
number, because IBSI defines none and the best choice depends on the modality.
Without a bin option, the histogram family is skipped and named on stderr.

`--bin-size` needs a lower bound: `--bin-min M`, a set value (IBSI strongly
recommends one, for example -500 HU for CT or 0 SUV for PET), or `--bin-min-roi`,
the lowest intensity in the ROI. The settings used are written to stderr; report
them with the results. The CSV on stdout holds only the features.

## Results on the IBSI 1 digital phantom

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

## Data

Test data: IBSI 1 digital phantom, CC BY 4.0, https://github.com/theibsi/data_sets
(not stored in this repo).

## References

- Zwanenburg A, et al. Radiology 2020;295:328-338. doi:10.1148/radiol.2020191145
- IBSI reference manual, arXiv:1612.07003
