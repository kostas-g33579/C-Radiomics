# C_Radiomics

A C11 library and command-line tool that calculates radiomics features as defined by
the Image Biomarker Standardisation Initiative (IBSI), with automatic tests against
the IBSI reference values.

Status: NIfTI-1 reading and intensity-based statistics work. See docs/PLAN.md.
License: MIT.

## Build (Linux / WSL2)

    sudo apt install build-essential cmake ninja-build zlib1g-dev python3
    cmake -S . -B build -G Ninja
    cmake --build build
    scripts/fetch_ibsi_data.sh
    ctest --test-dir build --output-on-failure

## Usage

    build/radc <image> <mask> > out.csv

## Results on the IBSI 1 digital phantom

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

## Data

Test data: IBSI 1 digital phantom, CC BY 4.0, https://github.com/theibsi/data_sets
(not stored in this repo).

## References

- Zwanenburg A, et al. Radiology 2020;295:328-338. doi:10.1148/radiol.2020191145
- IBSI reference manual, arXiv:1612.07003
