# C_Radiomics

A C11 library and command-line tool that calculates radiomics features as defined by
the Image Biomarker Standardisation Initiative (IBSI), with automatic tests against
the IBSI reference values.

Status: in development. See docs/PLAN.md.
License: MIT.

## Build (Linux / WSL2)

    sudo apt install build-essential cmake ninja-build zlib1g-dev python3
    cmake -S . -B build -G Ninja
    cmake --build build
    scripts/fetch_ibsi_data.sh
    ctest --test-dir build --output-on-failure

## Data

Test data: IBSI 1 digital phantom, CC BY 4.0, https://github.com/theibsi/data_sets
(not stored in this repo).

## References

- Zwanenburg A, et al. Radiology 2020;295:328-338. doi:10.1148/radiol.2020191145
- IBSI reference manual, arXiv:1612.07003
