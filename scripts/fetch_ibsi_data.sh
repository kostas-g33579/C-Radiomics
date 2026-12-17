#!/usr/bin/env bash
# Download the IBSI 1 digital and CT phantoms (NIfTI) into data/.
# Source: https://github.com/theibsi/data_sets (branch master)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BASE="https://raw.githubusercontent.com/theibsi/data_sets/master"

for SET in ibsi_1_digital_phantom ibsi_1_ct_radiomics_phantom; do
    OUT="$ROOT/data/$SET"
    mkdir -p "$OUT/image" "$OUT/mask"
    curl -fsSL "$BASE/$SET/nifti/image/phantom.nii.gz" -o "$OUT/image/phantom.nii.gz"
    curl -fsSL "$BASE/$SET/nifti/mask/mask.nii.gz"     -o "$OUT/mask/mask.nii.gz"
    echo "Saved to $OUT"
done
