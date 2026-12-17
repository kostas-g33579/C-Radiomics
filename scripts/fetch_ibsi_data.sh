#!/usr/bin/env bash
# Download the IBSI 1 digital phantom (CC BY 4.0) into data/.
# Source: https://github.com/theibsi/data_sets (branch master)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BASE="https://raw.githubusercontent.com/theibsi/data_sets/master/ibsi_1_digital_phantom/nifti"
OUT="$ROOT/data/ibsi_1_digital_phantom"

mkdir -p "$OUT/image" "$OUT/mask"
curl -fsSL "$BASE/image/phantom.nii.gz" -o "$OUT/image/phantom.nii.gz"
curl -fsSL "$BASE/mask/mask.nii.gz"     -o "$OUT/mask/mask.nii.gz"
echo "Saved to $OUT"
