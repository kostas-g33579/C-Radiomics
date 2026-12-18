#!/usr/bin/env bash
# Download the IBSI test data into data/. No arguments. Existing files are kept.
#
#   IBSI 1 digital phantom and CT phantom, IBSI 2 digital phantoms:
#     https://github.com/theibsi/data_sets (branch master)
#   IBSI 2 reference response maps and feature values (about 35 MB):
#     https://github.com/theibsi/ibsi_2_reference_data (branch main)
#
# Licences: see THIRD_PARTY_NOTICES.md.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SETS="https://raw.githubusercontent.com/theibsi/data_sets/master"
REFERENCE="https://raw.githubusercontent.com/theibsi/ibsi_2_reference_data/main"

# get <url> <file>: download unless the file is there already.
get() {
    if [ ! -s "$2" ]; then
        mkdir -p "$(dirname "$2")"
        curl -fsSL "$1" -o "$2.part"
        mv "$2.part" "$2"
    fi
}

for SET in ibsi_1_digital_phantom ibsi_1_ct_radiomics_phantom; do
    OUT="$ROOT/data/$SET"
    get "$SETS/$SET/nifti/image/phantom.nii.gz" "$OUT/image/phantom.nii.gz"
    get "$SETS/$SET/nifti/mask/mask.nii.gz"     "$OUT/mask/mask.nii.gz"
    echo "Saved to $OUT"
done

OUT="$ROOT/data/ibsi_2_digital_phantom"
for NAME in checkerboard empty impulse noise orientation pattern_1 pattern_2 pattern_3 sphere; do
    get "$SETS/ibsi_2_digital_phantom/nifti/$NAME/image/$NAME.nii.gz" "$OUT/$NAME/image/$NAME.nii.gz"
    # The orientation phantom comes without a mask.
    [ "$NAME" = orientation ] ||
        get "$SETS/ibsi_2_digital_phantom/nifti/$NAME/mask/mask.nii.gz" "$OUT/$NAME/mask/mask.nii.gz"
done
echo "Saved to $OUT"

OUT="$ROOT/data/ibsi_2_reference"
get "$REFERENCE/reference_feature_values/reference_values.csv" "$OUT/reference_values.csv"
for ID in 1_a_1 1_a_2 1_a_3 1_a_4 1_b_1 2_a 2_b 2_c 3_a_1 3_a_2 3_a_3 3_b_1 3_b_2 3_b_3 \
          3_c_1 3_c_2 3_c_3 4_a_1 4_a_2 4_b_1 4_b_2 5_a_1 5_a_2 6_a_1 6_a_2 7_a_1 7_a_2 \
          8_a_1 8_a_2 8_a_3 9_a 9_b_1 10_b_1; do
    get "$REFERENCE/reference_response_maps/$ID-ValidCRM.nii" "$OUT/response_maps/$ID-ValidCRM.nii"
done
echo "Saved to $OUT"
