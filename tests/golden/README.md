# Golden files

The full CSV of `radc` (values with `%.10g`) for both IBSI phantoms. CTest compares
them byte for byte (`tests/test_golden.py`), so any change of a value, a name or the
order of rows fails.

| File | Image | Options |
|---|---|---|
| `digital_phantom.csv` | IBSI 1 digital phantom | `--bin-number 6` |
| `ct_config_a.csv` | IBSI 1 CT phantom | `--round-intensities --reseg-min -500 --reseg-max 400 --bin-size 25 --bin-min -500 --max-pair-voxels 200000 --texture all` |

The values are the output of this library, not IBSI references. The CT file is derived
from the IBSI CT phantom (CC BY-NC 3.0, non-commercial) and is not covered by the
licence of the code; see THIRD_PARTY_NOTICES.md.

## Rule for changes

Update a golden file only on purpose, in the same commit as the change that causes the
difference, with the reason in the commit message. Never update one just to make the
test pass.

To rewrite a file after a deliberate change (from the repository root, after a build):

    python3 tests/test_golden.py build/radc tests/golden/digital_phantom.csv \
        data/ibsi_1_digital_phantom/image/phantom.nii.gz \
        data/ibsi_1_digital_phantom/mask/mask.nii.gz --update -- --bin-number 6

Then read `git diff tests/golden/` and check that only the expected rows changed.
