# radc from Python

With pip (Linux x86_64), `pip install radc` installs the module, the C library inside
it, NumPy and the `radc` command. The rest of this section is for a source tree.

`python/radc.py` calls the C library through `ctypes`. It needs NumPy and the shared
library that the normal build produces (`build/libradc.so`); there is nothing else
to build or install. To use a library elsewhere, set `RADC_LIBRARY`.

    cmake -S . -B build -G Ninja && cmake --build build
    export PYTHONPATH=$PWD/python

```python
import nibabel as nib          # or anything that gives NumPy arrays
import radc

image = nib.load("image.nii.gz")
mask = nib.load("mask.nii.gz")
result = radc.compute(image.get_fdata(), mask.get_fdata(),
                      spacing=image.header.get_zooms()[:3],
                      bin_size=25.0, bin_min=-500.0)

result.value("intensity_statistics", "Q4LE")   # mean
for feature in result.features:
    print(feature.family, feature.name, feature.code, feature.value)
print(result.notes, result.partial)
```

## `radc.compute(image, mask, spacing, **settings)`

| Argument | Meaning |
|---|---|
| `image`, `mask` | 3D arrays of the same shape, indexed `[x, y, z]`. A mask voxel is inside above 0.5. Neither array is changed. |
| `spacing` | Voxel size (x, y, z) in mm. |

Arrays from SimpleITK are indexed `[z, y, x]`: pass `array.transpose(2, 1, 0)` and
keep its spacing, which is already (x, y, z).

Settings are keyword arguments with the meaning, limits and conflicts of the command
line options in [cli.md](cli.md):

| Keyword | Command line | Default |
|---|---|---|
| `family` | `--family` | all |
| `texture` | `--texture` | 3d |
| `filter`, `mean_support`, `log_sigma`, `log_cutoff`, `filter_dims`, `boundary` | `--filter`, `--mean-support`, `--log-sigma`, `--log-cutoff`, `--filter-dims`, `--boundary` | None |
| `wavelet_family`, `wavelet_subband`, `wavelet_level`, `pooling` | `--wavelet-family`, `--wavelet-subband`, `--wavelet-level`, `--pooling` | None |
| `rotation_invariant` | `--rotation-invariant` | False |
| `laws_kernels`, `laws_energy` | `--laws-kernels`, `--laws-energy` | None |
| `gabor_sigma`, `gabor_lambda`, `gabor_gamma`, `gabor_theta`, `gabor_theta_step` | `--gabor-...` (angles as numbers) | None |
| `simoncelli_level` | `--simoncelli-level` | None |
| `riesz_order` (text or a sequence) | `--riesz-order` | None |
| `round_intensities` | `--round-intensities` | False |
| `interpolate_3d`, `interpolate_2d` | `--interpolate-3d`, `--interpolate-2d` | None |
| `interpolation` | `--interpolation` | None |
| `reseg_min`, `reseg_max`, `reseg_sigma` | `--reseg-min`, `--reseg-max`, `--reseg-sigma` | None |
| `bin_number`, `bin_size`, `bin_min` | `--bin-number`, `--bin-size`, `--bin-min` | None |
| `bin_min_roi` | `--bin-min-roi` | False |
| `ivh_bin_size`, `ivh_bin_number` | `--ivh-bin-size`, `--ivh-bin-number` | None |
| `max_levels` | `--max-levels` | 4096 |
| `max_pair_voxels` | `--max-pair-voxels` | 20000 |

There is no default discretisation, as on the command line. Scaling of a NIfTI file
(`scl_slope`, `scl_inter`) is the caller's job here; nibabel's `get_fdata` applies
it.

Writing the filtered image (`--write-response`) is available on the command line
only.

## Result

| Field | Meaning |
|---|---|
| `features` | List of `Feature(family, name, code, value)`, in the order of the CSV. |
| `notes` | The lines the CLI would write to stderr. |
| `partial` | True if a family or feature was left out (CLI exit status 3). |
| `value(family, code)` | One value, by IBSI code or feature name; `KeyError` if not computed or if two features share the code (BC2M, GBPN: use the name). |

`family` of a texture feature ends in the IBSI code of the aggregation method
(`glcm_3d_merged/IAZD`); `value` and the `family` setting accept it with or without.
The strings come from static storage in the library; Python copies them.

Invalid settings or input raise `radc.RadcError`, a `ValueError`. Some messages name
the command line form of a setting (`--bin-size` for `bin_size`).

## From other languages

`radc_features` in `include/radc/bindings.h` is the whole interface: arrays, sizes,
numbers and strings, no structs.
