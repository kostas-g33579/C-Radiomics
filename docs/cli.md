# radc command reference

    radc <image> <mask> [options]
    radc --help

`radc` reads an image and a mask and writes the features of the region of interest
(ROI) as CSV on stdout. `radc --help` prints a short version of this page.

## Arguments

| Argument | Meaning |
|---|---|
| `<image>` | 3D NIfTI-1 image, `.nii` or `.nii.gz`, single file (magic `n+1`). `scl_slope` and `scl_inter` are applied. Data types: uint8, int8, int16, uint16, int32, uint32, float32, float64. |
| `<mask>` | NIfTI-1 mask with the same dimensions. Voxels above 0.5 belong to the ROI. |

Both come first, in this order. Options may follow in any order; if one is given
twice, the last value is used.

## Options

| Option | Value | Default | Meaning |
|---|---|---|---|
| `-h`, `--help` | none | | Print the help and exit with status 0. |
| `--family` | a family name | all | Write this family only. |
| `--filter` | `mean`, `log`, `laws`, `gabor`, `wavelet` or `simoncelli` | none | Filter the image; the features are those of the filtered image (IBSI 2). At most one per run. Needs the next three. Parameters: see below. |
| `--mean-support` | odd integer M | none | Voxels per axis of the mean filter. |
| `--log-sigma` | number above 0 | none | LoG scale in mm. |
| `--log-cutoff` | number above 0 | none | LoG kernel truncation, in multiples of sigma. |
| `--wavelet-family` | `haar`, `db2`, `db3`, `coif1`, `coif3` | none | Separable wavelet, undecimated. |
| `--wavelet-subband` | L or H per filtered axis | none | For x, y and, in 3D, z; for example `LHL`, in 2D `LH`. |
| `--wavelet-level` | 1 to 10 | none | Decomposition level; the levels below are low-pass on every axis. |
| `--laws-kernels` | one of L3 L5 E3 E5 S3 S5 W5 R5 per filtered axis | none | Laws kernels for x, y and, in 3D, z; for example `E5L5S5`, in 2D `L5E5`. |
| `--laws-energy` | integer 0 to 1000 | no energy map | Give the texture energy image, with this Chebyshev distance in voxels. |
| `--gabor-sigma`, `--gabor-lambda` | numbers above 0 | none | Gabor scale and wavelength in mm. |
| `--gabor-gamma` | number above 0 | none | Gabor spatial aspect ratio. |
| `--gabor-theta` | radians, such as `0.5`, `pi/3` | none | One orientation. |
| `--gabor-theta-step` | radians, such as `pi/8` | none | With `--rotation-invariant` instead of `--gabor-theta`: orientations from 0 over a full turn. |
| `--simoncelli-level` | 1 to 10 | none | Simoncelli decomposition level. Non-periodic `--boundary`: padding rule verified only through 10.b.1, see below. |
| `--riesz-order` | orders per axis, such as `1,0,0` | none | With `--filter log` or `simoncelli`: its Riesz transform of that order. IBSI phase 1 verified only. |
| `--rotation-invariant` | flag | off | Laws, wavelet: apply every right-angle rotation of the filter; Gabor: step through the orientations. Needs `--pooling`. |
| `--pooling` | `average`, `max`, `min` | none | How the rotated responses are combined. Needs `--rotation-invariant`. |
| `--filter-dims` | `2d` or `3d` | none | Filter within each slice, or in 3D. `3d` needs equal spacing on all three axes, `2d` equal in-plane spacing (relative tolerance 1e-5); otherwise interpolate. |
| `--boundary` | `zero`, `nearest`, `periodic`, `mirror` | none | Padding beyond the image border; `mirror` includes the border voxel. |
| `--write-response` | path | none | Save the filtered image as NIfTI-1 (`.nii` or `.nii.gz`), on the grid the filter ran on: see below. |
| `--response-type` | `float32` or `float64` | `float32` | Voxel type of that file. |
| `--texture` | `3d`, `2d`, `2.5d` or `all` | `3d` | Which texture aggregation to compute. 2D works slice by slice (planes of constant z) and averages; 2.5D merges the matrices of the slices. A family named with `--family` is computed whatever this says. |
| `--round-intensities` | none | off | Round intensities to integers, halves away from zero, on loading and again after interpolation. IBSI asks for it for its CT phantom. |
| `--interpolate-3d` | number S above 0 | none | Resample to voxels of S x S x S mm. |
| `--interpolate-2d` | number S above 0 | none | Resample each slice to S x S mm; the slice spacing stays. Excludes `--interpolate-3d`. |
| `--interpolation` | `linear` or `cubic-spline` | none | Method for the image. Required with either option above, and only with them. The mask is always interpolated linearly. |
| `--reseg-min` | number A | none | Remove voxels with intensity below A from the intensity mask (A itself stays). |
| `--reseg-max` | number B | none | Remove voxels above B (B itself stays). Not below A. |
| `--reseg-sigma` | number K above 0 | none | Remove voxels more than K standard deviations from the mean of the morphological mask (IBSI uses 3). Combined with a range as the intersection. |
| `--bin-number` | integer N, 1 to 16777216 | none | Fixed bin number: N bins between the ROI minimum and maximum (IBSI K15C). |
| `--bin-size` | number W above 0 | none | Fixed bin size: bins of width W (IBSI Q3RU). Needs `--bin-min` or `--bin-min-roi`. |
| `--bin-min` | number M | none | Lower edge of the first bin. No ROI value may be below M. Only with `--bin-size`. |
| `--bin-min-roi` | none | off | Use the ROI minimum as the lower edge. Only with `--bin-size`. |
| `--ivh-bin-size` | number W above 0 | none | Intensity-volume histogram of continuous intensities (PET): bins of width W from `--reseg-min` to `--reseg-max` (else the ROI range), each value at its bin centre. |
| `--ivh-bin-number` | integer N, 1 to 16777216 | none | Intensity-volume histogram of arbitrary units (MRI): N bins over the ROI range; IBSI suggests 1000. Excludes `--ivh-bin-size`. |
| `--max-levels` | integer N, 1 to 16777216 | 4096 | Most grey levels a texture family accepts. |
| `--max-pair-voxels` | integer N, 0 or more | 20000 | Most intensity-mask voxels for Moran's I and Geary's C. Above it both are `nan`, the other morphology features are computed, and the exit status is 3. 0 always leaves them out. |

`--bin-number` and `--bin-size` exclude each other, as do `--bin-min` and
`--bin-min-roi`.

There is no default discretisation: IBSI defines none, and the choice depends on the
modality. For calibrated units (CT, PET) a fixed bin size with a set minimum is
usual; for arbitrary units (raw MRI) a fixed bin number. Report the settings with
the results; `radc` writes them to stderr.

`--max-levels` catches configuration errors such as a bin size that is too small. It
is not a memory safeguard: the GLCM matrix takes N x N x 8 bytes (128 MiB at 4096,
2 GiB at 16384).

## The grid of `--write-response`

The file is on the **interpolated grid** if `--interpolate-2d` or `--interpolate-3d`
is given, and on the **original grid** otherwise. It is the whole filtered image: not
cropped to the ROI and not masked by re-segmentation. Its qform and sform place that
grid in the same space as the input.

## Padding of Fourier-domain filters

`--filter simoncelli` and `--riesz-order` work in the Fourier domain, which is
periodic. With `--boundary periodic` the image is used as it is. With `zero`,
`nearest` or `mirror`, every filtered axis of n voxels is first padded by n / 2 voxels
on both sides with that mode, and the response is cropped back.

- A 3D run then needs about **8 times the memory** of a periodic one (2D: 4 times per
  slice). The padded size is used as it is, not rounded up for the FFT, because the
  frequency grid depends on it.
- For Simoncelli alone this padding rule is **verified only through 10.b.1**, the one
  IBSI map with such padding (a Riesz filter); the run says so on stderr.

## IBSI 2 filters and their parameters

From the IBSI 2 reference manual, arXiv:2006.05470: chapter 4 (definitions), section
5.2 (parameters) and table 6.1 (tests). **All the filters exist today.** The
options marked "planned" and may change until their filter is built.

Shared by the filters:

| Parameter (IBSI code) | Option | Allowed values | Unit |
|---|---|---|---|
| Filter application (4AGS) | `--filter-dims` | `2d` (within the axial plane), `3d` | |
| Boundary condition (GBYQ) | `--boundary` | `zero`, `nearest`, `periodic`, `mirror`; the manual also allows any constant, which is not offered | |
| Pseudo-rotational invariance (O1AQ) | `--rotation-invariant` | flag; Laws, Gabor, separable wavelets | |
| Response map pooling (SVKW) | `--pooling` | `average`, `max`, `min`; with the flag above | |

Per filter:

| Filter (IBSI code) | Parameter (IBSI code) | Option | Allowed values | Unit |
|---|---|---|---|---|
| mean (S60F) | support M (YNOF) | `--mean-support` | odd integer, 1 or more (the manual restricts M to odd values) | voxels |
| LoG (L6PA) | scale sigma (41LN) | `--log-sigma` | above 0 | mm |
| | filter size cutoff d (WGPM) | `--log-cutoff` | above 0, commonly 4; kernel size M = 1 + 2 floor(d sigma + 0.5) | multiples of sigma |
| Laws (JTXT) | kernels, one per axis (B5BZ, 6HRH, LJ4T, 2WPV, MK5Z, RXA1, 4ENO, 3A1W) | `--laws-kernels`, for example `E5L5S5` | L3, L5, E3, E5, S3, S5, W5, R5 | |
| | energy map (PQSD) and distance delta (I176) | `--laws-energy` | integer, 0 or more | voxels |
| Gabor (Q88H) | scale sigma (41LN) | `--gabor-sigma` | above 0 | mm |
| | wavelength lambda (S4N6) | `--gabor-lambda` | above 0 | mm |
| | ellipticity gamma (GDR5) | `--gabor-gamma` | above 0 | |
| | orientation theta (FQER) | `--gabor-theta` | a number or a multiple of pi, such as `pi/3` or `5pi/4` | radians |
| | response map (5P3T) | none | the modulus; angle, real and imaginary parts are not offered | |
| | orientation step (XTGK) | `--gabor-theta-step` | a whole fraction of a full turn, such as `pi/8`; with `--rotation-invariant` | radians |
| | average over the three orthogonal planes (tests of table 6.1) | `--filter-dims 3d` | | |
| Separable wavelets (25BO) | family (BPXS) | `--wavelet-family` | `haar`, `db2`, `db3`, `coif1`, `coif3` (those of the IBSI tests and validation) | |
| | filter combination (UK1F) | `--wavelet-subband` | L and H, one per axis, for example `LH` or `LLH` | |
| | decomposition level (GCEK) | `--wavelet-level` | integer, 1 or more | |
| | decimation (PH3R, CVCQ) | none | undecimated only | |
| Simoncelli (LODD, PRT7) | decomposition level (GCEK) | `--simoncelli-level` | integer, 1 or more | |
| Riesz (AYRS), on top of LoG or Simoncelli | order l (OC48) | `--riesz-order` | one integer of 0 or more per filtered axis, sum 1 to 10, such as `1,0,0` | |
| | steering (1SD3) and window scale (41LN) | none | not offered: its IBSI tests have no reference maps | |

Options of one filter start with its name. They are refused without `--filter`, and
with any other filter.

## Order of processing

1. Read image and mask.
2. `--round-intensities`.
3. `--interpolate-2d` or `--interpolate-3d`: image and mask, then rounding again.
4. `--filter`: the whole image is filtered, and written with `--write-response`.
5. `--reseg-sigma`, `--reseg-min`, `--reseg-max`: give the intensity mask, from the
   unfiltered intensities. The morphological mask is not re-segmented. Features then
   use the filtered intensities.
6. Discretise the intensity mask (histogram and texture families).

Interpolation (IBSI): the new grid is centred on the old one and has
ceil(n x old spacing / S) points per axis; beyond the image the edge voxels are
repeated. A mask voxel is inside if its interpolated value is at least 0.5.

## Families

| Family in the CSV | Needs a bin option | Features | Mask used |
|---|---|---|---|
| `intensity_statistics` | no | 18 | intensity |
| `morphology` | no | 25 | shape: morphological; values: intensity |
| `intensity_volume_histogram` | no (integers), else an `--ivh-` option | 6 | intensity |
| `local_intensity` | no | 2 | intensity (centres); neighbourhoods also use voxels outside it |
| `intensity_histogram` | yes | 23 | intensity |
| `glcm_3d_averaged/ITBB` | yes | 25 | intensity |
| `glcm_3d_merged/IAZD` | yes | 25 | intensity |
| `glrlm_3d_averaged/ITBB` | yes | 16 | intensity |
| `glrlm_3d_merged/IAZD` | yes | 16 | intensity |
| `glszm_3d/KOBO` | yes | 16 | intensity |
| `gldzm_3d/KOBO` | yes | 16 | zones: intensity; distances: morphological |
| `ngtdm_3d/KOBO` | yes | 5 | intensity |
| `ngldm_3d/KOBO` | yes | 17 | intensity |
| `glcm_2d_averaged/BTW3` | yes | 25 | intensity |
| `glcm_2d_slice_merged/SUJT` | yes | 25 | intensity |
| `glrlm_2d_averaged/BTW3` | yes | 16 | intensity |
| `glrlm_2d_slice_merged/SUJT` | yes | 16 | intensity |
| `glszm_2d/8QNN` | yes | 16 | intensity |
| `gldzm_2d/8QNN` | yes | 16 | zones: intensity; distances: morphological |
| `ngtdm_2d/8QNN` | yes | 5 | intensity |
| `ngldm_2d/8QNN` | yes | 17 | intensity |
| `glcm_25d_direction_merged/JJUI` | yes | 25 | intensity |
| `glcm_25d_merged/ZW7Z` | yes | 25 | intensity |
| `glrlm_25d_direction_merged/JJUI` | yes | 16 | intensity |
| `glrlm_25d_merged/ZW7Z` | yes | 16 | intensity |
| `glszm_25d/62GR` | yes | 16 | intensity |
| `gldzm_25d/62GR` | yes | 16 | zones: intensity; distances: morphological |
| `ngtdm_25d/62GR` | yes | 5 | intensity |
| `ngldm_25d/62GR` | yes | 17 | intensity |

The part after the slash is the IBSI code of the aggregation method: ITBB (features
of each 3D direction, averaged), IAZD (one matrix merged over all directions), KOBO
(one 3D matrix). The 2D and 2.5D families need `--texture` or `--family`: BTW3 (2D,
averaged over slices and directions), SUJT (2D, directions merged per slice), JJUI
(2.5D, slices merged per direction), ZW7Z (2.5D, all merged), 8QNN (2D, averaged
over slices), 62GR (2.5D, merged). `--family` accepts a name with or without it; a wrong code is
refused. Messages on stderr use the name without it.

Definitions and choices the IBSI manual leaves open: [features.md](features.md).

`morphology` uses the voxel spacing of the image (mm). Moran's I and Geary's C are
computed exactly over all voxel pairs, so their time grows with the square of the
ROI size (about 9 s for 115,000 voxels); hence `--max-pair-voxels`.

## Output

stdout: a header `family,feature,code,value`, then one row per feature. `family` of
a texture feature ends in the aggregation code (see Families). `code` is
the IBSI code, values are printed with `%.10g`, and an undefined value is `nan`.

stderr, one line each, when it applies:

| Line starts with | Meaning |
|---|---|
| `radc: discretisation:` | Method and settings used. With `--reseg-max` and a bin size, also the bin of the ROI maximum and of the bound. |
| `radc: IVH:` | Intensity-volume histogram without discretisation (integer intensities), and its intensity range. |
| `radc: intensity-volume histogram:` | The `--ivh-` discretisation and intensity range used. |
| `radc: skipped intensity_volume_histogram:` | Non-integer intensities and no `--ivh-` option. Exit status 0 unless the family was asked for by name. |
| `radc: intensities rounded` | `--round-intensities` was applied. |
| `radc: filter:` | The filter and its settings. |
| `radc: interpolation:` | 2D or 3D, spacing, method and new grid size. |
| `radc: re-segmentation:` | Range and number of voxels removed. |
| `radc: skipped <families>: a bin option is necessary` | No bin option was given. |
| `radc: skipped <family>: <reason>` | That family failed; the others are written. |
| `radc: morans_i and gearys_c are nan:` | The ROI is above `--max-pair-voxels`. |
| `radc: the mesh vertices do not span a volume:` | Convex hull features and diameter are `nan`. Not expected for a non-empty mask. |
| `radc: <family>: <feature> left out of the mean for N undefined values` | That feature was undefined for N of the matrices averaged; the mean is over the rest, `nan` if none. |
| `radc: <family> is nan:` | No voxel of the ROI has a neighbour. |
| `radc: the ROI spans one slice:` | GLCM and GLRLM of a single slice. |
| `radc: <message>` then `Try 'radc --help'.` | Wrong usage; nothing was computed. |

## Exit status

| Status | Meaning |
|---|---|
| 0 | Complete. |
| 1 | Error, for example an unreadable file or an empty ROI. No CSV. |
| 2 | Wrong usage. No CSV. |
| 3 | Partial: a selected family or feature was left out because of a failure or a limit. |

## Examples

Shape only:

    build/radc image.nii.gz mask.nii.gz --family morphology > shape.csv

CT with a soft-tissue range and 25 HU bins (IBSI configuration A preparation):

    build/radc ct.nii.gz mask.nii.gz --round-intensities \
        --reseg-min -500 --reseg-max 400 --bin-size 25 --bin-min -500 \
        --max-pair-voxels 200000 > ct.csv

Without `--max-pair-voxels`, a ROI of this size (the IBSI CT phantom) gives `nan`
for Moran's I and Geary's C and exit status 3.

Arbitrary intensity units (MRI), 32 bins:

    build/radc mri.nii.gz mask.nii.gz --bin-number 32 > mri.csv

The IBSI CT phantom configurations B to E (add `--max-pair-voxels 200000` to get
Moran's I and Geary's C):

| Config | Options |
|---|---|
| B | `--round-intensities --interpolate-2d 2 --interpolation linear --reseg-min -500 --reseg-max 400 --bin-number 32` |
| C | `--round-intensities --interpolate-3d 2 --interpolation linear --reseg-min -1000 --reseg-max 400 --bin-size 25 --bin-min -1000 --ivh-bin-size 2.5` |
| D | `--round-intensities --interpolate-3d 2 --interpolation linear --reseg-sigma 3 --bin-number 32` |
| E | `--round-intensities --interpolate-3d 2 --interpolation cubic-spline --reseg-min -1000 --reseg-max 400 --reseg-sigma 3 --bin-number 32 --ivh-bin-number 1000` |

Mean filter over 5 x 5 x 5 voxels (IBSI 2 test 2.B also interpolates to 1 mm):

    build/radc ct.nii.gz mask.nii.gz --filter mean --mean-support 5 \
        --filter-dims 3d --boundary mirror --write-response filtered.nii.gz

Laplacian of Gaussian, sigma 1.5 mm, on a 1 mm grid (IBSI 2 test 3.B):

    build/radc ct.nii.gz mask.nii.gz --interpolate-3d 1 --interpolation cubic-spline \
        --round-intensities --reseg-min -1000 --reseg-max 400 --filter log \
        --log-sigma 1.5 --log-cutoff 4 --filter-dims 3d --boundary mirror

Daubechies 3 wavelet, second level, rotation invariant (IBSI 2 test 7.A):

    build/radc ct.nii.gz mask.nii.gz --round-intensities --reseg-min -1000 --reseg-max 400 \
        --filter wavelet --wavelet-family db3 --wavelet-subband HH --wavelet-level 2 \
        --rotation-invariant --pooling average --filter-dims 2d --boundary mirror

Laws L5E5E5 energy map, rotation invariant (IBSI 2 test 4.B):

    build/radc ct.nii.gz mask.nii.gz --interpolate-3d 1 --interpolation cubic-spline \
        --round-intensities --reseg-min -1000 --reseg-max 400 --filter laws \
        --laws-kernels L5E5E5 --laws-energy 7 --rotation-invariant --pooling max \
        --filter-dims 3d --boundary mirror

Gabor, pooled over 16 orientations in three planes (IBSI 2 test 5.B):

    build/radc ct.nii.gz mask.nii.gz --interpolate-3d 1 --interpolation cubic-spline \
        --round-intensities --reseg-min -1000 --reseg-max 400 --filter gabor \
        --gabor-sigma 5 --gabor-lambda 2 --gabor-gamma 1.5 --rotation-invariant \
        --gabor-theta-step pi/8 --pooling average --filter-dims 3d --boundary mirror

## Helper scripts

| Command | Purpose |
|---|---|
| `scripts/fetch_ibsi_data.sh` | Download the IBSI 1 and 2 test data (about 40 MB) into `data/`; licences in `THIRD_PARTY_NOTICES.md`. No arguments. |
| `python3 tests/test_nifti_roundtrip.py <radc>` | Written images read back with nibabel: data and geometry. Needs `python3-nibabel`. |
| `python3 tests/test_gabor.py build/libradc.so data --maps` | Gabor by direct convolution and through the FFT: both against each other and the reference maps. |
| `python3 tests/compare_response.py <radc> data <filter>` | IBSI 2 phase 1: filtered digital phantoms against the reference response maps. Needs NumPy. |
| `python3 tests/compare_reference.py --help` | Compare a `radc` run with a reference CSV. Options for `radc` that it does not know itself go after `--`. |
| `python3 tests/compare_hull.py <build>/hull_check data` | Convex hull against SciPy; needs `python3-scipy`. |
| `python3 tests/compare_interpolation.py <build>/interp_check` | Interpolation against SciPy; needs `python3-scipy`. |
| `python3 tests/test_golden.py <radc> <golden file> <image> <mask> [--update] -- [options]` | Compare a full CSV with a stored one; `--update` rewrites it (rules: `tests/golden/README.md`). |
| `python3 bench/compare_pyradiomics.py --data <folder> [--cases N] [--modality M] [--jobs N] [--repeats N] [--out DIR]` | Compare values and run time with PyRadiomics on BraTS cases (`--help` for details). |
| `ctest --test-dir build --output-on-failure` | All tests; needs the data. The SciPy and Python tests are skipped without SciPy or NumPy. |
