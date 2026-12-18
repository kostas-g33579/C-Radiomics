# Feature notes

Choices made where the implementation needs more than the IBSI reference manual
states, and tie rules that are easy to confuse.

## Image filters (IBSI 2)

- The whole image is filtered, after interpolation and before anything is cropped.
- Re-segmentation masks come from the unfiltered intensities; the features use the
  filtered ones. Source: IBSI 2 reference manual (arXiv:2006.05470), section 1.1 and
  Figure 1.1: the intensity mask "is optionally re-segmented based on image
  intensities of the unfiltered image. Subsequently, features are computed from the
  filtered image and the applicable ROI masks." The intensity-volume histogram then takes its range from the
  filtered ROI, not from the re-segmentation bounds.
- **Voxel spacing:** `--filter-dims 3d` needs equal spacing on all three axes and
  `2d` equal in-plane spacing (relative tolerance 1e-5). This is our rule. IBSI 2
  (arXiv:2006.05470) recommends it without requiring it: section 4.9 says "we
  recommend performing filtering after resampling the image to uniform voxel
  spacing", and Figure 1.1 puts interpolation to isometric voxels before filtering.
  A kernel counts in voxels, so on other grids its reach in mm differs by axis; for
  the LoG, the second derivative per voxel and per mm then differ, and IBSI's tests
  check neither.
- No filter setting has a default.

### Mean filter (S60F)

The average over M voxels per axis, M odd, computed axis by axis. Passes the five
phase 1 maps (1.a.1 to 1.a.4, 1.b.1) and the phase 2 values 2.A and 2.B.

### Laplacian of Gaussian (L6PA)

Source: IBSI 2 reference manual (arXiv:2006.05470), section 4.3, equation 4.2.

- sigma is given in mm and divided by the spacing of each axis, giving sigma in voxels.
- The kernel has M = 1 + 2 floor(d sigma + 0.5) voxels per axis (d: `--log-cutoff`).
- 2D is equation 4.2 with D = 2 in each slice.
- The truncated kernel is used as sampled. The manual defines no rescaling, for
  example to make it sum to zero; it only notes, as an implementation check, that
  the kernel sums to approximately 0. A constant image therefore gives a response
  near, not exactly, zero, more so for a small `--log-cutoff`.
- Computed as a sum of one separable convolution per axis. A dense convolution with
  equation 4.2 is kept in the library (`radc_filter_log_direct`) and the unit tests
  require the two to agree within rounding.

Passes the phase 1 maps 2.a, 2.b and 2.c and the phase 2 values 3.A and 3.B. In the
IBSI 2 validation data, teams differ on whether the truncated kernel is shifted to sum
to zero; radc does not shift it (docs/validation.md).

### Laws kernels (JTXT)

Source: IBSI 2 reference manual (arXiv:2006.05470), section 4.4 and appendix A.

- The kernels are the manual's normalised ones, applied by convolution; the letters
  of `--laws-kernels` are for x, y and z in that order.
- `--rotation-invariant` pools the right-angle rotations, as for wavelets.
- `--laws-energy D` gives the texture energy image (PQSD): the mean of the absolute
  response over the (2D+1) voxels per axis around each voxel, computed once, after
  pooling, with the same padding as the filter itself.

Passes the phase 1 maps 3.a.1 to 3.c.3 and the phase 2 values 4.A and 4.B.

### Separable wavelets (25BO)

Source: IBSI 2 reference manual (arXiv:2006.05470), sections 4.6.2 and 4.6.3 and
appendix A. Coefficients: `dec_lo` and `dec_hi` of PyWavelets 1.8.0.

- Convolution, separable, undecimated: the response has the size of the image.
- The letters of `--wavelet-subband` are for x, y and z in that order.
- Level j inserts 2^(j-1) - 1 zeros after every coefficient (the "a trous" method, the
  manual's second alternative). Levels below the one asked for are low-pass on every
  axis, and each level pads the response of the one before.
- Every kernel has even length, so a zero is appended, which makes the middle voxel of
  the odd kernel the centre. Flips for rotations reverse that odd kernel.
- `--rotation-invariant` uses the 24 (3D) or 4 (2D) right-angle rotations: the
  permutations and flips of the 1D kernels with determinant +1. One rotation is applied
  to all levels of a response; the responses are then pooled.

Passes the phase 1 maps 5.a.1 to 7.a.2 and the phase 2 values 6.A to 7.B.

### Gabor (Q88H)

Source: IBSI 2 reference manual (arXiv:2006.05470), section 4.5, equations 4.3 and 4.5.

- The complex kernel of equation 4.3, not normalised; the response is the modulus.
- sigma and lambda are in mm and divided by the voxel spacing.
- The kernel has the size of the image along each axis of the plane, plus one if even.
- k1 is the first axis of the plane; theta is as in the manual's rotation matrix.
- `--filter-dims 2d` filters the axial planes. `3d` filters the three orthogonal
  planes (x y, x z, y z) and averages the three responses (section 4.5).
- With `--rotation-invariant`, the orientations are 0, step, 2 step, ... over a full
  turn. A response at theta + pi has the same modulus, so half are computed.
- Filtering uses the FFT. The direct convolution stays in the library as the test
  reference: both agree within rounding on all IBSI 2 phantoms and boundary modes.

Passes the phase 1 maps 4.a.1 to 4.b.2 and the phase 2 values 5.A and 5.B.

### Simoncelli wavelet (PRT7)

Source: IBSI 2 reference manual (arXiv:2006.05470), section 4.6.4, equation 4.8.

- The band-pass map (B map) of the asked level, computed in the Fourier domain.
- **Frequency grid:** along an axis of N voxels, N points from -pi to pi with both
  ends included (steps of 2 pi / (N - 1)), centred as the DFT frequencies are; the
  radial norm over the axes enters equation 4.8. Section 4.6.4 describes steps of
  2 pi / N, the standard DFT frequencies. With those, these references fail, and all
  of them pass on the inclusive grid:

  | Reference | Standard DFT grid | Inclusive grid |
  |---|---|---|
  | map 8.a.2 | largest difference 8.35, 3.29 allowed | 1.5e-05 |
  | map 8.a.3 | largest difference 11.2, 1.4 allowed | 4.4e-06 |
  | 8.A quartile coefficient of dispersion (9S40), -441 +- 29 | -314.8 | passes |
  | 9.B minimum (1GSF), -605 +- 2 | -599.45 | passes |

  Map 8.a.1 passes on both (2.8 and 1.1, 2.9 allowed).
- On an even number of voxels the grid has no point at zero: the lowest radius is
  pi / (N - 1) per axis, so a high level on a small image passes some of the mean.
- **Nyquist value:** pi at level 1, halved at every further level. Section 4.6.4 says:
  "Concretely, the bandpass filter at a given scale level j is obtained by replacing
  nu_B by nu_B / 2^j in (4.7) or (4.8)." The sentence before it says to start from
  equation 4.8 and halve nu_B at every consecutive step, which is nu_B / 2^(j-1) at
  level j. The description and the reference maps give pi / 2^(j-1).
- **Map 8.a.1, unexplained:** it passes with a largest difference of 1.11 (2.93
  allowed), where 8.a.2 and 8.a.3 agree to 2e-5. Diagnostic (no change to the code):
  - The Nyquist bins (index N/2 on any axis) do not matter. Their gain is already 0
    (radius pi or more) and the checkerboard has no energy there; halving or zeroing
    them leaves the response identical.
  - The difference is the same everywhere in the volume (rms 0.524 near the faces and
    inside), 0.76 % of the largest response and 0.79 % of its rms (0.52 of 66.3).
  - In frequency it spreads over the pass band: 14 % of its energy at 0.25 to 0.5 of
    Nyquist, 28 % at 0.5 to 0.75, 26 % at 0.75 to 0.9, 32 % at 0.9 to 1.
- Padding: see "Fourier-domain padding" below. With a mode other than periodic,
  Simoncelli alone is **padding rule verified only through 10.b.1**: IBSI's
  Simoncelli maps and phase 2 values here use `periodic`.

Passes the phase 1 maps 8.a.1 to 8.a.3 and the phase 2 values 8.A to 9.B.

### Riesz transform (AYRS): IBSI phase 1 verified only

Source: IBSI 2 reference manual (arXiv:2006.05470), section 4.7, equation 4.11.
`--riesz-order l1,l2,l3` transforms the `log` or `simoncelli` filter.

- In the Fourier domain: (-i)^L sqrt(L! / (l1! l2! l3!)) v1^l1 v2^l2 v3^l3 / |v|^L,
  with L the sum of the orders, on the same frequency grid as Simoncelli. The response
  is the real part; it is 0 where |v| is 0.
- Riesz of LoG: the LoG is applied (on the padded image, if padded), then the
  transform.
- Steering by the structure tensor (1SD3) is not offered.

Passes the phase 1 maps 9.a, 9.b.1 and 10.b.1. IBSI gives no phase 2 values for Riesz
filters, and no map tests 2D.

### Fourier-domain padding (Simoncelli and Riesz)

In the IBSI 2 validation data this rule put radc's Simoncelli features (mirror setting)
outside the teams, while periodic padding agreed closely with one of them
(docs/validation.md).

- `periodic`: no padding.
- `zero`, `nearest`, `mirror`: each filtered axis of n voxels is padded by n / 2 on
  both sides with that mode, filtered on the frequency grid of the padded size, and
  cropped back.
- **Why half:** the manual gives no width. With half the image on each side, what the
  FFT wraps around starts at least half an image away from every voxel that is kept.
  These filters have no finite support, so this reduces the wrap-around effect; it
  does not remove it.
- **Diagnostic on 10.b.1** (nearest padding, 1.26 allowed; computed with NumPy from
  the same definition):

  | Padding per side | Largest difference |
  |---|---|
  | none (periodic) | 1.12 |
  | quarter of the image | 0.29 |
  | half of the image (used) | 0.13 |
  | full image | 0.47 |

  All pass, so the width is not fitted to this map's pass or fail. Half is the closest,
  and it is one map only.

## FFT

The transform is pocketfft's (`include/radc/fft.h`), for any size. Convolution
through it pads each plane by half the kernel width with the `--boundary` mode,
zero-pads to a size with factors 2, 3 and 5 that holds the padded plane, and crops.
It equals direct convolution within rounding, for all four boundary modes.

## Cropping

After rounding and interpolation, image and mask are cut to the bounding box of the
morphological mask. No feature changes: voxels outside the box are outside the ROI,
and every family treats them like the image border.

## Discretisation

Bin edges are evaluated in double precision, with no tolerance. A value that is
meant to lie on an edge but is stored slightly below it goes into the lower bin:
with a minimum of 0 and a bin size of 0.1, the double 0.3 is in bin 3, not bin 4.
Integer intensities with integer bin sizes, such as HU with 25 HU bins, are not
affected.

With fixed bin number, a value just below the maximum can round up past the last
bin. It is kept in bin N, where exact arithmetic would put it.

## Rounding and re-segmentation

`--round-intensities` rounds to the nearest integer, halves away from zero, before
anything else. IBSI asks for it on the CT phantom in NIfTI form. The phantom is
stored as int16, so the reference values do not test the rounding itself.

`--reseg-min` and `--reseg-max` remove voxels outside the range (bounds included)
from the intensity mask. The morphological mask is unchanged. Either bound can be
given alone.

## Interpolation (CT configurations B to E)

- Grid: aligned centres, ceil(n x old / new) points per axis, edge voxels repeated
  beyond the image (IBSI 3WE3, 026Q, QCY4). An axis whose spacing stays keeps its
  points.
- `linear` and `cubic-spline` (cubic B-spline with prefilter, edges padded by 12
  voxels) agree with `scipy.ndimage.map_coordinates` in
  `tests/compare_interpolation.py`.
- Mask: always linear; inside if at least 0.5. The test allows 1e-9 below 0.5,
  because the manual warns that 0.4999... must not drop a voxel.

## Intensity outlier filtering

`--reseg-sigma K` keeps voxels within K standard deviations of the mean of the
morphological mask. The standard deviation divides by N. **Not proven by IBSI
data:** configurations D and E pass all 202 values with N and with N - 1, and remove
the same 1520 voxels in D.

## Intensity histogram

### Ties in the mode (AMMC): IBSI rule

When several bins have the highest count, the mode is the one closest to the mean
discretised intensity. If two tied bins are equally distant from the mean, the bin
to the left of the mean is used.

### Ties in the gradient intensities (8E6O, RHQZ): rule of this library

IBSI defines 8E6O as the grey level for which the histogram gradient is maximal,
and RHQZ as the one for which it is minimal. It gives no rule for ties. This
library reports the lowest grey level among the tied ones, for both features.

This is not an IBSI rule, and other software may choose differently. The mode rule
above is deliberately not applied to the gradient features.

## GLCM (3D)

The two aggregation methods are separate families, `glcm_3d_averaged` (ITBB) and
`glcm_3d_merged` (IAZD), with the same IBSI codes.

### N_g

N_g is the highest possible bin index, not the count of grey levels present:

- fixed bin number: the bin number;
- fixed bin size: the bin of the ROI maximum, counted from the bin minimum, also
  when re-segmentation has an upper bound (see below).

The intensity histogram and the GLCM use the same N_g.

### Upper re-segmentation bound: not proven by IBSI data

On CT configuration A (-500..400 HU, 25 HU bins) the ROI maximum is in bin 36 and
the bound of 400 HU is in bin 37, so the two possible rules differ. Both were run
against the configuration A intensity histogram values, and both pass all 23
(3NCY 36, 5Z3W 35, 12CE 11000, 8E6O 21, VQB3 -10100, RHQZ 24, and the rest). An
empty bin 37 changes no histogram feature here, because the extreme gradients are
at levels 21 and 24.

The data therefore does not decide it. This library uses the highest bin in the ROI:
a choice, not an IBSI result. GLCM configuration A values are 2D and 2.5D only and
were not tested.

The manual says "grey levels present", which can be read either way. Evidence, on
the digital phantom (levels 1, 3, 4 and 6 present), both aggregation methods:

| N_g | Failing codes | averaged: got / reference | merged: got / reference |
|---|---|---|---|
| 6, bins | none | | |
| 4, present | NDRX | 0.810 / 0.851 | 0.817 / 0.856 |
| 4, present | 1QCO | 0.831 / 0.898 | 0.837 / 0.902 |

N_g enters only as the divisor in these two features; the matrix is indexed by the
grey levels themselves.

### Directions without voxel pairs (rule of this library)

With "averaged", a direction without any neighbouring pair has no matrix and is left
out of the mean. IBSI gives no rule. In a one-slice ROI only the 4 in-plane
directions count. If no direction has a pair, every feature of the family is `nan`,
for "merged" too, and the CLI says so on stderr.

### Other points

- Correlation and information correlation 1 are `nan` when only one grey level
  occurs.
- N_g is limited for all texture families, by default to 4096 (`--max-levels`), to
  catch configuration errors such as a bin size that is too small. It is not a memory safeguard. Over the limit the GLCM families are skipped, the other families
  are still written, and the exit status is 3.

## GLRLM (3D)

Families `glrlm_3d_averaged` (ITBB) and `glrlm_3d_merged` (IAZD).

- A voxel outside the ROI ends a run.
- With "merged", N_v is summed over the 13 matrices, as the manual requires, so run
  percentage stays between 0 and 1.
- Every direction has runs (at least of length 1), so all 13 always take part. The
  GLCM rule about empty directions does not apply: in a one-slice ROI the 9
  directions with a z step count, with runs of length 1.
- When the ROI lies in one slice (a plane of constant z), the CLI writes a note to
  stderr for the direction-based families, GLCM and GLRLM: "3D texture features
  dominated by through-plane directions". It describes GLRLM; GLCM values then come
  from the 4 in-plane directions only.
- N_g does not enter any GLRLM formula except as the size of the matrix.
- `--max-levels` applies to all texture families.

## GLSZM (3D)

Family `glszm_3d` (KOBO): zones of equal grey level, 26-connected.

- A voxel outside the ROI does not link two others.
- No dense matrix is built: a zone can be as large as the ROI, so the features are
  computed from the list of zones.
- `--max-levels` applies to all texture families: it guards against configuration
  errors. Memory does not require it for this family.
- There is no one-slice note: zones have no direction.

## GLDZM (3D)

Family `gldzm_3d` (KOBO): the zones of the GLSZM, indexed by their distance to the
ROI edge instead of their size.

- Zones are 26-connected. Distance uses face neighbours (6-connected); an edge voxel
  has distance 1, and the image border counts as ROI edge.
- Holes inside the ROI are edges too.
- A zone takes the smallest distance of its voxels.
- Distances come from the morphological mask, zones from the intensity mask. The two
  are the same until re-segmentation exists (M3b).
- Every zone of the digital phantom is at distance 1, so it does not test the
  distance map. CT configurations C, D and E do, and pass.
- In a one-slice ROI every distance is 1, because the slices next to it are outside
  the ROI. There is no note for this, as GLDZM is not direction-based.
- `--max-levels` applies.

## NGTDM (3D)

Family `ngtdm_3d` (KOBO), neighbourhood of Chebyshev distance 1.

From the manual:
- A voxel counts if at least one neighbour is in the ROI; the mean uses only those.
- Coarseness is at most 1e6, also when its denominator is 0.
- With one grey level, contrast and busyness are 0. Strength is 0 when all
  differences are 0.

Where the manual gives no rule:
- Busyness is `nan` if its denominator is 0 with more than one grey level, for
  example levels 1 and 2 with twice as many voxels of level 1.
- Every feature is `nan` if no voxel has a neighbour, and the CLI says so on stderr.

Only the grey levels present enter the formulas, so N_g does not change the values.
`--max-levels` applies. There is no one-slice note: the family is not
direction-based.

## NGLDM (3D)

Family `ngldm_3d` (KOBO), neighbourhood of Chebyshev distance 1, coarseness
parameter alpha 0. Other distances and alpha values are not offered.

- Every ROI voxel is a centre; neighbours outside the ROI add no dependence. So
  N_s = N_v, and dependence count percentage is always 1.
- A voxel without neighbours has dependence 1, so no feature is undefined for a
  non-empty ROI.
- N_g does not change the values. `--max-levels` applies.

## Intensity-volume histogram

Family `intensity_volume_histogram`, IBSI's three cases:

- Discrete (default): every ROI value is an integer, step 1, range G from the
  re-segmentation bounds, or the ROI minimum and maximum where there is none. With
  other values the family is left out, with a note.
- `--ivh-bin-size`: continuous values; bin centres; G from the first to the last
  centre. A value on the upper bound goes into the last bin. If the range is not a
  whole number of bins, the last bin reaches past it.
- `--ivh-bin-number`: arbitrary units; G = [1, N].
- Undefined values are `nan`: volume fractions when G has one intensity; an
  intensity when even the highest of G is held by more than the asked fraction. The
  manual gives no rule.
- The area under the curve (9CMM) has no reference values and is not computed.

## 2D and 2.5D texture

A slice is a plane of constant z. In plane there are 4 directions and 8 neighbours,
and GLDZM distance uses the 4 face neighbours within the slice.

- GLCM and GLRLM, averaged (BTW3, JJUI): an empty matrix is left out of the mean.
- GLSZM, GLDZM, NGTDM, NGLDM in 2D: the mean over the slices that have ROI voxels;
  for NGTDM, over those with at least one pair of neighbours.
- Undefined values: see the averaging rule below.
- N_g is that of the whole ROI, not of the slice.

## Averaging over matrices (rule of this library)

This applies to every mean over matrices: 3D directions (ITBB), 2D (BTW3, SUJT,
8QNN) and 2.5D directions (JJUI).

- A feature value that is undefined for one matrix is left out of the mean of that
  feature only. The other features of that matrix still count.
- If it is undefined for every matrix, the result is `nan`.
- No fixed value is ever substituted. (Values the manual itself defines, such as
  coarseness at most 1e6, are not substitutes.)
- stderr names each affected family and feature with the number of values left out.
- A matrix with no entries at all (a direction without voxel pairs, a slice without
  ROI voxels or neighbours) is not a matrix: it takes no part and is not counted.

Typical cases are correlation and information correlation 1 where a slice holds one
grey level, and busyness where its denominator is 0. IBSI gives no rule. The IBSI
reference values do not test this one: none of them needs it.

## Local intensity

Family `local_intensity`: the mean intensity in a sphere of 1 cm3 (radius 6.2 mm),
around the brightest ROI voxel (VJGA) and at its highest over all ROI voxels (0F91).

- A voxel belongs to the sphere if its centre is within the radius.
- Neighbours outside the ROI count, as the manual says. Distances use the spacing,
  after interpolation if any.
- At the image border only the voxels inside the image are averaged. The manual does
  not say; the digital phantom references (2.6 and 3.1) pass this way.
- Voxels without a finite value are left out of the mean.
- The crop to the ROI keeps a margin of one sphere radius for this family.

## Morphology

Family `morphology`, the 25 features that have IBSI reference values. The oriented
bounding box and minimum volume enclosing ellipsoid features have none and are not
computed.

- Mesh: marching cubes at level 0.5 on the morphological mask, padded with zeros.
  The 256-case triangle table is from PyMCubes, the corner and edge definitions from
  PyRadiomics (`src/marching_cubes_tables.h`, both BSD 3-Clause). Mesh values depend
  on the algorithm.
- The mesh must be closed, or its volume depends on where the origin lies. An
  earlier version used PyRadiomics' 128-case table with the complement for the other
  cases, which leaves gaps at ambiguous faces: cropping one BraTS case moved its
  volume by 0.06%. `test_mesh_shift` checks that shifting random masks changes
  neither volume nor area.
- Because of this, mesh values differ slightly from PyRadiomics. On BraTS-GLI-00000
  (whole tumour, 57,305 voxels): volume 57224.8 here and 57215.6 there, area 10669.6
  and 10661.6.
- Spacing comes from the image header (mm). The bounding box is aligned with the
  image axes; rotations in the header are not applied.
- Principal axes: the covariance of the voxel centres is divided by N - 1. The
  manual does not say; the digital phantom references require it (with N, the minor
  and least axis lengths are outside their tolerances).

  Evidence: with N, these four codes fail on the digital phantom.

  | Code | Feature | With N | Reference | Tolerance |
  |---|---|---|---|---|
  | P9VJ | minor axis length | 9.245 | 9.31 | 0.06 |
  | 7J51 | least axis length | 8.478 | 8.54 | 0.05 |
  | 6BDE | volume density (ellipsoid) | 1.197 | 1.17 | 0.01 |
  | RDD2 | area density (ellipsoid) | 1.374 | 1.36 | 0.01 |
- Area of the enclosing ellipsoid: Legendre series up to nu = 20, as in the manual.
- Moran's I and Geary's C are exact over all pairs of intensity voxels, each pair
  once, with no subsampling: about 9 s for 115,000 voxels, growing with the square
  of the count. Above `--max-pair-voxels` (default 20000) the two are `nan`.
- Convex hull: own code (`src/hull.c`), compared with SciPy in
  `tests/compare_hull.py`. Fewer than 4 points, collinear or coplanar points give
  `nan` with a note. The mesh of a non-empty mask always spans a volume.
- `nan` cases: enclosing ellipsoid densities of a flat ROI (least axis 0), Moran and
  Geary with one voxel or constant intensity, centre of mass shift if the
  intensities sum to 0.
