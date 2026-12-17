# Feature notes

Choices made where the implementation needs more than the IBSI reference manual
states, and tie rules that are easy to confuse.

## Discretisation

Bin edges are evaluated in double precision, with no tolerance. A value that is
meant to lie on an edge but is stored slightly below it goes into the lower bin:
with a minimum of 0 and a bin size of 0.1, the double 0.3 is in bin 3, not bin 4.
Integer intensities with integer bin sizes, such as HU with 25 HU bins, are not
affected.

With fixed bin number, a value just below the maximum can round up past the last
bin. It is kept in bin N, where exact arithmetic would put it.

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
- fixed bin size: the bin of the ROI maximum, counted from the bin minimum. Whether
  an upper re-segmentation bound should set it instead is decided in M3b
  (docs/PLAN.md).

The intensity histogram and the GLCM use the same N_g.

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
