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

- N_g is the number of discretisation bins: the bin number, or the highest grey
  level with fixed bin size. It is not the count of distinct levels in the ROI. The
  manual's wording ("grey levels present") can be read either way; the phantom
  reference values of the normalised features match this reading.
- Rule of this library: with "averaged", a direction without any neighbouring pair
  has no matrix and is left out of the mean. IBSI gives no rule.
- Undefined values are NaN: correlation and information correlation 1 when only one
  grey level occurs, and every feature when the ROI has no neighbouring voxels.
- The matrix is dense, so at most 4096 grey levels are accepted. Beyond that the
  run stops with an error.
