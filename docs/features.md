# Feature notes

Choices made where the implementation needs more than the IBSI reference manual
states, and tie rules that are easy to confuse.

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
