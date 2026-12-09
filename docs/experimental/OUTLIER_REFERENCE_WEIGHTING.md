# Outlier-reference weights: decision still open

Purpose: explain the long-wavelength rejection failure and separate possible
repairs from the final science-combination weights. No new weighting default
is authorized or implemented by this note.

For discrete FS sources the decision is now to skip generic Stage3 rejection,
retain targeted CAL masks and keep final IVM weighting. See
FS_OUTLIER_REJECTION_POLICY.md. The reference-weight choice remains open for
the main LEGGOS and zodiacal-background workflows, where generic rejection
has not been disabled by the source policy.

## What failed

The default outlier-reference builder masks resampled samples below
`maskpt * sigma_clipped_mean(weight)` per comparison image (`maskpt=0.7`).
That is one threshold across the image, not a wavelength-relative criterion.
Inverse-variance weights vary strongly along a PRISM spectrum. Valid red pixels
can therefore fail the threshold simply because their calibrated variance is
larger than blue pixels' variance. In the January example, the median reference
has no finite data from4–5.3µm, so defects there have no reference for rejection.
This does not establish that inverse-variance weighting is intrinsically wrong
for combining measurements at the same wavelength.

## Why exposure-time weights were proposed

They remove the strong wavelength dependence of calibrated inverse variance
from reference eligibility, while preserving an exposure/coverage weight. The
pipeline already supports this option, making it a small diagnostic change.
Only the outlier-reference construction changes; final science resampling can
retain inverse-variance weights. This is a practical workaround, not a unique
or statistically demonstrated best solution. It can admit noisy samples and
can make a noisier reference when exposures differ in noise.

## Existing controlled tests

| Outlier-reference choice | January known defect | April three known defects |
|---|---:|---:|
| IVM, maskpt0.7 | 0/18 exposure samples rejected | 0/9 |
| Exposure-time, maskpt0.7 | 18/18 | 7/9 |
| IVM, maskpt0 | 18/18 | 7/9 |

Thus removing the global cutoff while retaining IVM already repairs the tested
coverage failure and recovers the same target samples as exposure-time weights.
These are targeted recovery counts, not whole-spectrum false-rejection rates.
Evidence: Temp/Nod_artifact/investigation/outlier_settings_summary.json and
compare_outlier_settings.py. Original files are unchanged.

## Alternatives and next comparison

- Retain IVM and lower/disable maskpt. Most direct test of the diagnosed cutoff;
  it can admit weakly covered or noisy edge samples, so retain positive weight,
  detector-quality and adequate independent-coverage requirements.
- Retain IVM but make the weight threshold relative to wavelength/local coverage.
  This targets spectral dynamic range while still screening low coverage; it
  requires code and validation near gaps/edges rather than tuning a global number.
- Use exposure-time or equal eligible-exposure weights only for the reference.
  Simple wavelength-independent coverage, but less discrimination by noise.
- Use the new CAL detector as an additional, independent artifact check. It
  addresses detector-fixed residuals but does not repair a missing Stage3
  reference or guarantee source-safe rejection on its own.

First compare IVM+maskpt0 against exposure-time+maskpt0.7 with identical valid
transverse groups, rejection thresholds and final IVM combination. Measure
reference coverage, recovery of known defects, extra flags on real continuum/
lines, new missing bins and uncertainty effects. Then decide whether a local
coverage criterion is needed. Across-slit source separation remains required
under every weighting scheme.
