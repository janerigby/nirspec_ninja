# Known issue: blank red region in the Level3 outlier reference

Purpose: warn about ineffective long-wavelength defect rejection in tested
NIRSpec PRISM reductions and preserve the distinction from source-flux clipping.

**Status: diagnosed; a general fix is pending.** In JWST3.0.0 FS PRISM examples,
default inverse-variance reference weights plus the global maskpt0.7 cutoff
exclude almost all valid4–5.3µm samples from the median comparison image.
The image exists, but its red portion is blank/NaN. The final red science
measurements are not all discarded; bad pixels survive without a finite
reference against which to reject them.

The default threshold is maskpt times a sigma-clipped mean of nonzero finite
weights across the image. In JWST3.0.0/stcal1.19.1, these IVM weights use
1/VAR_RNOISE, not inverse total variance. Wavelength-dependent calibration
strongly changes this variance in surface-brightness units. A single global
cutoff therefore confuses spectral sensitivity with poor exposure coverage.
The finding recurs in all 12 tested FS PRISM source/slit groups, spanning
2022–2026 and S200A1/S200A2/S400A1; it is not specific to January.

## Affected products and IFU distinction

- **FS extracted backgrounds:** the standard Spec3 FS path still uses this
  rejection reference. Surviving red defects can enter background products,
  although limited median-sky comparisons show no apparent material impact
  so far; see the measured comparison below.
- **FS extracted discrete sources:** spectra extracted from generic Spec3
  products can retain red defects. The current CAL-based source path instead
  skips generic rejection and retains targeted masks. Repairing reference
  coverage alone would not address the separate demonstrated clipping of
  valid undersampled source signal by generic rejection.
- **IFU data:** this particular failure does not apply to standard NRS_IFU
  processing in the checked JWST3.0.0 pipeline. Spec3 explicitly routes IFU
  inputs to a different algorithm based on detector-neighbor differences,
  their minimum across exposures, local normalization and a percentile cut.
  That algorithm does not use the weighted median reference or maskpt cutoff.
  Thus the FS finding does not establish a red-rejection blind spot in LEGGOS
  IFU cubes. This distinction does not rule out other IFU rejection problems.

The mechanism has not been established for all gratings or tested here on
primary MSA products. An IFU cube can still inherit a biased FS background
if that background is supplied for subtraction; that would be an indirect
background-subtraction effect, not this failure in IFU outlier detection.

In controlled tests, IVM with maskpt0 and exposure-time reference weights both
restore red coverage and reject25/27 known detector samples, versus0/27 for
the default. These alternatives are not complete source-safe fixes: both can
clip strong undersampled lines. Final combination weights remained IVM.

**Current behavior:** main LEGGOS/Spec3 and zodiacal-background settings are
unchanged and still enable generic rejection. Discrete FS source extraction
instead uses original CALs, transverse grouping and targeted CAL masks, with
generic rejection skipped. That separate policy avoids demonstrated source-
ridge clipping; see [source policy](experimental/FS_OUTLIER_REJECTION_POLICY.md).

## Median sky impact: limited tests, 2026-11-30

The red-reference issue does not appear to materially affect the extracted
median background sky in the limited comparisons examined so far. In the
explicit matched test of 2026-04-06 / VID08018003001 / S200A2, the same three
original CAL exposures were combined with generic rejection off or with the
current IVM reference and maskpt=0.7. Both used final IVM weights and the same
12 sky rows outside the previously detected source trace. Original CAL DQ
was retained; additional targeted/nod masks were off in both runs.

The median sky spectra largely overlap. At 4–5.3 µm the maximum difference
was 1.2e-7 MJy/sr (2.0e-5 percent), consistent with numerical precision.
Shorter-wavelength differences reached about 2–3 percent in individual bins,
and 5.6 percent at the blue edge; the median signed difference was zero in
each tested band. This is one explicit median-sky example, not a survey of
zodiacal-background photometric accuracy. Near-identical red spectra are
consistent with ineffective red rejection; they do not establish that red
defects are absent or that rejection is working correctly.

Evidence: [comparison plot](/Users/jrrigby1/AI_experiments/Temp/FS_source_CAL/zodiacal_outlier_comparison/median_sky_comparison.png),
[spectra](/Users/jrrigby1/AI_experiments/Temp/FS_source_CAL/zodiacal_outlier_comparison/median_sky_comparison.csv),
and [settings/measurements](/Users/jrrigby1/AI_experiments/Temp/FS_source_CAL/zodiacal_outlier_comparison/summary.json).
The reproducible script is compare_sky.py in that evidence directory.

**Disposition:** leave production settings unchanged and move on from this
investigation for now. A general reference-coverage repair remains unresolved;
future changes require coverage and signal-preservation tests. Do not describe
this as missing red science data or a missing output file.

Resume with [RESTART_RED_REFERENCE.md](../RESTART_RED_REFERENCE.md), which lists
the runtime, exact evidence, reproducible scripts and proposed tests.
