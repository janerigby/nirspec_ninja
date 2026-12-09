# Outlier-rejection policy for fixed-slit discrete sources

Purpose: preserve valid source flux while excluding detector defects. This
policy applies to the CAL-based discrete-source extraction; it does not change
the main LEGGOS/Spec3 or zodiacal-background reduction settings.

## Implemented source policy

- Start with original CAL exposures, before generic Stage3 rejection. Reject
  CRF inputs and CALs already marked with Stage3 OUTLIER flags.
- Separate transverse slit pointings; never use off-source positions as
  rejection evidence or include them in the selected source average. Extract
  only the brightest eligible transverse group.
- Retain original detector-quality masks and the targeted CAL detector v2.
  Record an explicit detector skip when a group has fewer than three nods.
- Skip generic Stage3 reference-image outlier rejection. Go directly from
  detector-masked CALs to final inverse-variance resampling. This does not
  disable all bad-pixel rejection or change final combination weights.
- Keep automatic post-combination nod-pattern masking off in this path.

This is the default in source_cal.py, source_preparation.py,
wrap_extract_sources and the notebook's discrete-source worker. Products
record S_OUTLIR=SKIPPED and targeted-mask provenance; cache reuse validates
that generic rejection was skipped. CSV names, columns, units and header
syntax are unchanged. Explicit legacy S2D extraction cannot restore already
rejected measurements and is not the corrected default source path.

## Why

Two different failures must not be conflated:

1. Across-slit moves change source coverage. Treating different sky strips as
   repeats can manufacture spectral breaks, as confirmed for
   VID08060009001/S200A2 near3.8µm.
2. Even within one transverse group, an undersampled source ridge can disagree
   with the resampled reference and be rejected as an outlier. For
   VID01212008001/S400A1, the transverse span is only0.0055″ across a0.395″
   slit. Generic rejection nevertheless removes a source-core detector row
   in nod2 across much of2.5–4µm. These ridge pixels were assessed as valid
   source signal, consistent with PSF undersampling.

Disabling generic rejection for that source restores4.15% of band-integrated
flux versus the default reference settings, or4.4–4.5% versus the two tested
reference alternatives. Median per-bin recovery is about5%, reaching10%.
Exempting only source pixels reproduces disabling the generic step everywhere
to within0.01%, establishing that background changes are not the cause.

The targeted CAL masks still exclude all samples of the strong January pixel
and three April detector coordinates checked. Generic rejection added no
protection at two tested weaker coordinates, whose residual samples remain a
known limitation. Eleven extractable sources were compared, not every current
source or observing mode. These tests do not establish complete artifact
rejection, an empirical noise model, or source-safe generic rejection elsewhere.

## Separate issue: red reference coverage

The default global weight cutoff can exclude almost all4–5.3µm data from the
outlier comparison image. It does not remove all red final-spectrum data;
instead, defects escape rejection without a finite comparison reference.
Both exposure-time reference weights and disabling the IVM cutoff repair
coverage in the tests, but both can still clip valid undersampled lines.
Therefore fixing reference coverage alone does not justify re-enabling generic
rejection for discrete-source extraction.

## LEGGOS and zodiacal-background recommendations

Do not disable generic rejection globally on the basis of this fixed-slit
source test. LEGGOS primary MSA/IFU spectra and diffuse-background measurements
need their own source-preservation and detector-defect tests. Existing settings
remain unchanged by this policy.

For both projects, the missing red comparison reference deserves correction:
audit finite reference coverage by wavelength and independent-exposure count,
then test a local/wavelength-relative coverage criterion against exposure-time
reference weights. Keep final science weights separate from this choice.

For primary compact targets, include undersampled continuum/line and dither-
phase controls before generic rejection is accepted. Do not apply the FS-only
CAL detector to primary MSA/IFU data without mode-specific validation.

For zodiacal work, retain detector/outlier protection while testing the red
coverage repair. Validate diffuse continuum, absolute surface brightness,
PAH3.3µm and HeI1.083µm preservation, mask completeness and detector-fixed
residuals. The compact spatial-ridge failure is not evidence that turning
rejection off improves diffuse zodiacal spectra; spectral-line sampling can
still matter. Small transverse moves may remain combined for genuinely smooth
sky after source contamination and spatial gradients are checked.

## Evidence

Current source report:
/Users/jrrigby1/AI_experiments/Temp/FS_source_CAL/sample_calv2/REPORT.md.
Compact rejection tests, native-pixel maps and disabling analysis:
/Users/jrrigby1/AI_experiments/Temp/FS_source_CAL/weight_comparison_registered/REPORT.md.
Generators are in scripts/experimental/. See OUTLIER_REFERENCE_WEIGHTING.md
for the controlled weighting comparison. Original inputs and user selections
are not edited by this policy.
