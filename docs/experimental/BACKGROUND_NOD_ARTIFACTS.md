# Nod-aware artifact flags for median backgrounds

**Exploration, 2026-11-30:** sparse flags are worth testing for background
spectra, but the present experiment does not justify changing the default or
rerunning the full pipeline. No production code or input science files changed.

## What was tested

The existing background extractor takes spatial medians of finite SCI values;
it does **not** consult DQ for this calculation. Flags alone would do nothing.

I tested 79 original PRISM S2Ds: the 55-source assessment sample and 24 other
slits in those visits. Of the latter, 22 have trace significance <10; these are
low-trace controls, not certified blank sky. CAL v2 detection ran separately
within each transverse group, requiring at least three distinct nods. All
background exposures were retained; no brightest-source group selection was used.

Suspect CAL samples were projected with the pipeline's square/pixfrac=1 drizzle
onto each **existing S2D's WCS and shape**. Every output pixel receiving a
suspect footprint was excluded from the median. Original row exclusions and
wavelength grids were held fixed. Each unmasked calculation matched the actual
background extractor to absolute tolerance 1e-12 MJy/sr. CAL/S2D hashes were
verified unchanged after both 79-spectrum trials.

A second variant adds a provisional raw-sky veto: keep a v2 flag only when
unfiltered brightness disagrees with directly mapped other-nod sky by at least
2 conservative combined ERR, after a gradient allowance, with the same sign as
the proposed defect. No-reference edge inferences are dropped. This is a
candidate safeguard, not a calibrated false-discovery threshold.

## Measured effects

Statistics below pool wavelength bins in the **22 low-trace controls**.
Relative changes use background magnitude >=0.05 MJy/sr.

| Measure | CAL v2 footprint mask | With raw-sky veto |
|---|---:|---:|
| Usable spatial samples excluded | 0.685% | 0.560% |
| Spectral bins changed (>1e-10 MJy/sr) | 1.90% | 1.53% |
| 99th-percentile absolute fractional change | 0.290% | 0.162% |
| Largest individual fractional change | 5.27% | 5.96% |
| Newly missing wavelength bins | 0 | 0 |

Across all 79 spectra, the original mask excluded 0.534% of usable samples and
changed 2.96% of bins. Source-containing slits reached 20.9% local changes;
these are not representative of clean sky. Both variants left some bins with
only three rows. Fewer flags do not guarantee a smaller change in a median.
No additional whole-row exclusions arose in this sample.

![Local and full-spectrum changes](/Users/jrrigby1/AI_experiments/Temp/Nod_artifact/investigation/background_nod_trial/background_mask_effect.png)

## Safeguards and limitations

- Twelve common-sky injections covered a narrow 1.0833-micron line and broad
  3.3-micron emission in six eligible groups from five visits. One common flux
  amplitude per group was used (20 times group median ERR; ERR held fixed).
  Original v2 added flags reaching 8 and 4 usable S2D pixels in two broad cases.
  The raw veto removed those additions. Its remaining 43 new native edge flags
  in another case projected outside the usable background rows. None of these
  twelve raw-veto cases added usable-background exclusions. This is limited
  coverage, not proof of general sky preservation.
- The raw veto retained the January defect in **18/18** exposures. Of 15 known
  three-copy candidates, complete recovery fell from 12 to 10; five became
  partial, none wholly missed. The four-dither example is skipped by both
  group-safe methods because its transverse groups lack three nod positions.
- Twenty-eight of 79 products had no eligible group: unchanged does not mean
  artifact-free. The masks also cannot identify contamination without CALs.
- Output masking discards clean contributions mixed into the same S2D pixels.
  In 11 active controlled same-grid resampling pairs, its maximum change was
  typically larger than native-sample removal (median ratio 1.42 for v2;
  1.61 with the veto). These pairs omit Stage3 outlier rejection and isolate
  the intervention; they are not reconstructions of the delivered S2Ds.
- Matched random-row masks produced comparable changes in many cases: only
  18/51 active v2 cases, or 15/51 veto cases, exceeded their 12-placebo
  95th-percentile maximum change. A changed median alone does not establish
  improved accuracy. Those small placebo sets are diagnostic, not p-values.
- Projection starts from pre-Stage3 CALs. Some proposed contributors may
  already have been rejected during the original Stage3 run, so an existing
  S2D footprint mask can overexclude. Validation here is PRISM only.

## Suggested next implementation

Pilot an **optional external mask** consumed explicitly by background
extraction, with input hashes, native evidence, projected footprints and
before/after sample counts. Apply exclusions after defining the original row
mask; do not replace science values with corrected/interpolated estimates.
Reject or report masks that leave insufficient spatial support. Keep this off
by default while testing additional blank-sky visits, sky gradients, broad
features, and known-artifact recovery.

For a final science correction, native CAL flags followed by background
resampling preserve clean contributions better than dropping mixed S2D pixels.
Keep the background association and its outlier settings, combine all intended
background groups, and apply detection separately within each eligible sky
strip. This would require **Spec3/resampling and background extraction**, not
Detector1 or Spec2. An external-mask pilot would require only extraction.

Scripts, per-spectrum arrays, flags, checks and aggregate results:
[experiment directory](/Users/jrrigby1/AI_experiments/Temp/Nod_artifact/investigation/background_nod_trial/)
and [summary JSON](/Users/jrrigby1/AI_experiments/Temp/Nod_artifact/investigation/background_nod_trial/summary.json).

## Notebook implementation

The optional `FIND_NOD_ARTIFACTS` branch now applies the tested raw-veto
algorithm to deep-copied CAL samples during Spec3, immediately after the normal
combined CAL save and before outlier detection. All exposures remain in the
background association. Pixel replacement and adaptive trace oversampling are
skipped so rejected samples stay excluded during resampling. The original
background extraction routine is unchanged; the earlier DQ/external-mask
integration remains reverted. The current notebook enables the option by default and writes separate
L3/background directories.

See [notebook settings and output details](../../src/nirspec_ninja/pipeline/README.md#nod-aware-background-s2ds).
