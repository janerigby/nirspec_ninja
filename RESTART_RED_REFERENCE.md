# Restart: Level3 outlier-reference coverage at red wavelengths

Investigate and repair the missing long-wavelength comparison reference for
LEGGOS and the fixed-slit zodiacal-background project. Start a separate chat
with this file. The current chat completed the discrete-source policy and
cleanup; do not restart source selection or bulk reductions automatically.

## Start here

Read USER_PREFERENCES.md, docs/LEVEL3_RED_REFERENCE_KNOWN_ISSUE.md and
docs/experimental/FS_OUTLIER_REJECTION_POLICY.md. The user is a scientist:
be concise, distinguish facts from hypotheses, and preserve data formats.
Explain why a proposed change addresses the specific failure before adopting it.

Repository: /Users/jrrigby1/AI_experiments/Coding/nirspec_ninja.
Use this Python, not the system Python/git Xcode launchers:
/Users/jrrigby1/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/bin/python.
Set PYTHONPATH=src and MPLCONFIGDIR=/Users/jrrigby1/AI_experiments/Temp/mplconfig.
For deterministic diagnostic runs, OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1.
Tested pipeline environment is JWST3.0.0. Check installed versions when resuming.

## What is actually wrong

Generic Level3 rejection builds a median comparison image, blots it into each
exposure, and flags discrepant pixels. In tested FS PRISM cases the IVM weights
vary strongly with wavelength. A global cutoff
maskpt * sigma_clipped_mean(nonzero_finite_weights), with default maskpt0.7,
removes valid red samples before forming the comparison median. The comparison
image exists, but its red portion is nearly all NaN/blank. The final science
spectrum still contains red data; detector defects escape rejection there.

The January example has no finite reference from4–5.3µm. Across twelve selected
transverse groups, default red reference coverage was0.03% of otherwise usable
whole-slit pixels and0.01% within source apertures. This is verified for these
PRISM cases, not established for all gratings or primary MSA/IFU spectra.

Main run_jwst_spec3 and the notebook still enable generic rejection. No new
reference-weight default has been installed for LEGGOS/zodiacal reduction.

Relevant installed code: jwst/outlier_detection/spec.py and utils.py;
stcal/outlier_detection/utils.py:compute_weight_threshold;
jwst/resample/resample_spec.py. Repository entry points:
src/nirspec_ninja/pipeline/notebook_workers.py:run_jwst_spec3 and the stage
parameter dictionary in Reduce-and-extract_fixedslit-multicores_v2.ipynb.

## Keep the source policy separate

Two other failures were diagnosed and addressed for discrete sources:
- Across-slit moves sample different sources/throughputs. CAL exposures are
  now grouped by transverse sky footprint; only the brightest eligible group
  is extracted. This removes the false3.8µm break in VID08060009001/S200A2.
- Generic rejection clips the ridge of an undersampled source even with no
  meaningful transverse movement. For VID01212008001/S400A1, nod2 core pixels
  on detector row1010 were rejected. The user assessed these as valid source
  signal, consistent with undersampling. Disabling generic rejection restores
  about4.2–4.5% integrated2.5–4µm flux, up to10% per bin. Background changes
  are negligible. Source-only exemption agrees with all-generic-off to0.01%.

Implemented default: original CALs, targeted CAL detector v2/static masks ON,
separate transverse groups, generic Stage3 rejection OFF, final IVM combination
unchanged, post-combination nod-pattern masking OFF. Cached source products
must have S_OUTLIR=SKIPPED. Do not undo this policy while repairing red coverage.
It does not disable generic rejection for the main/zodiacal products.

## Alternatives already compared

Final science weights always stayed IVM. Only outlier-reference construction
changed, with otherwise identical rejection thresholds and source grouping.

| Reference | January defect samples rejected | April defect samples rejected |
|---|---:|---:|
| IVM, maskpt0.7 | 0/18 | 0/9 |
| IVM, maskpt0 | 18/18 | 7/9 |
| Exposure time, maskpt0.7 | 18/18 | 7/9 |

IVM without cutoff restored100% of red reference coverage; exposure-time weights
restored96.46% whole-slit and99.78% source-aperture coverage. Exposure-time
weights were proposed as an available workaround, not a uniquely justified fix.
The user specifically challenged jumping to that solution.

Both alternatives can clip strong compact sky lines at particular pixel phases:
4/16 placement trials for IVM without cutoff,3/16 for exposure-time reference.
Worst final extracted-line loss was3.74% for either. Injections were noise-free
additions to real CALs with original ERR held fixed, so they identify failures,
not calibrated false-positive rates. Eleven frozen baseline spectra/errors were
verified against saved CSVs to1e-8 relative tolerance. No new missing bins occurred.

## Evidence and reproduction

Inputs: /Users/jrrigby1/AI_experiments/Temp/Nod_artifact/.
All55 selected FS sources now have local CALs. Preserve original CAL/CRF/S2D
files, input/selection lists and templates. Do not download new libraries.

Evidence root: /Users/jrrigby1/AI_experiments/Temp/FS_source_CAL/.
- weight_comparison_registered/REPORT.md: validated comparisons, results.json,
  summary.json, test_settings.json, validation.json, reference/mask/spectrum NPZs.
- weight_comparison_registered/rank10_pixel_rejection/REPORT.md: native exposure
  masks, exact detector coordinates and source/background decomposition.
- weight_comparison_registered/generic_rejection_off/REPORT.md: source-policy
  impact, source-only counterfactual and detector protection checks.
- weight_comparison_phases/: line-placement/recovery results.
- sample_calv2/REPORT.md: current source report (30 spectra,162 separate2D
  products,24 unsupported cases, one without a saved source reference).
- sample_calv2/report_before_rerun_20261130/: original comparison sample index;
  its source manifests/products remain because test generators depend on them.
- cleanup_manifest_20261130.json: removed superseded pilots/logs; those paths
  are not current evidence. Do not try to reconstruct results from them.

Reproducible repository scripts in scripts/experimental/:
compare_outlier_reference_weights.py, summarize_outlier_reference_weights.py,
inspect_bright_source_rejection.py and analyze_generic_rejection_off.py.
Earlier dark-current/defect-origin evidence is in
Temp/Nod_artifact/investigation/PIPELINE_ARTIFACT_INVESTIGATION.md. Do not delete
that other investigation's products or confuse its prototypes with current code.

## Next scientific work

### Disposition after follow-up, 2026-11-30

The user chose to move on after limited comparisons showed no apparent
material effect of this issue on extracted median background sky. The explicit
April S200A2 comparison uses identical CALs, 12 fixed sky rows and final IVM
weights, toggling only generic rejection. Red median spectra agree to numerical
precision; shorter-wavelength individual bins can change by a few percent.
See docs/LEVEL3_RED_REFERENCE_KNOWN_ISSUE.md and
Temp/FS_source_CAL/zodiacal_outlier_comparison/ under the AI_experiments root.
This does not resolve the reference failure or demonstrate absence of surviving
defects. Leave defaults unchanged; do not resume investigation or reruns unless
requested. The following items are possible future work, not active tasks.

1. Reproduce and visualize the red-reference cutoff on a small diffuse FS case;
   trace wavelength-dependent weights separately from independent coverage.
2. Compare a wavelength/local-coverage criterion against lower/zero maskpt and
   exposure-time reference weights. Keep final science weights fixed. Do not
   adopt a new default solely because it catches the known pixels.
3. For zodiacal work, validate diffuse continuum, absolute surface brightness,
   PAH3.3µm/HeI1.083µm preservation, gradients, masks and residual detector defects.
   Compact spatial-ridge clipping does not by itself justify turning generic
   rejection off for diffuse sky; spectral sampling still needs testing.
4. For primary LEGGOS MSA/IFU data, add mode/source-specific preservation tests,
   including undersampled compact continuum and lines. The FS-only detector is
   not validated as a substitute for primary MSA/IFU rejection.
5. Propose the smallest defensible fix and diagnostics for red reference holes.
   Explain tradeoffs clearly. No broad production rerun or wholesale default
   change is part of this handoff.
