# Restart context: experimental fixed-slit PRISM sources

Organization update (2026-12-09): this dated record moved here from its former location. Read [CONTEXT.md](CONTEXT.md) for current state; root paths and older sample totals below may be historical.

Updated2026-11-30. Start with USER_PREFERENCES.md and
[ASSESSMENT.md](/Users/jrrigby1/AI_experiments/Temp/FS_source_assessment/ASSESSMENT.md).
The repository-root ASSESSMENT.md is a symlink to this current report.
RESTART_SOURCE_CLASSIFICATION.md is a ready-to-use restart prompt.
SOURCE_CLASSIFICATION.md is the concise method/limitations reference.
Full old notes are in docs/experimental/archive/; old temporary output versions
were removed during housekeeping. Do not use archived results as current.

## Scope and current state

Goal: interesting serendipitous PRISM science, human reviews every chart.
No photometry, no production classifier, no huge new template downloads.
QSO templates disabled; use local grizli galaxy mixtures, stellar spectra and
all429 supplied Bobcat models. Retain point-source spectral LSF for all sources;
morphological broadening is a documented limitation. CAL-assisted extraction
and general feature-origin verification are explicitly deferred. No catalog
crossmatching or before/after comparison report.

Current output root: ~/AI_experiments/Temp/FS_source_assessment/ (stable alias
for FS_source_assessment_sig20_nod_masked).55 extractions,54 fitted reviews;
VID03215001003/S200A2 is below the corrected20 significance cut. Current family
suggestions51galaxy/3stellar; all54 assessed profiles labelledExtended.
The two width-limited fits are Extended with size-limit notes, not Uncertain.
These remain provisional model diagnostics, not secure source identities.

Latest implementation: three-copy matched score catches15 additional groups
in11files, including December4.225µm and April4.216/5.109µm patterns.
Joint≥7, each copy≥2, two≥3, similar amplitudes, aligned column, nod spacing,
compact footprints and valleys. Controls at deliberately wrong spacings each
found1candidate across55files; not a calibrated7σ test.42 initial regression
checks passed, then43 with legend test. Dataset products/input hashes verified.
Affected sources re-extracted/refitted; other fit results retained. All plots
refreshed. Legends omit pointLSF and bracketed indices; galaxy legend names the
FSPS mixture and leading component A_V (not whole-galaxy dust inference).
Current results/evaluation files live beside ASSESSMENT.md.

## Key sources

- 2025-12-28 VID08060009001/S200A2: deep spectrum, custom0.05µm background
  smoothing; backgrounds exclude3σ wings (rows7–25). Suggestedz~3.393,
  not confirmed; continuum jump/source-background interpretation remains open.
- 2026-01-12 VID06368040001/S200A1: original confirmed detector-fixed defect
  near4.99µm; NRS1(1464,1075)one-based, bright in all18CAL exposures.
  WCS maps it to three S2D spots.11JUMP_DET-only,7unflagged, noHOT/DO_NOT_USE.
  It is now masked; suggested galaxyz~3.797 remains provisional.
- 2026-04-06 VID08018003001/S200A2: weak3-copy4.216/5.109µm features nowmasked.
- 2023-12-04 VID01214005001/S200A2:4.225µm triple nowmasked.
- 2024-02-14 VID01176311001/S200A2:5.005µm remains unresolved/suspicious,
  four-point dither and blended spatial profile; too narrow for adoptedLSF.
  Do not call this confirmed real or a CAL-confirmed artifact.

## Data and policies to preserve

Input S2Ds: ~/AI_experiments/Temp/Prism/ (2284files).
Original extracted CSVs: ~/AI_experiments/Temp/FS_sources/ (459screenedinputs).
Copied CAL files in Temp; spectra.tar in References_and_Tools; compact Bobcat
cache in Temp/nirspec_ninja_templates. Preserve these and all user selections.
Screening files: Temp/PRISM_L3files_bad_obs_visit_ids.txt and prism_vetted_glow3.txt.
Current report's ledger/policy/selection JSON preserve hashes/reasons/config.
Reject listed bad visits, four additions, V1249*(Neptune), medianGLOAMED>10,
and confirmed/weakglow visits. No non-flat cut. Fit masks1.03–1.14 and3.15–3.45µm.
Background guard3σ; default smoothing0.5µm, only the deep Dec28/A2 source0.05µm.
All aperture/mask sidecars matter; masked aperture bins intentionally haveNaN flux.
CSV columns/headers/units must not change without permission.

## Code / commands

Existing science modules retain fixed_slit import paths and are marked
EXPERIMENTAL. Proposed placement/catalog:
src/nirspec_ninja/fixed_slit/experimental/README.md.
New reusable glue: experimental/assessment.py, workflow.py, refresh.py.
Avoid ad-hoc Temp scripts; archived prototypes are historical only.

Python runtime:
/Users/jrrigby1/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/bin/python
Use MPLCONFIGDIR=~/AI_experiments/Temp/mplconfig and PYTHONPATH=src for tests.
Do not use system python3/git: unavailable Xcode developer-tools launcher.

From the repo, with that runtime:

- `scripts/assess_fixed_slit_sources.py ~/AI_experiments/Temp/FS_source_assessment/assessment_inputs.json --output ~/AI_experiments/Temp/FS_source_assessment`
  Add `--ranks 19,39` for a subset. Do not rerun automatically at restart.
- `scripts/experimental/source_analysis/refresh_fixed_slit_assessment.py ~/AI_experiments/Temp/FS_source_assessment`
  redraws saved extraction/review figures, no spectral fitting.
- `scripts/find_nod_artifacts.py INPUT --output REPORT.json` proposes masks only.
- `scripts/experimental/validate_source_sample.py ~/AI_experiments/Temp/FS_source_assessment`
  validates this55-source dataset (expected counts are deliberately specific).

Next session: open the current report, inspect the user's chosen sources,
and follow their next experiment. Do not restart selection or download assets.

2026-11-30 source follow-up: CAL/CRF confirms that across-slit moves plus
Stage3 source rejection manufacture the deep December source's~3.8µm break.
Its current redshift suggestions are not physically interpretable. The original
reduction targeted diffuse zodiacal light; source coverage changes require a
different combination policy. A55-source footprint audit flags22 products with
transverse spans exceeding slit width (risks, not22 confirmed failures).
Known issue and requested proposal: docs/experimental/DISCRETE_SOURCE_EXTRACTION.md.
CAL/CRF diagnosis is complete. The initial CAL source extraction is now
implemented in source_cal.py, with separate S2DnodN products and only the
brightest eligible position extracted. The full CAL rerun is now in
Temp/FS_source_CAL/sample_calv2/REPORT.md:55 CALs available,30 extracted
spectra,162 separate2D products,24 unsupported cases, one missing source
reference. Thirteen unsupported cases have old S2D source positions outside
all CAL footprints. Original55-source products are unchanged; no new redshift
fits have been made. Generic rejection is OFF for sources by policy; CAL masks
and final IVM remain. See docs/experimental/FS_OUTLIER_REJECTION_POLICY.md.
Superseded pilot outputs were removed; current products and compact rejection
evidence remain in FS_source_CAL. Slit-loss and
wavelength-shift corrections remain limitations; consult the fixed-slit README.

Visual nod-score review report: repository-root NOD_ARTIFACT_REPORT.md links
to the current output report.20 diagnostic PNGs cover all15 joint-rule groups,
the CAL-confirmed reference, a plausible retained source line, the unresolved
four-dither feature and2wrong-spacing controls. Each shows original2D spectral
excess with actual pink masks, spatial profile, and current extraction with
lost aperture bins shadedpink. Orange boundaries are interpolated through
missing geometry entries for display/overlap checks only. Spectra/fits unchanged.
Generator: experimental/artifact_report.py and scripts/experimental/report_nod_artifacts.py.
All images/links checked; assessment links to the report for restart.
