# Nod-aware rejection for background S2Ds

To regenerate backgrounds from existing Spec2 CALs, enable `FIND_NOD_ARTIFACTS`,
`RUN_LEVEL3` and `RUN_EXTRACT`. Leave Detector1, masks and Spec2 switches off.
The notebook enables this option by default. Corrected products go to `L3_destripe_nodaware/`
and `L3_extracted_nodaware/`; the original reduction directories are retained.

Spec3 first saves its normal pre-outlier combined CAL. An in-memory copy then
receives the tested CAL v2 flags plus raw-sky veto, separately in each transverse
pointing group. All background exposures are retained. At least three distinct
nods are required within a group; unsupported groups and non-PRISM data are
explicit skips. Standard Spec3 outlier settings remain in effect. Pixel
replacement and adaptive trace oversampling stay off so flagged samples cannot
be replaced or moved before resampling. Explicit conflicting settings raise.

Working flagged CALs are saved under `_background_nod_inputs/`; per-source JSON
reports record decisions, counts and skips. The root combined CAL is saved
before the flags and remains available to the separate discrete-source path.
Use the corrected **S2D** background CSVs; a median made from that root CAL
still uses the unmodified CAL samples. No background DQ reader, external S2D
mask, or new S2D extension is introduced by this option.

This is an experimental, PRISM-validated option. It preserves clean contributions
inside mixed output pixels; results need not equal the earlier S2D-footprint
mask test. Review sky features, coverage and diagnostics before adopting results.
See [background option usage](README.md#nod-aware-background-s2ds).
