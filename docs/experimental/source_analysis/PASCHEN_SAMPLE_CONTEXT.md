# Current analysis: Paschen-selected galaxies

Organization update (2026-12-09): this dated record moved here from its former location. Read [CONTEXT.md](CONTEXT.md) for current state; root paths and older sample totals below may be historical.

Updated for the user's 2026-12-05 restart. This replaces the earlier 45-source
selection. Read USER_PREFERENCES.md before editing. Preserve spectra, extraction
calculations, user selections, CSV conventions, and previous results.

## Active request

Start from the full current catalog: spectrum human-rated Good, Galaxy family,
and redshift human-marked believable. Fit these candidates with the approved
NII constraint, then require at least one Paschen feature with **SNR >5**.
Do not inherit the old requirement of three precise emission features or
restrict to the old 45 sources. Produce a Balmer/Paschen count table and
measured-ratio and inferred-attenuation plots, retaining blue-line upper limits.
Counts are source spectra, not deduplicated galaxies. Show summary counts at
both SNR>=3 (the existing detection convention) and SNR>5 (the selection cut).
Keep the existing >=80% modeled-profile-coverage safeguard explicit.

Catalog: /Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0/
Use reports/good_sources.csv (human_review=good; best_family=Galaxy) and
metadata/redshift_review_decisions.json, decisions[source_product_id]
[believable_redshift] is True. Snapshot/selection plan and parent-candidate CSV
are in reports/paschen_selected_pp04/. Source dictionary keys must exactly
match the Source IDs in ASSESSMENT.md.

## Fixed scientific choices

- PP04/user range: -2.6 <= log10(F_NII6583_air/F_Halpha) <= -0.3. This is
  the brighter NII line only (6585.28 A vacuum in the catalog).
- Existing fixed NII brighter/fainter ratio=3.071. Therefore total NII blend
  fraction bounds are 0.0033187731211083006–0.39917828422554463. Fit each source
  freely within these hard bounds; no probability density within them is assumed.
- Hbeta amplitude is independent of total OIII. OIII5008/4960 is fixed at
  1/0.33189 =3.01304649. Same instrument model and joint continuum as before.
- Case B: PyNeb 1.1.32, Hummer–Storey h_i_rec_SH95.hdf5, T=15000 K, ne=100 cm^-3.
- Pair attenuation: CCM89 Rv=3.1. Ignore stellar absorption and do not add
  slit-loss/extinction corrections to the input spectra. Negative inferred Av
  stays visible as a diagnostic. No partial-covering model is authorized.
- Blue lines below SNR=3 are upper limits, not plotted detections. Use approximate
  3-sigma-equivalent spectral-profile limits, delta robust deviance=9. They are
  conditional, not calibrated coverage. Never substitute bootstrap quantiles.
  Joint Av lower profiles retain red-amplitude and blend/nuisance uncertainty.
  Check red=0; no finite Av bound if it lies in the profile confidence set.
  Missing coverage is not a nondetection. Do not invent a Balmer Av if both
  Balmer lines are undetected.
- Use 100 conditional parametric bootstrap refits for line uncertainties.
  Retain point-source PRISM response and approved widened continuum bounds.
- Preserve per-fit shape_parameters metadata. Legacy defaults retain old bounds
  for historical reconstruction; new fits explicitly call constrain_nii().

## Existing work and reusable code

- reports/precise_galaxy_lines/: all 93 former parent-candidate fits exist;
  screening_manifest.json contains all, manifest.json contains only old 45.
  These old fits used NII fraction 0–0.8 and cannot be selected as final results.
- reports/precise_galaxy_lines_pp04/: the old 45 have been fully refitted with
  approved PP04 bounds and 100 bootstrap draws. Same inputs/config may be reused
  only after verifying hashes, redshift, masks and saved constraints. Other
  current parent candidates must also receive PP04 fits before selecting Paschen.
- New output: reports/paschen_selected_pp04/. Keep old outputs unchanged.
- src/nirspec_ninja/line_fitting/nii.py: constrain_nii, restore_shapes,
  shape_metadata. Tests verify correct brighter-line conversion.
- scripts/experimental/source_analysis/refit_pp04_sample.py: worker supports refit/diagnostic from an existing
  fit, plus profile review generation. Current main is tied to old 45: use a
  new selection driver, not that old main as the selection.
- scripts/experimental/source_analysis/plot_hydrogen_attenuation.py --inputs-only exports hydrogen_lines.csv
  and exact PyNeb ratios without fitting fragile k(lambda) curves. The new
  request needs direct ratios and Av, not another full empirical k-curve run.
- scripts/experimental/source_analysis/compare_hydrogen_pair_attenuation.py: Av pair plots, tables and
  dictionaries. Extend with raw measured ratio panels for this request.
- scripts/experimental/source_analysis/extend_hydrogen_limits.py: full spectral profiles, baseline refinement,
  warm-start boundary repair, source-ID plots and upper-limit DataFrames.
  Update its Paschen anchor threshold to strict >5 for the new analysis;
  keep blue threshold at 3. Its current default anchors at >=3.
- Profile diagnostics compare approved NII bounds against total fraction 0–1.
  Strong descriptive tension: global and local robust-deviance improvement >=9.
  Boundary hits alone are not contradictions. Local residual RMS>2 is a separate
  manual-review flag. Earlier 45 had 34 boundary-limited fits and five poor local
  profiles, but no strong ratio-range tension; do not assume those counts for
  the newly selected sample. Broad diagnostic endpoint ratios are not physical
  ratio measurements. Model.jacobian is now bound-aware for fractions near 1.

## Runtime

/Users/jrrigby1/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/bin/python

Run from /Users/jrrigby1/AI_experiments/Coding/nirspec_ninja with PYTHONPATH=src
and MPLCONFIGDIR=/Users/jrrigby1/AI_experiments/Temp/mplconfig. Limit BLAS threads
to 1 per worker; four ordinary process workers are fine. No subagents are
authorized. Available tests: test_nii_constraint.py, test_line_fitting.py,
test_censoring.py, test_attenuation.py.

The user asked for context compression: this file is the compact restart record.
Continue the analysis in this chat; do not create a new chat or automation.

## Completed restart (2026-12-05)

All 93 current parents completed successfully: 45 verified identical PP04 fits
reused and 48 newly refitted. New selection contains 32 source spectra.
At SNR>=3 / SNR>5 respectively: >=2 Paschen =25/18; exactly2 =18/16;
>=2 Paschen + >=1 Balmer =25/15; >=2 Paschen + >=2 Balmer =20/7.
21 have Halpha and Hbeta >=3; 10 also have Paalpha and Pabeta >=3.
All selected keys verified against ASSESSMENT.md. 26 boundary-limited NII
solutions; no strong descriptive range conflict; four poor local profiles.
All 32 profile jobs completed; 173 numerical boundaries validated at deltaD=9
within 0.1, with no incomplete profiles. Nine flux limits across three sources
have no finite Av lower bound (Paschen anchor permits zero in joint profile).
Final REPORT.md, measured ratio and Av plots, limits and source-keyed pandas
pickle dictionaries are in reports/paschen_selected_pp04 under the catalog.
18 focused tests passed. Raw-ratio tick labels were simplified after visual QA.

## Hα endpoint sensitivity export (2026-12-07)

User requested original best-fit Hα and its uncertainties, plus `Halpha_low`
at the maximum allowed NII6583/Hα ratio (log=-0.3) and `Halpha_high` at the
minimum (log=-2.6). Hold the ratio exactly fixed and refit all nuisance
parameters. Do not replace the blend with a fixed-fraction rescaling without
refitting. Do not treat the endpoint estimates as confidence bounds or sort
values to manufacture a bracket. Keep the 32-source selection fixed.

Driver: `scripts/experimental/source_analysis/measure_halpha_endpoints.py`. Exact fixed coordinate is
removed from least_squares; original robust loss, priors, masks, point-LSF,
and remaining parameter bounds are retained. Three starting vectors where
available, tightened numerical convergence, no new bootstrap for endpoints.
Original Hα uncertainties are derived from each original joint bootstrap
sample: blend amplitude × (1−NII_fraction), preserving covariance.

New files under catalog `reports/paschen_selected_pp04/halpha_endpoint_refits/`:
- `Halpha_fluxes.csv`: original best/SD/q16/q84/q95, `Halpha_low`,
  `Halpha_high`, fixed ratios, endpoint blend fluxes/width scales, ordering flags.
- `hydrogen_fluxes.csv` and `hydrogen_fluxes_by_source.pkl`: all original
  hydrogen measurements plus endpoint Hα columns. Explicit `Halpha` denotes
  Hα alone (the original ambiguous feature name `Halpha_NII_total` is renamed
  only in this new export). Other original tables are unchanged.
- `hydrogen_bootstrap_samples_by_source.pkl`: aligned original joint hydrogen
  flux draws in cgs for covariance-preserving ratio uncertainties.
- `existing_hydrogen_profile_limits.csv`: existing, bounded-ratio profile
  limits; no endpoint-limit recalculation. Keep S/N<3 reporting as upper limits.
- per-source `endpoint_parameters.npz` and `diagnostics.json`; provenance hash.
- `README.md`: full standalone definitions, units, methods, limitations, imports.

The user will make plots in another session: do not generate new ratio/Av plots
or update existing ones to endpoint values unless requested.

Review rendering now uses steps for observed spectra/residuals, oversampled
best fit, all line components overlaid on the SAME axes with the continuum
added to each component. Both NII lines GREEN, Hα RED, both SII lines BLUE,
total BLACK. Four flagged profiles first, divider, other 28 all expanded.
Global shared linewidth factor s in plot titles and HTML headings; ΔD explained
in HTML only. Sources remain unexcluded. `render_nii_components.py` is called
by `refit_pp04_sample.write_profile_review`. No intrinsic velocity width fitted.

Cleanup/handoff policy: retain this compact context and standalone export
README as entry points; keep original inputs, human selections, all historical
fit outputs, raw saved bootstrap draws and reproducible scripts. Keep new
endpoint results in their own directory. No destructive cleanup or historical
output deletion is authorized. Temporary run logs may be removed after their
useful diagnostics are captured; they are not required to use the exports.

Endpoint export completed successfully: all 64 fixed-ratio refits converged.
Verified exact endpoint bright-member ratios, Hα arithmetic, all 32 source IDs,
unchanged original hydrogen flux/error columns, and aligned 100-draw SDs.
No endpoint order reversals. Original best lies outside endpoint estimates in
14 cases: 13 tiny (max 0.0064 bootstrap SD); 2024-01-11_V01287001001_S200A2
has a 7.47% / 0.439 bootstrap-SD excursion. Explicit flags and README caveat
retain these facts; no sorting or clipping. Nine NII/model tests plus analytic
exact-fixed-coordinate check passed. Completed run transcript moved from Temp
to halpha_endpoint_refits/run.log. Existing plots and input data unchanged.

Cleanup completed 2026-12-07: removed 12 session-related regenerable bytecode files; archived the Paschen run log from Temp to reports/paschen_selected_pp04/logs/. Verified all 32 endpoint source products and unchanged SHA256 hashes for the six primary export/provenance files. Audit: reports/paschen_selected_pp04/CLEANUP_2026-12-07.json. Preserved all source code, science data, selections, historic outputs, shared caches and newer other-session products (intrinsic_halpha_comparison and balmer_vs_balmer_paschen).
