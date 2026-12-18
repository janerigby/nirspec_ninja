#!/usr/bin/env python3
"""Write the empirical wavelength assessment and compact restart context."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from assess_fs_wavelengths import ROOT,OUT
s=json.loads((OUT/'summary.json').read_text());sensitivity=json.loads((OUT/'sensitivity_summary.json').read_text());p=s['primary'];e=s['extended']
t=pd.read_csv(OUT/'primary_relative_residuals.csv');ranking=pd.read_csv(OUT/'ranked_sources.csv');selected=ranking.loc[ranking.primary_calibrator]
rank=ranking.sort_values('n_saved_snr5_features',ascending=False).head(8)
rows='\n'.join(f"| {r.source} | {r.n_saved_snr5_features} | {r.n_clean_centroids} |" for r in rank.itertuples())
prim='\n'.join(f"| {r.source} | {r.n_clean_centroids} | {r.clean_features.replace(';', ', ')} |" for r in selected.itertuples())
report=f'''# Empirical FS relative wavelength assessment — 2026-12-07

Purpose: measure wavelength consistency from line-rich spectra across the full FS catalog before resuming Balmer/Paschen luminosity plots. No existing spectra, extraction, human decisions, fits, or production wavelength settings were changed.

## Result

The effective relative wavelength scatter is **{p['excess_sigma_native_bins']:.2f} native spectral bin (1σ)**, after accounting for centroid measurement errors and fitting one common redshift per spectrum. Resampling whole sky objects gives a conditional 68% interval of **{p['block_bootstrap_q16']:.2f}–{p['block_bootstrap_q84']:.2f} bin** and 95% interval **{p['block_bootstrap_q025']:.2f}–{p['block_bootstrap_q975']:.2f} bin**. The primary set has {p['n_spectra']} spectra / {p['n_sky_groups']} sky groups, {p['n_centroids']} independent line/complex centroids and {p['relative_dof']} relative degrees of freedom. Median centroid measurement uncertainty is {p['median_centroid_error_bins']:.3f} bin. These intervals describe sample variation within this selected set, not a complete instrumental calibration error budget.

The extended set (at least two clean measurements over ≥0.5 µm) has {e['n_spectra']} spectra, {e['n_sky_groups']} sky groups and {e['n_centroids']} centroids; scatter **{e['excess_sigma_native_bins']:.2f} bin**, conditional 68% interval {e['block_bootstrap_q16']:.2f}–{e['block_bootstrap_q84']:.2f}. The primary set's observed |residual| 95th percentile is {p['observed_abs_residual_p95_bins']:.2f} bin, with one residual ≈{abs(t.residual_bins).max():.2f} bin. Fitting the shared redshift absorbs some scatter; therefore raw residual RMS is smaller than the inferred pre-projection scatter.

![Relative wavelength residuals](relative_wavelength_residuals.png)

Colors/IDs identify spectra; curves merely connect their measured points. Gray shading is the current 0.25-bin group-prior scale for reference, not an exact prediction for these post-redshift residuals. Red dashed lines show inferred excess scatter. Lower panel shows centroid measurement uncertainty. Errors on different points acquire correlations from fitting their common redshift; pairwise and leave-one-line-out tables are supplied.

## Sample and line-rich objects

The current on-disk Good catalog contains **140 spectra: 133 Galaxy and seven Star** (historical context files had older totals). All 133 Good galaxies were screened, without a Paschen requirement, EW cut, original 45-object cut, or three-feature parent cut. Stellar absorption spectra and Bad/Skipped spectra were not used as emission-line calibrators. Human-accepted redshift identification is required for calibration use. Existing 93 accepted-redshift parent fits supply an independent richness ranking and help identify blending; they are not the measured wavelength offsets.

Nineteen of those parent spectra have ≥6 saved features at S/N>5 and ≥80% profile coverage. Blends count once. Examples:

| Source spectrum | Saved S/N>5 features | Clean local wavelength measurements |
|---|---:|---:|
{rows}

Saved flux S/N is conditional on the old global spectral solution and is **not** evidence that every listed feature is a clean centroid calibrator. Primary calibrators require ≥3 independently accepted line/complex measurements spanning ≥0.75 µm. The resulting set is:

| Source spectrum | Measurements | Accepted features |
|---|---:|---|
{prim}

All-source rankings and failures remain in ranked_sources.csv and all_centroid_measurements.csv. [Inspect all primary fits](REVIEW.html); every accepted primary profile was visually checked for gross failures. The automated selection remains provisional, not a new human-approved sample. All source keys retain catalog identities, including secondary trace suffixes.

## Independent centroid measurements

Use vacuum wavelengths from the existing line catalog and the same point-source PRISM response, integrating profiles over the original native bins. Each local fit has an independent centroid, free amplitude, local linear continuum, and free LSF width scale 0.5–2.5. It does not use the historical per-group offset prior, fixed Hβ anchor, or global redshift as a measured center. Search windows start near the catalog/original interpretation and are deliberately broader than ±1 bin: max(3 native bins, 0.025×reference rest wavelength). A detection near its search boundary or a competing centroid minimum is rejected rather than treated as an unbiased calibration measurement.

For single features, significant separated neighboring line cores are excluded from continuum fitting. Close blends are flagged using catalog lines plus saved neighboring fluxes and are excluded. The [O III] doublet is modeled at its fixed ratio. Two additional independently fitted local complexes recover useful optical measurements: Hβ+[O III] with separate Hβ and [O III] amplitudes; and Hα+[N II]+[S II] with four amplitudes (Hα, total [N II], and each [S II] line). Only the [O III] and [N II] branching ratios are fixed. No NII/Hα or SII ratio prior is imposed. One common local shift/width is used within each compact complex; a complex counts as one centroid. Accepted Hβ+[O III] complexes replace overlapping single Hβ/[O III] measurements to avoid counting the same pixels twice.

Calibration acceptance: local S/N>5; ≥90% profile coverage; centroid error including continuum sensitivity ≤0.35 bin; residual RMS≤2 input-error units; no centroid/width bound hit; no alternate minimum within Δχ²<9 separated by >0.5 bin; quadratic-versus-linear continuum center change ≤0.25 bin; no unresolved blend flag or human line rejection; human-accepted redshift. Width and centroid failure flags and all fitted weak candidates are retained. These are provisional quality criteria, not a calibrated false-detection probability.

Noise uses AR(1) correlation ρ=0.6 on original bin indices; masks/gaps are preserved. This is a sensitivity-controlled assumption, not a newly measured universal correlation. The inverse local-fit normal matrix is marginalized over flux/continuum/width parameters and inflated by max(1,χ²/dof); the linear-to-quadratic continuum centroid shift is added in quadrature. No bootstrap flux S/N is substituted for centroid precision. Existing source fit-mask sidecars and spectrum nonfinite/error masks are retained, with no new global sky mask.

## Estimating relative uncertainty

Fit λᵢ = λrest,ᵢ(1+zₛ) + εᵢ with Var(εᵢ) = σcentroid,ᵢ² + τ² Δλnative,ᵢ². Estimate τ by restricted maximum likelihood, marginalizing one redshift per spectrum. Thus the extra scatter is not inflated by comparing against a single inaccurate catalog redshift. The source-redshift mode is explicitly removed, and measurement noise is separated from excess scatter. Object-block bootstrap uses 400 draws; sources within 1 arcsec are kept in a common sky block. Multiple spectra are not silently claimed to be independent galaxies.

This identifies **relative wavelength consistency only**. A common multiplicative wavelength error is exactly degenerate with redshift. There is no external absolute wavelength standard in this analysis. Effective scatter can include slit illumination/source position, line-dependent astrophysical velocities, unresolved contamination, LSF errors and extraction systematics, in addition to calibration error. It must not be labeled pure instrument uncertainty.

## Sensitivity and coverage

Changing assumed adjacent-bin noise correlation from ρ=0 to 0.8 gives τ={sensitivity['0.0']['excess_sigma_bins']:.3f}–{sensitivity['0.8']['excess_sigma_bins']:.3f} bin on the same primary lines; the median centroid changes by only {sensitivity['0.0']['median_abs_centroid_change_bins']:.3f} bin between ρ=0 and 0.6. Keeping S/N>8 gives {sensitivity['snr_gt8']['excess_sigma_bins']:.2f} bin. Excluding He I gives {sensitivity['exclude_HeI']['excess_sigma_bins']:.2f} bin. Excluding both optical complexes gives {sensitivity['no_optical_complexes']['excess_sigma_bins']:.2f} bin in seven spectra with two remaining measurements each. Excluding the two <1.5 µm points gives {sensitivity['wavelength_ge1p5']['excess_sigma_bins']:.2f} bin. Omitting one primary source at a time gives 0.34–0.44 bin. The ≈0.3–0.4-bin scale is robust to these tested choices; evidence for a precise wavelength dependence is weak.

Primary coverage is **{t.center_um.min():.2f}–{t.center_um.max():.2f} µm**. Only two primary points are below 1.5 µm, and none below 1.0 µm. Do not extrapolate a calibrated blue-end prior from this set. Particularly, the optical wavelengths of source 17 lack direct primary-calibrator coverage. Separate slit/time trends have too few independent calibrators to support reliable fits. The native spectral bins here are extracted/resampled wavelength bins, **not detector pixels or resolution elements**.

## Assessment of current methods

1. **Replace arbitrary independent group freedom with an identifiable, smooth relative wavelength model.** Use all clean strong lines jointly; do not treat Hβ/[O III] as physically exact. A zero-offset convention can fix a coordinate gauge but must not erase uncertainty. Project out the redshift-degenerate mode or supply an explicit external redshift constraint before fitting wavelength stretch. Empirically test a low-dimensional smooth residual model against independent offsets with held-out lines/objects before adoption; these data do not justify applying one universal correction curve.
2. **Revisit the 0.25-bin prior and ±1-bin bounds.** The measured effective scatter is ≈0.4 bin, so 0.25 bin is too restrictive as a universal uncertainty model. Approximately 0.4 bin is a provisional scale for an identifiable relative-mode model on the tested wavelength range, not a directive to replace every old independent Gaussian with σ=0.4. One bin is only about 2.5τ; it can truncate real tails. The historical audit finds nine offsets at their ±1 bounds across eight of 93 spectra (495 free offsets). Boundary hits should trigger review and calibrated expanded searches, not silent clipping or wholesale unconstrained widening.
3. **Validate strong-line residuals when choosing a global minimum.** Robust loss may be useful for artifacts, but a lower total objective must not silently discard a high-significance line. Save per-line residual checks, compare multiple wavelength solutions, and distinguish a genuine data artifact from wavelength/LSF model failure. Require these checks before exporting line fluxes used for dust/SFR.
4. **Propagate solution uncertainty consistently.** Refit/compare the original and endpoint cases within the same wavelength-solution framework, explore alternate minima, and bootstrap the accepted solution model. The old conditional bootstrap and the endpoint refits can represent different minima; their differences cannot be read solely as NII deblending uncertainty.
5. **Review the globally shared linewidth assumption.** For source 17 the independent Paα profile prefers scale≈0.70, while the old shared scale is at 1.5. This indicates that linewidth coupling also needs validation; broadening a misplaced line must not substitute for a valid centroid. Test width flexibility with held-out lines rather than introducing unrestricted widths everywhere.

## Source 17 and the deferred science goal

Source 17, 2024-01-12_V01287001003_S200A2, has only one clean local wavelength measurement at the strict calibration threshold. Its independently fitted Paα center is 3.16635±0.00071 µm (local formal statistical error before continuum sensitivity), with width scale≈0.70. Original saved Paα center was 3.17071 µm; endpoint centers ≈3.19694 µm. The endpoint model misses the observed peak rather than measuring a sixfold physically plausible line-flux change. The difference from a single line is not a measurement of absolute calibration error: its systemic redshift remains a nuisance.

The restart file for the Balmer-only versus Balmer+Paschen luminosity analysis is repository-root RESTART_BALMER_PASCHEN_LUMINOSITY.md. Those plots remain preliminary and are set aside. No production wavelength prior/bound, historical fit, or luminosity plot has been updated by this audit. The next production step is to implement and validate an identifiable wavelength model informed by this audit, then regenerate consistent fits and their uncertainty estimates before resuming luminosity science.

## Reproduction and files

Use the JWSTDP Python runtime in the repository context files, OPENBLAS_NUM_THREADS=1 and MPLCONFIGDIR=/Users/jrrigby1/AI_experiments/Temp/mplconfig. Run scripts/experimental/source_analysis/assess_fs_wavelengths.py, measure_fs_wavelength_complexes.py, summarize_fs_wavelengths.py, check_fs_wavelength_sensitivity.py, then write_fs_wavelength_report.py. The first stage checkpoints each source; outputs are additive and historical products remain unchanged. The initial unmasked-neighbor exploratory scan in the parent directory is superseded by this refined analysis.

Key tables: ranked_sources.csv; primary_calibrator_sources.csv; all_centroid_measurements.csv (accepted plus failures); primary_relative_residuals.csv; extended_relative_residuals.csv; primary_pairwise_residuals.csv (redshift cancels exactly in log ratios); primary_leave_one_line_out.csv; historical_group_offset_audit.csv; noise_sensitivity_centroids.csv. REVIEW.html links every primary local fit. NPZ files in per_source contain native data, fitted model, continuum, and line component. Provenance records input hashes. Synthetic noiseless centroid recovery passed for both optical complexes at z=0.7 and 2.5, including nonzero shifts and free component ratios. Plots and all primary profiles were visually inspected.
'''
(OUT/'REPORT.md').write_text(report)
parent=OUT.parent
(parent/'README.md').write_text('# FS empirical wavelength audit\n\nPurpose: measure relative wavelength uncertainties before resuming Balmer/Paschen luminosity plots.\n\nThe current assessment is [refined/REPORT.md](refined/REPORT.md). The all-catalog screening and quality-filtered measurements, sensitivity checks, review images and quantitative summaries are under refined/. Initial parent-directory centroid measurements are an exploratory scan superseded by the refined analysis. No original spectra or historical fits were changed.\n')
provenance=json.loads((OUT/'provenance.json').read_text());catalog=pd.read_csv(OUT/'screened_catalog.csv')
provenance['all_screened_input_sha256']={r.source:hashlib.sha256((ROOT/r.spectrum_1d).read_bytes()).hexdigest() for r in catalog.itertuples()}
for name in ['measure_fs_wavelength_complexes.py','check_fs_wavelength_sensitivity.py','write_fs_wavelength_report.py']:
 provenance['scripts'][name]=hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
(OUT/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
context=Path(__file__).resolve().parents[3]/'docs/experimental/source_analysis/WAVELENGTH_ASSESSMENT_CONTEXT.md'
context.write_text(f'''# FS wavelength assessment restart — 2026-12-07

Purpose: empirical wavelength audit requested before resuming Balmer/Paschen science. Read USER_PREFERENCES.md. No subagents authorized. Deferred science restart: RESTART_BALMER_PASCHEN_LUMINOSITY.md.

Current final report: {OUT}/REPORT.md. Parent README marks the initial exploratory scan superseded. Scripts assess_fs_wavelengths.py, measure_fs_wavelength_complexes.py, summarize_fs_wavelengths.py, check_fs_wavelength_sensitivity.py, write_fs_wavelength_report.py reproduce the analysis. All inputs/human selections/production model settings are unchanged.

Screened all 133 current Good galaxies (Good catalog has 140 entries incl seven stars). Nineteen of 93 existing accepted-z parent fits have ≥6 S/N>5 features; no Paschen selection was used. Ranked all sources and independently fitted local centroids with broad searches, local continua, point PRISM native-bin profiles, width free0.5–2.5, rho=.6 AR1 noise. Flagged low S/N, limited coverage, width/center bounds, blends, poor residuals, continuum sensitivity, competing minima, unaccepted redshift. Optical complexes have independent component amplitudes and one local centroid; no NII/Halpha or SII-ratio prior. Complexes replace overlapping Hbeta/OIII singles. Acceptance is provisional and all primary profiles were visually checked.

Primary ≥3 clean measurements over≥.75µm: {p['n_spectra']} spectra, {p['n_centroids']} centroids, {p['relative_dof']} relative degrees of freedom. Excess scatter τ={p['excess_sigma_native_bins']:.3f} native spectral bins by REML after fitting one redshift per source; sky-block bootstrap68% {p['block_bootstrap_q16']:.3f}–{p['block_bootstrap_q84']:.3f},95% {p['block_bootstrap_q025']:.3f}–{p['block_bootstrap_q975']:.3f}. Median centroid error .057bin. Extended≥2 measurements/≥.5µm:28spectra/23sky groups/68centroids,τ=.388bin. Rho0–.8 gives .403–.408; SNR>8 .404; excludeHeI .383; exclude optical complexes .431; omit wavelengths<1.5 .315. Native spectral bins are not detector pixels. Effective scatter includes calibration, slit illumination, kinematics, blending/LSF effects. Absolute multiplicative wavelength offset is degenerate with z. Primary coverage1.08–5.20µm; only two points below1.5 and none below1µm. Do not claim a calibrated blue prior, slit/time trends, or one universal correction curve.

Current model: catalogz±.025 hard range without Gaussian z prior; Hbeta/OIII group1 offset0; other groups independent sigma.25-bin priors and ±1-bin bounds. Nine of495offsets hit bounds in eight/93spectra. Independent~.4bin scatter suggests current universal .25-bin prior too tight, but not justification to broaden independent groups blindly. Need identifiable smooth relative wavelength model, explicit redshift gauge, strong-line residual validation, consistent multiminimum exploration/bootstrap and width-coupling assessment. Recommendation assessed; production replacement is NOT implemented.

Source17 (2024-01-12_V01287001003_S200A2) independently measured Paalpha3.16635±.00071µm, width~.70, versus old shared width1.5 and endpoint centers3.19694. It has only one clean local calibrator and cannot calibrate systemic z. Endpoint missed peak reflects wavelength/width solution failure. All preliminary luminosity plots remain deferred.
''')
print(OUT/'REPORT.md');print(context)
