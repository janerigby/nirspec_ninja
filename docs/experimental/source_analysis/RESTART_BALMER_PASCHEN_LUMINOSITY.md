# Restart: Balmer-only versus Balmer + Paschen luminosities

Purpose: resume the user's dust/SFR comparison only after resolving empirical wavelength uncertainties. Plotting is set aside at the user's request on 2026-12-07.

## Requested comparison
Fit one CCM89 Rv=3.1 / case-B model (T=15000 K, ne=100 cm^-3) for intrinsic L(Halpha) and Av using (1) Balmer lines only and (2) the same Balmer lines plus Paschen lines. Compare these luminosities. User explicitly corrected an earlier interpretation using separate line-pair estimators. Large points use Halpha_best with propagated joint-bootstrap uncertainties; smaller points use Halpha_low/high. Endpoint values are sensitivity refits, not uncertainty bounds. Preserve negative Av as diagnostics and nondetection reporting conventions.

Inputs: /Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0/reports/paschen_selected_pp04/halpha_endpoint_refits/{hydrogen_fluxes.csv,Halpha_fluxes.csv,hydrogen_bootstrap_samples_by_source.pkl}. Read its README.md and repository USER_PREFERENCES.md, PASCHEN_SAMPLE_CONTEXT.md.

## Existing outputs and scripts
- scripts/experimental/source_analysis/compare_balmer_combined_luminosity.py: flux-space two-parameter GLS using full joint-bootstrap covariance; all detected Balmer / Balmer+Paschen lines; 100 joint bootstrap refits; full endpoint flux vectors propagated, selection fixed. 24 source spectra. Outputs under input root /balmer_vs_balmer_paschen/: comparison.csv, joint_bootstrap_results.pkl, source_key.csv, excluded_sources.csv, line_residuals.csv, PNG/PDF plots, REPORT.md.
- scripts/experimental/source_analysis/plot_intrinsic_halpha_comparison.py: earlier line-pair interpretation; preserved but NOT the user's intended comparison.
- scripts/experimental/source_analysis/diagnose_source17_paalpha.py and scripts/experimental/source_analysis/plot_source17_full_solutions.py: diagnostic renders; no spectral changes.
- source17_paalpha/ under the combined output contains full-spectrum overview/details, Paalpha comparison, native models, wavelength/line-center/objective tables, WAVELENGTH_REVIEW.md.

## Blocking scientific issue
Source 17 = 2024-01-12_V01287001003_S200A2. Original z=0.69627363; Halpha endpoints z≈0.7067. Paalpha model moves 3.170713→3.19694 µm, misses observed peak, flux drops 1.315e-18→2.12e-19 cgs, while continuum barely changes. Endpoints use a different lower global-objective spectral minimum. This is not isolated Halpha deblending sensitivity. Do not interpret the preliminary median luminosity factor (3.9) as an SFR correction.

Current fit freedoms: catalog z±0.025, no Gaussian z prior; anchor group 1 (Hbeta/OIII) offset fixed zero; each other rest-line group independent ±1 native bin with Gaussian sigma=.25 bin. Line center = rest*(1+catalog_z+delta_z)+shift_group*native_bin_width. These are independent group freedoms, not a smooth calibration model. Source 17 group0 at +1 bin in all cases; Paalpha group6 moves −.8668→−.337 bin. Robust soft_l1 scale2 allows missed Paalpha in exchange for lower-wavelength improvements. Original best and bootstrap are conditional on a different solution from endpoint minima.

User now requests empirical wavelength assessment from line-rich objects across the WHOLE FS sample, before returning to plots. Measure independent centroids, separate common redshift from wavelength-dependent shifts, quantify uncertainty and assess methods. Do not assume current saved group shifts are unbiased empirical measurements or that one anchor line is exact. Preserve existing spectra, human decisions, selections, and historical fits. No subagents authorized. Resume science plots after wavelength model review and consistent refitting/bootstrap, as warranted by empirical analysis.

Runtime: /Users/jrrigby1/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/bin/python; MPLCONFIGDIR=/Users/jrrigby1/AI_experiments/Temp/mplconfig, OPENBLAS_NUM_THREADS=1, PYTHONPATH=src.
