# Source-analysis handoff — 2026-12-09

Purpose: preserve the FS source-classification, redshift, wavelength, and deferred Balmer/Paschen analysis so work can resume later. The user has no time to continue now. Do not launch further analysis or refits merely because this file is opened.

## Where things live

- Repository: `/Users/jrrigby1/AI_experiments/Coding/nirspec_ninja`.
- These notes: `docs/experimental/source_analysis/`.
- Canonical analysis scripts: `scripts/experimental/source_analysis/`. Old `scripts/<name>` commands remain relative compatibility symlinks. Paths/import setup have been adjusted for the deeper folder.
- Reusable implementations already belong under `src/nirspec_ninja/fixed_slit/` (including `experimental/`), `line_fitting/`, and `nirspec_instrument/`; their public import paths are unchanged.
- Science data/results remain at `/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0/`. No spectra, fit results, user decisions or selections were moved or recomputed during organization.
- [RELOCATION_20261209.json](RELOCATION_20261209.json) records every move and the original file hashes.

Read [USER_PREFERENCES.md](../../../USER_PREFERENCES.md) before future edits. Preserve input spectra, original CSV formats, human decisions and historical outputs. No subagents are authorized for this work.

## Why the science plots are deferred

The intended comparison is intrinsic L(Halpha) inferred using all detected Balmer lines alone versus the same Balmer lines plus Paschen lines, under CCM89 Rv=3.1 and case B at 15000 K, ne=100 cm^-3. Large points use Halpha_best with joint-bootstrap uncertainty; small points show Halpha_low/high fixed-NII endpoint refits. The user corrected an earlier, wrong interpretation using separate line-pair estimators.

The comparison revealed incompatible wavelength solutions. For source 17 (`2024-01-12_V01287001003_S200A2`), the original z=0.69627 became approximately 0.7067 in both endpoints. Paalpha moved from 3.17071 to about 3.19694 µm, off the observed peak, and its fitted flux fell by a factor of six. The endpoint solutions have a lower global robust objective but fit that real peak much worse. Full refits changed many fluxes, not merely Halpha. The original conditional bootstrap and endpoints therefore do not describe the same solution family. The preliminary median luminosity factor of 3.9 must not be interpreted as an SFR correction.

Full saved-model plots and diagnostics: `reports/paschen_selected_pp04/halpha_endpoint_refits/balmer_vs_balmer_paschen/source17_paalpha/` under the science-data root. [Deferred plotting restart](RESTART_BALMER_PASCHEN_LUMINOSITY.md) records the exact inputs, scripts and outputs.

## Completed wavelength assessment

Final report: `/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0/reports/wavelength_empirical_20261207/refined/REPORT.md`. Its `REVIEW.html` displays every primary calibrator fit; `ranked_sources.csv` ranks the full screened sample. The initial scan in the parent output directory is superseded by `refined/`.

- Screened all 133 Good galaxies in the current catalog (140 Good spectra including seven stars). This is the full galaxy catalog, not the Paschen subset. Nineteen of 93 existing accepted-redshift parent fits have at least six saved S/N>5 features; those saved detections are not automatically clean centroid standards.
- Primary calibration set: 10 spectra, 32 independent local line/complex centroids, at least three clean measurements per spectrum over at least 0.75 µm. Extended set: 28 spectra, 23 sky groups, 68 centroids, at least two measurements over 0.5 µm. All primary profiles were visually checked for gross failures.
- Independently fit centers with native-bin-integrated point-source PRISM profiles, free local continuum/amplitude/width, broad center search, and no old group-shift prior. Optical complexes have free component amplitudes, so an assumed NII/Halpha ratio does not set their center. Flagged blends, poor residuals, low S/N/coverage, bound hits, alternative minima, and unstable continua. Criteria and all failed measurements are retained in the report/tables.
- After fitting one redshift per spectrum and accounting for centroid measurement errors, excess relative scatter is **0.406 native spectral bin**. Whole-object bootstrap 68% interval: **0.323–0.489**; 95%: **0.218–0.564**. Extended set: 0.388 bin. Median centroid measurement error: 0.057 bin. Native spectral bins are not detector pixels or resolution elements.
- Noise-correlation sensitivity rho=0–0.8 gives 0.403–0.408 bin; S/N>8 gives 0.404; excluding He I gives 0.383; excluding optical complexes gives 0.431; excluding the two points below 1.5 µm gives 0.315. The effective scale is roughly 0.3–0.4 bin, not a precisely calibrated universal law.
- Primary coverage is 1.08–5.20 µm, with only two measurements below 1.5 µm and none below 1 µm. Blue-end, slit-specific and time-dependent corrections are not established. Effective scatter also includes slit illumination, astrophysical velocity differences, blends and LSF/extraction effects. A common fractional wavelength error cannot be separated from redshift without an external standard.
- Current method permits catalog z±0.025 with no Gaussian z prior; Hbeta/OIII group1 offset fixed zero; other groups have independent 0.25-bin Gaussian priors and ±1-bin hard bounds. Nine of 495 saved free offsets hit a bound across eight of 93 parent spectra.
- Source 17 has only one clean local wavelength measurement. Its local Paalpha fit gives center 3.16635±0.00071 µm and width scale about 0.70, whereas the original globally shared width scale is capped at 1.5. It cannot by itself establish an absolute wavelength calibration.

Synthetic centroid recovery was checked for both optical complexes at z=0.7 and 2.5 with nonzero wavelength shifts and free amplitudes. Counts, positive uncertainties, duplicate absence, review links and provenance were verified. No production fitting model was changed.

## Proposed next work, in plain language

The user asked what the recommendations actually mean. These are proposals, not approved or implemented scientific defaults:

1. Use clear strong lines together to establish line positions for each spectrum. Stop letting separate sets of lines wander independently. Test whether one wavelength shift works, or whether it must change gradually with wavelength. Do not fit a wavelength stretch and redshift as though both could be measured independently. The approximately 0.4-bin scatter is an initial uncertainty scale, not a correction to apply blindly.
2. Do not accept a global objective improvement that abandons a strong observed peak. Inspect and retain per-line residual checks, alternative wavelength solutions, and any artifact evidence.
3. Once reliable positions are established, keep those positions fixed when changing NII/Halpha to test Halpha_low/high; refit amplitudes and continuum. This isolates the deblending question. The final uncertainty treatment must also include uncertainty in the established positions; simply freezing them everywhere would understate errors.
4. Check the width assumption across line-rich objects. One number currently rescales the instrument's predicted widths over the whole spectrum. Source 17's local Paalpha wants roughly half the globally imposed width. Test whether width adjustment must vary with wavelength; do not give every weak line a free width without evidence.

Proposed order: establish reliable positions, check widths, then repeat the Halpha sensitivity tests with controlled positions and consistent uncertainty propagation. No smooth correction curve, new prior/bound, width prescription, or new science-fit batch has yet been adopted. Resume only when the user returns.

## Older background and commands

[Wavelength assessment context](WAVELENGTH_ASSESSMENT_CONTEXT.md), [Paschen sample context](PASCHEN_SAMPLE_CONTEXT.md), [FS sample history](FS_SAMPLE_CONTEXT.md), [classification methods](SOURCE_CLASSIFICATION.md), and [older redshift context](REDSHIFT_CONTEXT.md) retain detailed history. Some dated files describe superseded sample totals and old repository-root paths; this handoff and the final empirical report take precedence for current state.

Python runtime: `/Users/jrrigby1/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/bin/python`. Set `PYTHONPATH=src`, `OPENBLAS_NUM_THREADS=1`, and `MPLCONFIGDIR=/Users/jrrigby1/AI_experiments/Temp/mplconfig`. System Python/git may invoke an unavailable Xcode launcher.
