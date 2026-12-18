# Experimental FS source-analysis scripts

Purpose: run redshift/classification reviews and the associated line, wavelength and Balmer/Paschen analyses. Read the [current handoff](../../../docs/experimental/source_analysis/CONTEXT.md) before resuming; further scientific work is currently set aside.

Run scripts from the repository root in the project JWST Python environment, for example:

```sh
python scripts/experimental/source_analysis/fit_source_redshifts.py --help
python scripts/experimental/source_analysis/review_source_spectra.py --help
python scripts/experimental/source_analysis/compare_balmer_combined_luminosity.py --help
```

Classification and redshift entry points: `analyze_extracted_fs_sources.py`, `review_source_spectra.py`, `fit_source_redshifts.py`, `manage_fs_redshift_review.py`; source review/rendering helpers are alongside them. The redshift-review HTML template stays beside its builder.

Sample line fitting: `fit_good_source_lines.py`, `fit_precise_galaxy_lines.py`, `refit_pp04_sample.py`, `restart_paschen_sample.py`, `measure_halpha_endpoints.py`, and hydrogen-line/continuum/plotting helpers.

Wavelength audit: `assess_fs_wavelengths.py`, `measure_fs_wavelength_complexes.py`, `summarize_fs_wavelengths.py`, `check_fs_wavelength_sensitivity.py`, `write_fs_wavelength_report.py`. `assess_fs_wavelengths_initial.py` is a superseded exploratory version. Some historical diagnostic/report scripts execute immediately and have fixed dataset paths: inspect their source rather than assuming `--help` is harmless.

Scripts use the existing reusable implementations under `src/nirspec_ninja/`. Old top-level `scripts/<name>` paths are relative symlinks for existing commands and frozen external provenance; these files are the canonical implementations. Results and input data have not moved.
