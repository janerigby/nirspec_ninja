# FS_prism_sources_v1.0

Discrete-source spectra from JWST NIRSpec fixed-slit PRISM observations, reviewed by Jane Rigby. The current ratings are **{good} Good, {bad} Bad, and {skipped} Skipped**. Spectrum quality and confidence in the fitted redshift are separate judgments.

Start with the [assessment](../docs/experimental/source_analysis/ASSESSMENT.md) for Good and Bad spectra, or the [combined review page](redshift_review/review.html) to inspect and rate spectrum quality and redshift together. The [methods report](METHODS.md) explains selection, extraction, fitting, and scientific limitations.

## Where are the spectra?

| Directory or file | Contents |
|---|---|
| [1D_spectra/](1D_spectra/) | Extracted one-dimensional spectra in CSV files: wavelength in µm, flux density and uncertainty in Jy. Adjacent JSON files record aperture geometry, background subtraction, and spatial fits. |
| [2D_spectra/](2D_spectra/) | FITS images used to extract the sources. For additional overlapping sources, the isolated 2D products have fitted neighbors and sky removed. |
| [PNGs/](PNGs/) | Extraction plots, spectral-fit review plots, and emission-line measurement diagnostics. |
| [reports/FS_prism_sources_v1.0.csv](reports/FS_prism_sources_v1.0.csv) | Current catalog, ratings, and exact relative paths to each spectrum and plot. Use this table to select the Good sample. |
| [reports/good_source_spectral_metrics.csv](reports/good_source_spectral_metrics.csv) | Continuum and line measurements for Good spectra. Unfinished line measurements are explicitly marked `not_measured`. |

Product subfolders such as `good/`, `bad/`, and `skipped/` describe where files were stored. A later human rating can change without moving the data: **the current rating in the catalog CSV is authoritative**. Some excluded observations also retain products here. Do not select the science sample by counting files or reading every file in a directory.

## What do the exclusion folders mean?

Selection uses the trace-significance diagnostic `trace_sig2 >8` and **selected in-nod exposure ≥500 s**, checked at the horizontal nod position used for source extraction. The original main batch used the stricter significance threshold >10. Cuts use unrounded values.

- **[excluded_exposure/](excluded_exposure/README.md): observations too shallow for this sample.** Its `sources.csv` accounts for 19 observations with known selected-nod exposure below 500 s. They are outside both the assessment and Skipped report. This is the exposure in the selected horizontal nod group, not a sum over other horizontal positions.
- **[excluded_significance/](excluded_significance/README.md): candidates that failed the trace-detection cut.** Its `sources.csv` accounts for 47 candidates that failed their applicable significance threshold after the horizontal nod positions were treated separately. They are listed in [Skipped.md](Skipped.md), outside the main catalog.
- **[Skipped.md](Skipped.md): sources not extracted or excluded for insufficient significance.** In addition to those 47 candidates, it lists the nine current Skipped entries whose extraction could not be completed—for example, because usable source/sky rows were unavailable. An unavailable significance or unknown exposure is not treated as a measured value below the threshold, and does not qualify a source for Good.

These folders preserve bookkeeping and any available product links; they do not contain additional Good spectra.

## Decisions, masks, and provenance

[metadata/](metadata/README.md) contains the current machine-readable catalog state: spectrum-quality decisions, separate redshift-confidence decisions, exposure/significance policy, selected inputs, processing records, and extraction/measurement overrides. [metadata/fit_masks/](metadata/fit_masks/) contains current source-specific wavelength exclusions. These files are needed to regenerate the reports and review pages.

[provenance/](provenance/README.md) retains original screening settings, adopted extraction information, saved fits/covariance for additional sources, software snapshots, input identities, and cleanup records. Superseded trials and duplicate products are kept outside this working catalog in the sibling `FS_prism_archive_20261203/` archive, identified by the cleanup record.

The combined review page autosaves in the browser. Export `fs_combined_review_decisions.json` to preserve new evaluations; the export must be imported before the catalog and assessment change. The older [REVIEW.html](REVIEW.html) page supports spectrum-quality and wavelength-mask review only.
