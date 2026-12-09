# Integrate glow and column scores into notebook reductions

Purpose: measure artifacts in each full-frame, 1/f-cleaned exposure and carry those measurements into calibrated products and extracted CSV metadata, so the inventory no longer needs a separate scoring run.

## Findings from the current code

- `Reduce-and-extract_fixedslit-multicores_v2.ipynb` runs cleaning in Spec2, using ten exposure workers. Detector1 deliberately leaves cleaning off.
- `pipeline/notebook_workers.py::save_cleaned_rate_in_l2a` already wraps the cleaning step. It checks successful completion and saves `_rate_after_cleaning.fits` before subsequent calibration and fixed-slit cropping. This is the natural scoring hook.
- `artifacts/detect.py` implements scoring version 0.3. Column scores need no clean reference; glow uses the exposure illumination mask. Preserve these definitions and defaults (90th-percentile spectral brightness; 30 occupied detector rows).
- Supported scoring inputs are full-frame 2048×2048 PRISM/NRS1 exposures with IFU or MultiObject `TEMPLATE`. The notebook processes `nrs*` inputs, so unsupported detectors/modes must be represented as unavailable, not scored as zero.
- The standalone path calls metadata validation twice, opens the image separately for column and glow calculations, and opens it again for an optional PNG. With automatic mask lookup, it recursively scans `custom_masks` for every exposure. Scoring is serial; PNGs default on.
- Stage 3 combines CAL files selected by an association into visit products. Extraction consumes those Stage 3 products. A combined S2D therefore needs an explicit summary of constituent exposure scores.
- Background and source CSV writers both use `fixed_slit/_extraction_helpers.py::get_keywords_from_jwst_header2`. They write metadata as `##key  value` lines. This helper currently does not read artifact scores.
- The notebook points to `MSA_FixedSlit_analysis_plotting.ipynb` for downstream analysis, but that notebook and its dataframe inventory code are absent from this checkout. The final inventory-reader change cannot be specified precisely here.

## Proposed implementation

1. **Separate scoring from files and plotting.** Add a shared library entry point accepting SCI, DQ, source metadata, and the exact illumination mask. Return scalar scores and diagnostic information. Save a diagnostic PNG by default for each scored cleaned exposure, in the L2a directory alongside its original `_rate.fits` and `_rate_after_cleaning.fits`, with a deterministic exposure-specific name such as `<exposure>_rate_after_cleaning_artifacts.png`. The PNG depicts the cleaned image being scored; this does not add scoring of the uncleaned RATE. Allow PNG output to be disabled explicitly; NPZ map saving remains optional. Render from the arrays already in memory rather than reopening the cleaned file. Keep file-based CLI wrappers that load each image once and call the same functions. Preserve float precision, DQ exclusions, four-pixel border, percentiles, component connectivity, and noise normalization. Do not modify input arrays in place.

2. **Score in the existing cleaning hook.** After confirming cleaning completed, score the full-frame result before calibration/cropping. Pass the already-known `mask_path` directly; read the mask once. Validate against original exposure metadata, since the worker temporarily switches the model to a fixed-slit view. Save the scores with the cleaned diagnostic product and retain a small exposure record for downstream propagation. Leave the worker's existing boolean success API intact. Unexpected scoring errors should be reported explicitly; unsupported inputs are expected skips. Missing or invalid measurements must never look like clean exposures.

3. **Persist exposure results safely.** Use one atomic sidecar per exposure, recording exposure identity, scores, scoring version/settings, availability, mask identity, and enough input provenance to detect stale results. This avoids concurrent appends to a shared inventory. Gather records into a dataframe/report in the notebook parent process after the pool finishes. Reuse a record only when its inputs and scoring settings still match. Keep detailed error/provenance information in these records rather than adding verbose FITS/CSV headers.

4. **Propagate explicitly through Spec2.** Add concise score keywords to cleaned RATE and corresponding CAL/S2D products, with a defined mapping to `glow_score` and `column_score`. Verify how JWST datamodels preserve custom keywords; do not assume arbitrary metadata attributes survive saving, slit extraction, or resampling. If necessary, annotate saved products from the exposure record. Match actual output products to their exposure rather than relying on glob order. Persist CAL provenance because these are the Stage 3 inputs.

5. **Handle Stage 3 combinations.** Resolve science members from the actual association and identify the members contributing to each output detector/slit product. Carry the constituent records alongside the combined product. The user-approved summaries are the median and maximum of available constituent scores, named exactly `glow_score_med`, `glow_score_max`, `column_score_med`, and `column_score_max`. These summarize measurements on cleaned input exposures; they are not measurements on the combined S2D. Track completeness separately for each score in the sidecar. Where all scores are unavailable, omit the numeric FITS value and export an unavailable CSV value. Partial coverage must remain visible in the diagnostic report.

6. **Export through the shared metadata helper.** Read the FITS score metadata and append `glow_score_med`, `glow_score_max`, `column_score_med`, and `column_score_max` to Stage 3 metadata for both background and source extraction, using those exact names in the CSV metadata and dataframe inventory. Preserve existing `##` markers, separators, metadata names, CSV table columns/order, units, and spectral calculations. Update the downstream inventory reader to consume these metadata values once its notebook is available. Document that these are constituent-exposure medians and maxima. For individual-exposure products, retain `glow_score` and `column_score`.

7. **Provide a restart/backfill cell.** Score existing cleaned RATE files without rerunning Detector1 or cleaning, using the same library and explicit mask paths. Refresh downstream metadata from saved records without recomputing spectral values. Never fall back silently to uncleaned `_rate.fits`. This supports staged adoption and notebook runs with Stage 2 disabled.

## Runtime work

First time a representative sample with PNGs on (the requested default), separating image reads, mask lookup/read, column calculation, glow calculation, PNG rendering, and output writes. Also measure PNGs off to isolate scoring cost. Compare the existing CLI, a single-read file wrapper, and the in-memory hook. Report wall time, memory, and added Spec2 time; include cold and warm filesystem-cache runs. The earlier conversational estimate of 0.3–1 second per file excluded PNGs and is not an estimate for the default workflow with PNGs enabled.

The first implementation should remove repeated image reads and recursive mask searches, save PNGs by default alongside the RATE files, leave NPZ output off unless requested, and use the existing exposure pool without nested multiprocessing. Ten simultaneous workers may already stress memory or storage, so benchmark worker counts rather than assuming tenfold acceleration. The cleaning hook still needs to save the cleaned RATE; integrating scoring removes scoring rereads, not that required write.

If profiling shows glow component processing is dominant, replace repeated full-map component searches and per-tile Python loops with grouped/vectorized operations, preserving the exact occupied-row criterion. Profile percentile calculations next. Keep algorithmic optimizations separate from integration so score equivalence can be checked independently. The existing noise report also rereads the cleaned image and mask; sharing arrays there is a possible later improvement, but its RMS/MAD estimator must remain distinct from the artifact noise estimator.

No numerical speedup is established by this source review. The reported hour for 3000 files is approximately 1.2 seconds per file; measure against the same dataset and plotting settings before promising a target.

## Validation and rollout

- Compare old CLI, new file wrapper, and in-memory scoring on clean, column-affected, glow-affected, missing/invalid-mask, and unsupported inputs. Retain existing synthetic glow boundary checks, including the 29/30-row criterion, and positive/negative column checks.
- Verify scoring happens exactly once after successful cleaning and before cropping; check original mode metadata and unchanged SCI/DQ arrays.
- Run a small real Spec2 → Spec3 → both CSV extraction integration case. Check header persistence, exposure identity, multi-exposure aggregation, partial coverage, and identical spectral values before/after integration.
- Exercise parallel records, reruns, stale-cache invalidation, and backfill. Run existing artifact, pipeline migration, stage-setting, and extraction regressions.
- Benchmark a representative subset before the full inventory. Keep automatic rejection/filtering disabled: this request adds measurements, not selection thresholds.

## Decisions needed before implementation

Stage 3 aggregation and reporting names are confirmed: median and maximum for each score, using `glow_score_med`, `glow_score_max`, `column_score_med`, and `column_score_max`. The approved FITS representations are `gloamed`, `gloamax`, `colamed`, and `colamax`, respectively, with comments defining median/max glow/column artifact scores. CSV metadata retains the full names and uses `nan` for unavailable values. Also locate the downstream inventory notebook to finish its reader integration.

Analysis scope: source inspection only. No notebook or scoring implementation was changed, and no real-data timing or pipeline execution was performed.
