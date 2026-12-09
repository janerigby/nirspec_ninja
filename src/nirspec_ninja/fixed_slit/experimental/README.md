# Experimental fixed-slit source assessment

These tools help a scientist find interesting serendipitous sources in PRISM
spectra. They are under development, not a production extraction/classification
engine. A human reviews every candidate. Scientific criteria and APIs may change.

The existing science functions retain their import paths to avoid breaking the
notebooks. Their module docstrings now explicitly identify them as experimental.
The proposed division of responsibilities is:

| Area | Location | Role |
|---|---|---|
| Extraction | `fixed_slit/source_extraction.py` | PSF-dependent aperture, separate background guard, error/mask handling, extraction PNG |
| Source-aware CAL input | `fixed_slit/source_cal.py` | Separate across-slit positions, save S2Dnod FITS, extract only the brightest eligible group |
| Artifact detection | `fixed_slit/nod_artifacts.py` | Strong repeated pixels and weaker three-copy matched score |
| Spatial evidence | `fixed_slit/source_morphology.py` | Point-versus-extended test; distinguish size and centroid limits |
| Spectral evidence / review | `fixed_slit/redshift.py`, `source_review.py` | Family comparisons, galaxy mixtures, redshift suggestions, review PNG |
| Templates | `fixed_slit/bobcat.py`, `data/` | Local Bobcat cache; retain measured PSF table without modifying it |
| Screening | `fixed_slit/visit_screening.py`, `fit_masks.py` | User-supplied exclusions and fit masks with provenance |
| Batch orchestration | `fixed_slit/experimental/workflow.py` | Selected-source reruns; preserve unaffected results and original inputs |
| Report | `fixed_slit/experimental/assessment.py` | Clear, compact ASSESSMENT.md with review/extraction links |
| Artifact review report | `fixed_slit/experimental/artifact_report.py` | Read-only visual score/mask examples and controls |
| Display refresh | `fixed_slit/experimental/refresh.py` | Redraw from saved extractions and fits without refitting |

The last three replace ad-hoc scripts in Temp. Keep plots and reports together
in the output folder; do not embed input FITS, template archives, or user choices
inside this package. Do not move existing import paths until there is a reason.

Entry points in `scripts/`:

- `extract_cal_sources.py`, `extract_cal_source_sample.py`: CAL source extraction
  with separate transverse groups and brightest-position selection.

- `find_nod_artifacts.py`: read-only mask proposals for an S2D or directory.
- `assess_fixed_slit_sources.py`: selected-source extraction/refitting.
- `refresh_fixed_slit_assessment.py`: redraw existing plots.
- `review_source_spectra.py`, `fit_source_redshifts.py`: lower-level fitting CLIs.

Read [source-analysis documentation](../../../../docs/experimental/source_analysis/README.md) for assumptions and limitations.
Use its [current handoff](../../../../docs/experimental/source_analysis/CONTEXT.md) to resume.

Assessment reruns now use CAL detector v2 and separate transverse groups before
resampling. Supply `--cal-dir` to `scripts/assess_fixed_slit_sources.py` when
original CALs are stored separately from the selected S2Ds. Extraction and
spatial review both disable posthoc nod masking. Use a fresh output directory
to preserve earlier assessments; the original selection is never edited.

## Standalone analysis of extracted FS sources

Analyze existing source CSVs after extraction, outside the reduction notebook:

```sh
python scripts/experimental/source_analysis/analyze_extracted_fs_sources.py \
  /Users/jrrigby1/SCIENCE/JWST_Data/NIRSpec_FS/FS_sources/ --workers 3
```

The script delegates to the existing
`nirspec_ninja.fixed_slit.experimental.analyze_extracted` module. It recursively
finds `*_s2d_source_extract.csv` files, without repeating CAL preparation,
resampling or extraction. No notebook run switch or selection JSON is needed.

By default, `ASSESSMENT.md`, `run_summary.json`, `analysis_inputs.json` and
`screening_policy.json` go in the supplied **FS_sources/** directory. Review
`*_source_extract_review.png`, `.csv` and `.json` files go alongside the source
spectra, retaining visit subdirectories. The script prints the report path.
`--output` optionally selects a different output directory.

Run in the JWST environment with grizli/eazy and local stellar/Bobcat templates.
The defaults for `--grizli-path`, `--reject-file` and `--glow-file` retain the
paths previously used in the notebook. Supply these options for other locations.
Three workers are the starting setting; each loads templates and uses memory.

Repeated runs refresh the analysis products and report. Extracted CSVs,
extraction plots, background/aperture/morphology sidecars, CALs and S2Ds are
preserved. Old review files for removed spectra may remain but are not listed
in the current scan's report. The repository report symlink is not changed.

### Scientific limits

Existing visit/glow screening and corrected `trace_sig2 >20` apply before
spectral review. Non-PRISM spectra are listed as skips because the fitting
LSF/templates have only been validated for PRISM. Fits exclude 1.03–1.14 and
3.15–3.45 microns. Ranks follow corrected significance in the current scan.
Spatial review uses the matching S2D named in the extraction background sidecar
when accessible; otherwise saved morphology may be used and missing spatial
information is recorded. Posthoc nod masking is disabled.

Template preferences, spatial labels and redshifts are provisional and require
human inspection. Slit losses/illumination shifts and resampling covariance are
not corrected. Source failures appear in the report and cause nonzero exit.

The separate `experimental.workflow` / `assess_fixed_slit_sources.py` entry
point **rebuilds** a selected sample from CALs; that is a different operation.

## Human review in HTML

Run `python scripts/experimental/source_analysis/build_fs_review_html.py /path/to/assessment` to generate
`REVIEW.html` beside `run_summary.json`. Open it in a browser. It shows one
source at a time, with search, status filtering, Next/Previous (J/K), notes,
Good/Bad/Unreviewed flags (G/B/U), and wavelength-mask requests in observed µm.
The page displays all selected sources, including extraction/fit skips.

Decisions autosave in browser storage when available. **Export decisions**
downloads `fs_review_decisions.json`; keep this file and provide it for the
next refitting batch. **Import decisions** restores or merges a saved file
for the same source sample, replacing existing decisions for matching IDs.
Opening the page in another browser or URL may use different browser storage.
The page cannot directly change local science files or launch Python fits.
Bad-spectrum flags are review decisions only; they do not delete data or
change the visit rejection list. Mask requests remain pending until applied.

To apply a source-specific fit exclusion, save
`<source_extract_stem>_fit_masks.json` beside that source's review PNG:

```json
{"exclusions_um": [[4.99, 5.02, "Suspected artifact; human review"]]}
```

`make_source_review` loads this optional file on every refit, adds it to the
standard sky exclusions, excludes every overlapping native bin from all
spectral-template fits, shades the interval in the PNG, and records the
combined exclusions in the diagnostic JSON. Plot refreshes retain the saved
exclusions. Extraction CSVs and spatial fits are unchanged. Rebuild the HTML
after applying masks or updating fits to refresh its displayed results.

Apply an exported set of mask requests and refit affected sources with:

```sh
python scripts/experimental/source_analysis/apply_fs_review_masks.py /path/to/fs_review_decisions.json \
  --output /path/to/assessment
```

The command validates the sample and intervals, retains existing exclusions,
backs up affected reviews and mask sidecars under `manual_mask_batches/`,
then refits only sources whose requested intervals are not already covered
by saved fit exclusions, regardless of their review status. Rating-only imports
refresh the report and HTML without loading templates. It verifies that overlapping bins are unused by each template family
and that extraction/S2D hashes are unchanged. It refreshes the assessment and
HTML page and saves the original decisions and an application audit. Bad
flags alone do not trigger refitting or deletion.

### Live mask-and-refit review

Run the local service in the JWST reduction environment:

```sh
python scripts/experimental/source_analysis/serve_fs_review.py /path/to/assessment
```

Open `http://127.0.0.1:8765/REVIEW.html`. The header confirms live refitting is
connected. **Add mask request** then saves the interval, queues a real Python
refit of that source, and refreshes its PNG, family and redshift when complete.
The fit takes time; progress and failures appear in the header, and other
sources remain available for review. Jobs run one at a time. Input spectra
remain unchanged; existing backups and verification in `apply_fs_review_masks`
are retained. Requests/logs live under `live_refits/`. Keep the service running
while reviewing. Static/file-based HTML still supports offline request export.

The measured-spectrum vertical limits use only retained fitting bins and their
one-sigma uncertainties. Excluded artifacts remain visible where they enter
the displayed range but cannot set the vertical scale. Real retained peaks
are included without percentile clipping.

### Expand the significance limit

`assess_fixed_slit_sources.py --min-significance 15` uses a corrected
`trace_sig2 > 15` fitting cut; the default remains 20. The threshold is saved
in `assessment_settings.json` and used in the report text. Use a fresh output
folder for a different sample/threshold, preserving selection snapshots and
prior reviews. Existing successful fits need not be repeated when lowering
the eligibility cut. Copy retained source-specific mask files and matching
review products, and carry human decisions by source ID into the expanded
sample's decision file. The HTML page seeds its initial decisions from
`human_review_decisions.json`; new sources start unreviewed.

`python scripts/experimental/source_analysis/build_fs_skip_reviews.py /path/to/assessment` adds PNGs for
sources skipped because background/aperture support is inadequate. The
assessment's **2D/background** links and the HTML review show unsubtracted
SCI, the median spatial profile, and usable background-row counts. Initial
trace/3σ guards and row exclusions explain the geometry; PSF-dependent guards
can be wider. These plots are inspection aids, not successful background fits
or extracted spectra. CAL artifact-detection skips are a separate condition.

### Integration-time distribution

`python scripts/plot_fs_integration_times.py /path/to/assessment` plots the
selected nod-aware groups using `SCI.XPOSURE` in seconds. It counts one
selected transverse group per source in this assessment, including extraction
and significance skips with a selected S2D. Candidates without a selected group
are omitted. Outputs include full-range/logarithmic and short-integration
histograms, a per-product CSV, SVG, PNG and a numerical summary. This is a
review-sample distribution, not the complete survey, and applies no time cut.

### Skipped human reviews

**Skipped** is separate from Unreviewed. An extraction skip without an explicit
human rating automatically receives this category because no fitted spectrum
is available to review. Existing Good/Bad judgments and notes are preserved.
Skipped is available in the rating selector, filter and JSON exports, is sorted
after Good and before Bad, and is omitted from the review-progress denominator.
Legacy browser/export entries that label an unavailable extraction Unreviewed
are normalized to Skipped. The original processing outcome and diagnostic
links remain available.
