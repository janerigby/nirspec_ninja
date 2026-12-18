# Fixed-slit sample and analysis context — 2026-12-01

Organization update (2026-12-09): this dated record moved here from its former location. Read [CONTEXT.md](CONTEXT.md) for current state; root paths and older sample totals below may be historical.

This file records the nearly final human-reviewed PRISM fixed-slit sample and
how to regenerate its standard science plots from cached products.

## Released merged catalog

The user subsequently authorized merging the main sample and completed pilot.
The canonical released catalog is now
`/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0`.
Read `reports/FS_prism_sources_v1.0.md` there for the current selection,
separate Good/Bad/Skipped tables, corrections and reproduction instructions.
It contains 134 Good, 30 Bad and 48 Skipped entries. Spectra and PNGs were
relocated byte-for-byte with compatibility symlinks at their old locations;
the sections below describe the parent assessments and their historical state.
Do not overwrite the released files by reprocessing through those symlinks.
Use fresh output directories for future scientific changes.

The old repository ASSESSMENT.md still references the main parent assessment;
use the merged release's README.md, report and REVIEW.html for the full sample.
The release stores merged Good-source metrics for all 134 sources in reports/.
The 13 Good pilot sources still need explicit manual strong/other group
assignments before regenerating an overview split into those visual groups.

## Authoritative sample

Repository: `/Users/jrrigby1/AI_experiments/Coding/nirspec_ninja`.
Active assessment: `/Users/jrrigby1/AI_experiments/Temp/FS_source_assessment_sig10_texp400_20261201`.
The repository `ASSESSMENT.md` points to this assessment. `REVIEW.html` is the
human review interface; live fitting was abandoned. Work from cached inputs.

There are 171 retained candidates, 136 successful spectral fits and 35
processing skips. Human ratings are 121 Good, 19 Bad and 31 Skipped; processing
status and human status are separate. The 121 Good spectra are the analysis
sample. Requiring preferred family Galaxy is an additional plot-specific cut,
not a change to the Good sample. A source is a date/visit/slit product; these
counts are not counts of unique astrophysical galaxies.

`selected_inputs.json` freezes candidate identities, original ranks and screening.
`run_summary.json` freezes extraction/fit paths and processing outcomes.
`human_review_decisions.json` is authoritative for ratings and mask requests;
the latest imported export was `Temp/fs_review_decisions (9).json`. Do not
replace these choices with inferred classifications or recreate decisions.
Display IDs use date_Vvisit_aperture; internal ranks remain stable for links.
Review sorting: Unreviewed, Mask requested, Good, Skipped, Bad. Skipped means
human review tools were insufficient; it is not an unreviewed spectrum.

## Selection and extraction

- Candidate cache selection reached trace_sig2 >=10. This selection significance
  is saved in `run_summary.json` and differs from the re-extracted significance.
- Re-extracted spectra must pass corrected trace_sig2 >10. Read the corrected
  value from review metadata or `corrected_trace_sig2` on threshold skips.
  Older reused diagnostics can still record their original threshold of 20.
- Retain selected-nod `SCI.XPOSURE >=400 s`, inclusively. Six measured shorter
  exposures were removed. Do not substitute visit totals or `EFFEXPTM` for the
  selected-nod exposure. Sixteen candidates have no selected transverse source
  group and hence no accepted nod-aware exposure; retained as unavailable skips,
  not assigned zero exposure. See `sample_policy.json`, `excluded_by_exposure.csv`
  and `exposure_cut_provenance.json`.
- Visit exclusions and glow screening are frozen in `screening_policy.json` and
  per-candidate `visit_screening`, with input list paths/hashes. Preserve all of
  them, including the additional rejected visits and V1249 prefix exclusion.
- Nod-aware CAL preparation groups transverse positions (0.03 arcsec tolerance,
  minimum fraction 0.25, best group only), threshold 10, clip_nan 5 and CAL artifact
  rejection enabled. Exact detector parameters, code hashes, CAL hashes, selected
  S2D paths and runtime versions are in each row's `cal_preparation` provenance.
- Extraction tries the curved PSF aperture then a fixed aperture. Background
  guard is 3 sigma and smoothing 0.5 micron; preserve per-object background rows
  and extraction provenance. No further slit-edge recovery was requested.
  Review PNGs for background failures are retained for possible future work.
- CAL-level artifact handling is enabled; the separate post-extraction nod
  artifact masking is disabled. Do not interpret that flag as no rejection.

Cached source inputs: `Temp/FS_sources`, `Temp/Prism`, `Temp/Nod_artifact`.
Products also reference earlier `Temp/FS_source_assessment_*` directories,
including nested `previous_products` symlinks. Do not delete those directories:
the active assessment alone is not a self-contained raw-data archive.

## Fits, masks and measurements

Review diagnostics save Galaxy/Star/Cool dwarf fits, template hashes and settings.
Galaxy fits use a nonnegative FSPS continuum mixture plus emission complexes,
point-source PRISM LSF, z=0–12, dlog(1+z)=0.002. Redshifts and family preferences
are provisional; Good means human-approved spectrum, not confirmed redshift.
Default excluded intervals are 1.03–1.14 and 3.15–3.45 micron. Preserve every
`*_fit_masks.json`, each diagnostic's `fit_exclusions_um`, and human requests.
Mask intervals are grey spectral segments. Plot scaling uses retained bins.

`good_source_metrics_20261201/good_source_spectral_metrics.csv` holds:

- Median finite extracted fnu over the full observed 2.5–3.5 micron band,
  including the default sky exclusion: save only microJy. Not a line-free median.
- Independent blind brightest observed-feature flux in erg/s/cm²: local quadratic
  continuum plus bin-integrated Gaussian, 1–3 times point LSF, formal S/N >=5,
  a two-sided peak and >=95% usable profile coverage. Treat flagged features as
  exploratory. These columns remain independent of the EW feature choice.
- Rough rest EW: Hα blend first, then combined [O III]+Hβ, then another named
  detected line. Availability requires coverage and formal S/N >=5. Hα can
  contain unresolved [N II]; [O III] 5008/4960 is fixed to 2.98 in the complex.
  Store `ew_feature`, observed/rest component wavelengths and `ew_rest_A`.
  Use the local fitted continuum and provisional galaxy redshift. No EW for
  a nonpositive continuum. There are currently 69 numerical EWs.

`line_measurement_overrides.json` permanently rejects the false line/EW for
2025-01-05_V06368027001_S400A1 (former rank 157); preserve this override during
every remeasurement. Its Good rating and continuum measurement remain valid.
The visual emission grouping places it in Other Good. Visual groups are
manual/provisional, stored in `good_spectra_emission_groups.json` (47 strong,
74 other). Never silently overwrite them with an automatic EW classifier.

## One command for the standard plots

From the repository, use the JWST environment:

```sh
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/Users/jrrigby1/AI_experiments/Temp/mplconfig /Users/jrrigby1/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/bin/python scripts/experimental/source_analysis/make_fs_analysis_plots.py
```

An explicit assessment path can be supplied as the positional argument;
`--metrics PATH` resolves ambiguity if several metrics tables exist. The command
uses saved fits and metrics without refitting or changing selection/ratings.
It rebuilds PNG, SVG and JSON manifests for:

1. Strong emission sources, decreasing rest EW, He I 1.0833 guide included.
2. Other Good sources, decreasing median fnu near 3 micron.
3. Ten Good galaxies with highest selected-nod exposure, decreasing exposure.
4. Ten Good galaxies with highest leading-continuum template A_V, decreasing
   A_V, ties by increasing redshift then source identity.
5. Good spectra with exposure <1000 s, increasing provisional redshift.

Every panel shows wavelength ticks/title, exposure in ks rounded to one decimal,
EW and feature identity when available. No numerical rank prefix or observed
EW wavelength label. Wavelengths remain in the measurements table. Omit Paγ,
Brγ, [S II], [N II] labels; He I is enabled only for the strong-source plot.

The attenuation ranking reproduces the review legend: choose the continuum
component with largest integrated fnu contribution over Galaxy-used bins,
excluding rest wavelengths <=1216 Å. Read its supplied A_V from its template
header. Report its continuum fraction as well. This is not a single fitted
extinction of the mixture, and is not a Balmer-decrement extinction. Template
age/shape and uncertain redshift can affect this ranking. The top ten span
leading-component A_V approximately 0.79–2.94 mag; equal values are tied.

## Re-creating the sample

`sample_snapshot_20261201/` in the active assessment contains frozen choices,
review CSV/JSON products, extracted spectra, measurements, a source-code ZIP,
and `manifest.json` with SHA256 checks and external CAL/S2D/template references.
It is a frozen checkpoint, not a replacement for the caches. The snapshot also
includes a machine-readable sample membership table and SNR yield table.

For exact recovery of current classifications and spectra, restore that
checkpoint and verify its hashes; preserve the original paths or deliberately
remap the paths in a new copy. Use the saved review CSV/JSON fits for plots.
The snapshot records current code; historical extraction code is identified
by per-product hashes and may differ. New extraction is a reprocessing run,
not guaranteed bit-for-bit recovery of the frozen products.

For intentional reprocessing, use a fresh output directory:

```sh
python scripts/assess_fixed_slit_sources.py FROZEN/selected_inputs.json --output NEW --cal-dir /Users/jrrigby1/AI_experiments/Temp/Nod_artifact --min-significance 10
```

Here and below `python` means the same JWST runtime with `PYTHONPATH=src`.
Use the selected-input CAL/S2D provenance to check cache pairings first. Restore
the frozen source mask sidecars into NEW before fitting, then import the frozen
decisions using `scripts/experimental/source_analysis/apply_fs_review_masks.py DECISIONS --output NEW`.
The exposure-filter command is
`scripts/filter_fs_exposure_sample.py NEW --output FILTERED --minimum 400`.
Do not change the frozen selection, apply masks twice, or import decisions from
a different dataset without checking identities. Reattach the matching group
assignments and measurement override. Recompute all Good-source metrics with
`scripts/measure_good_fs_sources.py FILTERED --output NEW_METRICS`; its output
directory must not already exist. It automatically applies priority EWs.
For an existing metrics directory, `scripts/measure_fs_priority_ews.py FILTERED`
updates the current dated metrics EW columns and preserves blind-feature fluxes.

## Whether to go deeper

Current human yield by original candidate-selection trace_sig2 (not corrected
extraction significance or wavelength-bin S/N):

| trace_sig2 | Candidates | Good | Bad | Skipped |
|---|---:|---:|---:|---:|
| 10–12 | 37 | 19 | 3 | 15 |
| 12–15 | 42 | 29 | 5 | 8 |
| 15–20 | 37 | 31 | 3 | 3 |
| >=20 | 55 | 42 | 8 | 5 |

At 10–12, 51% of candidates are Good and 86% of the Good+Bad subset are Good;
41% are human Skipped. This favors a limited 8–10 pilot rather than assuming
the present sample is exhausted. Keep the 400 s cut and visit screening; use
a separate selection/report so the current sample is untouched. A pilot needs
an explicitly relaxed corrected-significance threshold as well; merely adding
lower-significance cached candidates can leave them screened out. Review yield,
redshift ambiguity and artifact burden before extending further. No <10 pilot
has been run, and these counts do not predict its completeness or purity.

## Lower-significance pilot completed afterward

The user authorized the 8–10 pilot. Its separate results are in
`/Users/jrrigby1/AI_experiments/Temp/FS_source_pilot_sig8to10_texp400_20261201`;
see that directory's `PILOT_CONTEXT.md`, `ASSESSMENT.md` and `REVIEW.html`.
Of 60 cached source products in the original 8 <= trace_sig2 <10 bin, 15 failed
the frozen visit screen. All 45 eligible candidates were processed; four were
removed for selected-nod exposures <400 s. The retained pilot has 24 fitted
Unreviewed spectra and 17 processing skips, with no failures. Twelve skips have
no selected transverse group and unknown exposure. Four have source/background
limitations; one fails the re-extracted significance cut. Human Good yield
remains unmeasured. Main sample membership, ratings and spectra are unchanged.

The pilot exposed a hardcoded detection/extraction threshold of 10 upstream
of the configurable fit threshold. `experimental/workflow.py` now passes
min(10, minimum significance) to both CAL preparation and extraction, so all
pilot stages use 8; existing thresholds >=10 retain their prior behavior.
The initial `_raw_` pilot attempt was interrupted and is superseded. Preserve
the final pilot selection, per-product provenance and separate human decisions.

## Recovery merge incorporated

All eleven recovered spectra are now merged and human-rated Good, including
merged #147 and #197. Current totals: 145 Good, 30 Bad, 37 Skipped; 171 fitted
spectra and 41 processing skips. The report, separate CSV tables, measurements
for all 145 Good sources and the merged review are updated. The repository
ASSESSMENT.md now points to the released catalog assessment. The earlier
sections and parent checkpoints describe historical states. Skipped table
reasons are letter-coded, with the key at the bottom of both current reports.
