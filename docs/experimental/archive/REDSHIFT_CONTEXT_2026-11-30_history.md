# Fixed-slit redshift work: handoff for a new chat

Updated 2026-11-26. Resume from this file and `USER_PREFERENCES.md`.

## Latest chart refinements (2026-11-29)

All 64 ASSESSMENT PNGs refreshed in place with XPOSURE seconds at the top,
read from matched S2D SCI (primary-header fallback), also saved in review JSON.
Verified each against its S2D header. Row-2 measured flux is thicker black above
thin colored models. Expected prominent galaxy emission-line positions are
marked at the galaxy-fit z, with a nominal PAH3.3 band guide; close features use
grouped labels and individual dotted lines. These are expected positions, not
detected/source-associated claims. Bottom-left Y axis now has five explicit
numeric ticks evenly spaced in its displayed transform and horizontal guides;
z display remains 0–8. No spectral fits/assessments changed. Eight review tests
passed, including marker wavelengths and narrow/wide-range tick labeling.
Refresh script: `Temp/FS_source_assessment_sig20/refresh_style.py`.

## Initial assessment of all trace_sig2 >20 sources (2026-11-29)

User explicitly deferred the source-versus-background feature-origin checks;
keep this as an outstanding science validation task. Do not claim that features
are source-associated merely because a template fits. They requested a best
guess on every chart (extended or not; best fitting template), and a run on all
original trace_sig2 >20 sources. Selected 64, all PRISM, with no non-flat cut.

`source_review.initial_assessment` now adds a provisional morphology label and
the winning family-best model using residual scores on shared wavelength bins
(>=20 bins). Galaxy results are mixtures with candidate z; stars/dwarfs identify
their individual templates. Extent >= the existing Δχ²=9 criterion is Extended,
otherwise Unresolved; missing/boundary fits are Uncertain. No calibrated class
probabilities or morphology-driven stellar veto. Both guesses remain visible
if, e.g., a stellar spectrum wins while the profile looks extended.
PNG bottom right starts with "Best guess (provisional)"; JSON contains
assessment.provisional=true and feature_origin_checked=false. Spectral LSF
remains point-source for extended sources, as previously agreed.

Run/output directory: `Temp/FS_source_assessment_sig20/` with ASSESSMENT.md,
selected_inputs.json, run_summary.json and reproducible run_assessment.py.
Curved extraction used where possible; original fixed extraction retained
with recorded fallback reasons where the PSF aperture cannot be established.
Fifteen prior spectral fits are reused and re-rendered; remaining sources are
newly fitted. Seven regression suites passed at
`Temp/source_extraction_review/20261129_083748_lqy9cr5_/`.
Run completed and all 64 PNG/CSV/JSON sets verified. Provisional morphology:
59 Extended, 2 Unresolved, 3 Uncertain. Lowest shared-bin scores: 58 Galaxy
mixtures, 6 individual stellar templates; no cool-dwarf family winners. These
are model suggestions, not secure classifications or BD exclusions. Apertures:
61 curved and 3 explicitly recorded fixed-aperture fallbacks. Index retains
galaxy-fit z for all sources, including when a stellar model wins. Deferred
feature-origin flag is false in every assessment. A JSON-writing issue affected
the cached refreshes on the first pass; all 15 were rerun successfully and
merged into the final successful run_summary.json via finalize.py. Counts and
verification are recorded in assessment_counts.json. Original data untouched.

## Latest: concise PNG diagnostics and z~0.39 example (2026-11-26)

User requested documenting point-LSF limitation for extended sources and leaving
it alone. Added explicit section to SOURCE_CLASSIFICATION.md: spatial PSF(lambda)
extraction does not include spectral morphological broadening; across-slit
illumination cannot be inferred uniquely from along-slit width. All spectra
still use point LSF. No intermediate/uniform spectral modeling now.

Bottom-right panels simplified to three family scores on shared bins, largest
galaxy residual wavelength/ERR, and a spatial search-boundary warning only when
needed. Removed repeated assumptions/probability disclaimers and duplicated
spatial metrics. Refreshed all ten current PNGs; six review tests passed.

User asks what is required to confidently identify 2023-08-22 VID01208047001
S400A1 as compact galaxy z~0.39. Current best z=0.39375285; intrinsic along-slit
FWHM~0.38 arcsec under Gaussian/0.1 arcsec-row assumptions; aperture not clipped.
Candidate features: observed 0.916 micron vs Halpha expected 0.915; observed
2.631 vs Paalpha expected 2.614; strong 4.601 vs PAH3.29 expected 4.585.
These are proposed identifications, not measured line-centroid fits; blending,
PAH profile and PRISM LSF matter. Largest residual is +12.06 ERR at 2.631 microns.
Practical next verification: source-coincident features in S2D/background and
individual exposures if available; confirm multi-feature redshift with local
continuum/free line amplitudes and modest local z refinement; check extension
and width in independent wavelength bands. No external catalog matching (user
explicitly rejected it); no production-grade posterior/classifier requested.

## Latest scope and selection changes (2026-11-26)

User reiterates goal: explore interesting science in serendipitous spectra;
avoid developing a production-grade extraction/classification engine.
Default non-flat selection cut is eliminated in screening/review/redshift APIs
and CLIs (max_nonflat=None); trace_sig2 >10 remains. Explicit --max-nonflat
restores optional screening. Eligible PRISM count rises from 144 to 198.
Updated highest-significance ten are in `Temp/FS_source_reviews_no_nonflat/`;
old report links point to its TOP_TEN.md. Five existing fits reused, five newly
selected sources processed. Rank 6 (2024-02-23 VID04125019001 S200A2) retains
original fixed-aperture extraction because curved-fit width and centroid hit
limits; this exception is explicitly reported and its spectrum reviewed.

Targeting audit in `TARGETING_METADATA.md`: APERNAME is science aperture,
PPS_APER the original PPS aperture, FXD_SLIT primary fixed slit. Our workflow
overrides EXP_TYPE/OPMODE, and the notebook forces SRCTYPE=EXTENDED, so these
are not independent observing-intent/morphology indicators. No workflow edits
to aperture names found. All 2284 copied S2Ds have FXD_SLIT=NONE and MSA/IFU
apertures; none designates a primary FS target, but intentional secondary
placements cannot be ruled out from these headers alone.

User explicitly requested extractor flag: FXD_SLIT==SCI SLTNAME marks
probably_targeted=True. Implemented in extractor reports, morphology/aperture
sidecars, review JSON and a positive "Probably targeted" PNG title annotation.
Existing CSV format unchanged. Non-match is not a proof of serendipity.
Seven regression suites passed at
`Temp/source_extraction_review/20261126_223921_kkb6d2iv/`.

## Latest presentation corrections (2026-11-26)

Verified all ten review dashed S2D boundaries are loaded from the actual
per-column *_aperture.json geometry, with source-row counts checked against
the extraction CSV at valid columns. Refreshed all ten PNGs. Upper-right title
is now simply "Spatial profile"; annotation is two lines: "Point source metric:
Δχ²=..." and "Intrinsic FWHM=...". User prefers "point source metric", and
requested removal of verbose interpretation text from this panel.

User requested combining the old/new reports. The single combined report is
`Temp/FS_source_reviews_curved_aperture/TOP_TEN.md`, with rank, source,
trace_sig2, non-flat, current galaxy-fit redshift, intrinsic FWHM and latest PNG
links. No flux-ratio or chi-square columns. The old high-SNR TOP_TEN.md now
links to this report; update_index.py produces the simplified combined report.
Flux comparisons remain available in JSON diagnostics, not the report table.

## Latest: curved extraction and PNG stellarity metric (2026-11-26)

User authorized improved extraction and requested upper-right stellarity and
next steps. Added `aperture_mode='psf'` to extract_source_s2d/wrap_extract_sources;
fixed mode remains the API default for backward compatibility. PSF mode fits
intrinsic width/centroid with the original background, then uses quadrature
intrinsic+PSF(lambda) widths for the existing enclosed fraction (84%). Fractional
pixel weights, errors, DQ/incomplete columns and extrapolated model fractions
are evaluated per column. Recomputes the same background estimator/smoothing,
excluding the widest source footprint; no sophisticated/iterative background.
PSF-unsupported wavelengths are omitted. Geometry goes in *_aperture.json;
CSV schema/headers retained, aperture_lo/hi describe the envelope in PSF mode.
Orange curves show the actual aperture in review/extraction trace panels.

All ten sources re-extracted and refitted into
`Temp/FS_source_reviews_curved_aperture/`; index `TOP_TEN.md`, measured-flux
comparisons `flux_comparison.json`, products in `extractions/`. Originals intact.
Rank 5 initially reached intrinsic-width limit 1 arcsec; retry with a 2 arcsec
search succeeded. Subsequent spatial reviews allow sufficient width around
the extraction fit. Full-grid default redshift fits completed for all ten.
Median new/old measured flux (old S/N>5) varies ~0.855–1.147 across sources;
these ratios include aperture/centroid/background-row changes, not calibration.

Upper-right text gives stellarity test Δχ²(point)=χ²(PSF-only)-χ²(best broadened),
intrinsic FWHM and interpretation: smaller Δχ² is more PSF-like, not stellar
probability. Independent ERR and exact Gaussian PSF assumptions mean these
values are not calibrated significances; do not use a hard stellar veto yet.
Both model lines remain smoothly sampled; bottom-left display remains z<=8.
Seven standalone suites passed at
`Temp/source_extraction_review/20261126_221650_1irdgulx/` (12 extraction tests,
including variable weights, propagated variance and DQ masking).
Recommended next steps: inspect old/new spectral changes and suspicious pixels,
calibrate PSF consistency with known stars/injections, then improve galaxy
line templates to account for missed strong features before extending the batch.

## Latest PNG feedback (2026-11-26)

User identified artificial triangular red PSF-only curves in the upper right.
Fixed by evaluating analytic pixel-integrated profiles at 20 display samples
per native row, fitting amplitudes only on detector pixels and preserving
native-row predictions. Both model lines are now smooth; data/errors/fits are
unchanged. Six review tests passed including an analytic subpixel-profile check.
User also requested bottom-left redshift plots show no z>8: display is now 0–8,
with y-limits based on that displayed range; fitting scans remain unchanged.
The top ten PNGs are refreshed by `refresh_review_plots.py` in their output
directory, reusing saved spectral fits and the matching Temp/Prism S2Ds.

User suggested considering wavelength-dependent/trapezoidal extraction to
account for lambda/D. Spatial fitting already uses PSF(lambda), but existing
boxcar aperture is fixed. Documented a proposed trial aperture with boundaries
set by quadrature intrinsic+measured PSF widths at the same Gaussian enclosed
fraction, fractional spatial-pixel weights, clipping/DQ handling and existing
background method. No changed extraction/flux products yet. See the final
section of `SOURCE_CLASSIFICATION.md`. Effective supplied PSF FWHM is ~0.160
arcsec at 0.65 microns and ~0.225 at 5.3, so use measured widths rather than
pure lambda scaling. Broader intrinsic sources change less with wavelength.

## Latest batch expansion: top ten with copied S2Ds (2026-11-26)

User copied matching S2Ds into `Temp/Prism` and requested updating the initial
three and extending to ten highest-significance sources. All ten eligible
sources completed at default z sampling, point LSF and Bobcat-expanded library.
All ten have actual matched S2D images and refitted spatial profiles (no saved
sidecar fallback). Inputs/extractions preserved. Ranking retained the existing
trace_sig2 >10 and non-flat <=6% cuts; significance spans 64.753 to 35.521.
Rank 6 and rank 9 are different slits of the same 2022-05-03 VID01448011001 visit.

Review index: `Temp/FS_source_reviews_high_snr/TOP_TEN.md`.
Reproducible run script: `run_top_ten.py` in that directory; input selections
and successful results are in `top_ten_inputs.json` and `top_ten_results.json`.
Original first three PNG names were refreshed in place; remaining seven added.
Verified all ten JSONs record copied S2D paths/hashes, S2D-refit morphology,
point LSF, 429 Bobcat models and no quasars. Visually checked the output layouts.
`FIRST_LOOK.md` now notes that raw S2D panels are available. Earlier inaccessible
S2D notes below are historical; current copy path is readable.

## New batch: first high-SNR review (2026-11-26)

User supplied a new `Temp/FS_sources` batch and asked to start with the highest
SNR and review those first. Ranked 459 CSVs by trace_sig2; 144 pass existing
PRISM eligibility (trace_sig2 >10, non-flat <=6%). Highest overall, 119.959,
fails non-flat (13.351%); retained the existing cut rather than overriding it.
Processed only the first three eligible sources, at default redshift sampling:
2025-01-06 VID05997003001 S200A1 (64.753), 2022-10-23 VID02756001001 S400A1
(49.978), 2024-02-14 VID01176311001 S200A2 (44.527). Outputs, full ranking and
first-look links/notes: `Temp/FS_source_reviews_high_snr/FIRST_LOOK.md`.

Raw matching S2Ds are under `/Volumes/Rawdata` and inaccessible in this session.
Review now handles unreadable S2D hashes gracefully and shows saved morphology
sidecar width scans as explicitly not refitted; original extraction PNGs are
linked for trace/profile review. Reader now accepts empty optional metadata
values (e.g. blank TARGNAME) without modifying CSVs. Ten redshift/review tests
passed including these batch edge cases. All three galaxy suggestions leave
large residuals: z~1.088 misses much of a 3.91 micron feature; z~1.881 misses
a 3.1–3.3 micron trough; z~1.494 does not explain a narrow ~5.0 micron spike.
These are review suggestions, not classifications/secure redshifts. Stop after
these first three for the requested human review; rest of batch not processed.

## Latest: Bobcat implementation authorized (2026-11-26)

User authorized implementing the reasonably sized local Bobcat 2018 spectra.
`bobcat.py` now streams gzip members from `References_and_Tools/spectra.tar`
and caches all 429 models at sampling R=4000, 0.5–5.8 microns, in
`Temp/nirspec_ninja_templates/bobcat2018_prism.npz`. The review loader adds
them to the existing cool-dwarf family; individual fits, no mixtures or mass
classification. CLI options `--bobcat-archive`/`--bobcat-cache` override defaults.
Archive SHA-256 validates cache reuse. No downloads or full archive extraction.
Earlier paused/investigation-only notes below are history; the large-download
plan remains rejected. PRISM only, no photometry/QSO fits, point LSF default,
grayscale S2D with brighter black, existing background/extraction unchanged.

Direct native-LSF comparisons across five temperatures and three point slit
LSFs support R=4000 sampling: worst median difference 0.055%, per-bin 0.693%
above 1e-4 of each model peak. See `BOBCAT_2018_ASSESSMENT.md` for limitations.
Seven regression suites passed at
`Temp/source_extraction_review/20261126_171257_g9xrq6_p/`.
All 429 spectra built successfully; cache is 15676488 bytes, 9805 samples/model.
An exact 800 K logg=5.00 Bobcat injection recovered the same template (sanity
check, not empirical completeness validation). Results are in
`Temp/bobcat_validation/injection.json`; native-vs-cache checks are in
`Temp/bobcat_validation/sampling.json`. The default-grid January 5 review was
regenerated and visually checked in `Temp/source_review_bobcat/`; its best
cool-dwarf suggestion remains BT-Settl, with Bobcat alternatives now tested.

## Paused at user's request (2026-11-26)

Subsequent user request authorizes **investigation** of the reasonably sized
local Bobcat 2018 `References_and_Tools/spectra.tar`, not a revival of the large
archive-download plan. See `BOBCAT_2018_ASSESSMENT.md`: 429 solar-metallicity
models (39 temperatures 200–2400 K by 11 gravities); five audited spectra span
0.4–50 microns. A compact all-model PRISM cache could be about 8 MiB at sampling
R=2000. Preliminary sampling differences need further verification. No production
integration or archive extraction was performed; the current review library
is unchanged. This local archive is a feasible next option if authorized.

Stop source-classification/template development until the user restarts it.
No library downloads or further batch processing are requested now.

Latest scope: **PRISM only, spectra only, no photometry**, with every source
reviewed by a human. PNG review sheets are the main product; model suggestions
must not become automated classifications. QSO templates remain disabled and
the point-source spectral LSF is the default. Keep the existing background and
extraction products unchanged.

BD-Finder was inspected at
`/Users/jrrigby1/AI_experiments/References_and_Tools/BD-Finder`.
Its BDFit/StarFit interface fits photometry, but includes download URLs and
raw-spectrum readers for Sonora Bobcat, Cholla, Elf Owl, Diamondback, LOW-Z
and ATMO2020. The checkout's seven HDF5 files contain photometry grids in 55
filters, metadata and wavelength ranges; **no raw spectra were found there**.
Code-declared ranges: Elf Owl 0.6–15 microns, Diamondback 0.3–250, Bobcat
0.4–50. These ranges were not verified against actual raw files. Default
R=300 resampling is sampling, not our wavelength-dependent PRISM LSF.

Rejected next plan: download full Sonora grids (tens of GB), or retrieve only
30–50 representative spectra from their archives. The user confirmed that
obtaining even the selected spectra requires downloading tens of GB and told
us to halt. **Do not restart this archive-download approach.** No Sonora
downloads, installation, or spectral integration was performed. If resumed,
seek a genuinely small, directly accessible PRISM-appropriate library; broad
atmosphere-parameter fitting and higher-resolution extensibility are not goals.

Current review templates remain grizli's galaxy continua/lines, local BT-Settl
atmospheres and eight empirical late-M/L/T spectra (plus the local carbon-star
alternative when coverage permits). Their limitations are recorded in
`SOURCE_CLASSIFICATION.md`. General stellar and BD coverage remains incomplete.

Latest reviewed PNG is in `Temp/source_review_point_no_qso/`, for the January 5
VID02418015001 S200A2 source, default redshift grid, point LSF, grayscale S2D
with brighter signal black. Nine redshift/review tests passed. The full source
batch has not been run through the new review tool. Source-family probabilities,
calibrated redshift posteriors, and a validated spatial stellar veto remain
unimplemented. Read `SOURCE_CLASSIFICATION.md` for the CLI and scientific limits.

## Source classification follow-up (2026-11-26)

Latest user correction: **disable QSO templates for now**; review-template
loading no longer loads or fits quasars. Both review and original redshift
runners/APIs now default to the **point-source LSF**, rather than profiling
point/uniform cases. Explicit resolution overrides are still available.
The review S2D panel uses Greys, brighter signal black. Earlier descriptions
below of quasar fits and both-LSF defaults describe historical validation.
Updated default-grid example: `Temp/source_review_point_no_qso/`.
Nine combined redshift/review tests passed after this correction.


Human-review development is now implemented in `source_review.py` and
`scripts/review_source_spectra.py`. See `SOURCE_CLASSIFICATION.md` for the CLI.
It writes review PNGs, model CSVs and JSON fit/provenance diagnostics, with
no automatic classification. Local grizli galaxy/quasar components and
individual stellar/cool-dwarf templates are compared; existing extraction and
redshift products are untouched. Missing S2Ds are clearly marked. Default
suggestions require at least 50% wavelength-bin coverage (configurable), since
the quasar continuum cannot span all observed wavelengths at every redshift.
Redshift scores are chi2/N with varying coverage, not likelihoods. NumPy cast
and trapz compatibility is scoped to serial grizli loading in this new tool.
Six standalone suites passed at
`Temp/source_extraction_review/20261126_141507_otm0hcvb/`; the subsequently
expanded five-test review suite also passed. A visually inspected real-source
review using both LSFs and dlog(1+z)=0.02 is in `Temp/source_review_validation/`.
The same source also completed and was visually reviewed at the default
0.002 grid with both LSFs in `Temp/source_review_default/`. The full source
batch has not been run through this new review tool.

See `SOURCE_CLASSIFICATION.md` for the proposed morphology → spectral family
→ galaxy redshift flow and audited local stellar/cool-dwarf template coverage.
The galaxy scanner still does not compare stellar hypotheses. Added
`source_morphology.py`, invoked by successful source extraction, producing a
separate `*_source_extract_morphology.json` and report entry without changing
CSV formats or spectral calculations. It fits pixel-integrated Gaussian PSF
profiles versus intrinsic extension with the existing background fixed.
Extent labels/thresholds are provisional, not a validated stellar veto.
All five standalone regression suites passed at
`Temp/source_extraction_review/20261126_140300_2j2x38kv/` (11 extraction tests).
The January 5 VID02418015001 S200A2 example produced an extended candidate,
intrinsic Gaussian FWHM 0.64 arcsec, under the stated assumptions; products are
in `Temp/morphology_validation/`. This is not a validated source identification.

## Purpose and user decisions

Estimate redshifts from extracted NIRSpec fixed-slit spectra with grizli.
The existing source/background extraction workflow must retain its products.
The user calls these photometric redshifts, but the current implementation is
a spectrum-derived galaxy-template profile-likelihood scan, not a broadband
photo-z calculation or grizli beam fit.

- Fit the **measured** `fnu,fnu_err`, not the Gaussian-extrapolated flux.
- Eligibility: **`trace_sig2 > 10`** and **`non-flat <= 6%`**, both configurable.
  Skip missing/nonfinite metrics. The user clarified `trace_sig2`, not the
  recorded `source_threshold`, is the detection metric.
- **Do not introduce a more sophisticated fitted background.** Keep the
  existing background model. This instruction also applied to discussion of
  trace-width fitting and should be respected in future redshift work.
- Requested output root (preserve spelling and singular `FS_source`):
  `/Users/jrrigby1/SCIENCE/JWST_Data/NIRSpec_FS/FS_source/Redshift_likelyhood`.
- Need likelihood CSVs and diagnostic PNGs.
- No authorization to implement the proposed posterior/PDF extension yet;
  the latest request was to save context and resume in a new chat.

## Current implementation

- `src/nirspec_ninja/fixed_slit/redshift.py`
- `scripts/fit_source_redshifts.py`
- `tests/test_source_redshift.py`
- `scripts/test_source_extraction.py` includes the redshift suite.
- Documentation: `src/nirspec_ninja/fixed_slit/README.md` (Galaxy redshift
  likelihoods), `scripts/README.md`, `MIGRATION_STATUS.md`.
- `pyproject.toml` has optional `redshift` dependencies: grizli and eazy.

`fit_source_redshift` reads the background-compatible `##KEYWORD  VALUE`
headers, screens inputs, and uses grizli's 12 FSPS no-line continuum templates
plus four emission-line complexes, with 400 km/s intrinsic line FWHM.
Template amplitudes are nonnegative and optimized by NNLS at each redshift.
There is no additional fitted background, flux smoothing, aperture correction,
photometry, or template-amplitude marginalization in this redshift routine.

The forward model convolves template F_lambda with a wavelength-dependent
Gaussian spectral LSF, integrates into native wavelength bins and converts
to F_nu. A sparse response operates on a log wavelength grid with step 0.0001.
Bin edges retain native column positions; missing flux/wavelength samples do
not become measured bins or spuriously enlarged bins spanning gaps.
IGM absorption explicitly uses `eazy.igm.Inoue14`; missing eazy fails rather
than silently omitting IGM.

Initial support is **PRISM only**, with fitting bins restricted to 0.6–5.3 µm.
Other gratings are skipped pending spectral-LSF calibration. Point-source and
uniform-illumination PRISM resolving-power polynomials are transcribed from
`Coding/FS/FS_Serendip/fs_serendip/lsf.py`, which cites the local notebooks
`Measure_NIRSpec_FS_LSF_ptsrc.ipynb` and
`NIRSpec_LSF_from_ptsrc_to_uniform_illum.ipynb`. Their coefficients and source
are recorded in the module and output JSON. These are spectral-resolution
models, **not the wavelength-dependent spatial PSF**. Along-slit source width
does not specify illumination across the slit.

Both illumination cases are evaluated by default; CLI `--resolution` selects
`both`, `point`, or `uniform`. A question about this choice was asked, but no
explicit choice was received; both cases were retained and explained to the
user. The combined curve profiles over illumination by selecting the smaller
chi-square at each redshift, rather than averaging the cases.

Grid defaults: z=0–12, steps of 0.002 in log(1+z), including the upper endpoint.
No continuous redshift refinement is implemented. CLI parameters expose range
and step, screening limits, output root, resolution choice and grizli path.
Individual failures do not abort the batch; a summary records skip/failure
reasons. Relative input subdirectories are retained beneath the output root.
Matching generated files are replaced on rerun; inputs are not edited.

## Products and meaning of the lower panel

For each fitted source:

- `*_redshift_likelihood.csv`: z, profiled chi-square, delta chi-square,
  relative likelihood, normalized profile-likelihood density and per-case
  chi-square. Headers use `##KEYWORD  VALUE` and record cuts, best z, best
  resolution case, chi-square per used bin and likelihood type.
- `*_redshift_model.csv`: measured flux/error, best model, wavelength and use mask.
- `*_redshift.json`: input hash, original metadata, grizli version/module,
  continuum-template hashes, settings, resolution coefficients, per-case best
  coefficients/redshifts, boundary and nearly-flat-likelihood flags, assumptions.
- `*_redshift.png`: measured spectrum and galaxy model; standardized residuals;
  relative likelihood versus z for point/uniform spectral LSF.
- `redshift_run_summary.json`: batch outcomes.

The PNG's lower panel plots `exp[-(chi2_case(z) - global_best_chi2)/2]`.
Blue/orange show point/uniform illumination. The best reaches 1; a dashed
vertical line marks the best z. This is **not** a calibrated probability that
the source has that redshift. The normalized CSV curve likewise is not a
marginalized posterior. Independent Gaussian errors, template mismatch and
unmodeled covariance can make it too narrow or incorrect. A galaxy fit does
not establish that the source is a galaxy.

## Dependencies, runtime and NumPy compatibility fix

Local grizli checkout:
`/Users/jrrigby1/AI_experiments/References_and_Tools/grizli`.
The runner uses it by default. Initially it lacked generated `grizli/version.py`
and dependencies; the user was instructed to install it in the JWST environment:

```sh
python -m pip install -e ~/AI_experiments/References_and_Tools/grizli
```

Those dependencies are now available in the reference runtime. Actual template
loading reported grizli `1.8.3.dev23+g0f2ce2d87.d20261126`.

The user's first batch log is `/Users/jrrigby1/AI_experiments/Temp/foo` (a text
file, not a directory). It showed 13 correctly skipped files and 10 failures:
grizli's `SpectrumTemplate.__init__` calls `np.cast`, removed in NumPy 2.

Fixed in our module with `_grizli_numpy_compat`: a context manager temporarily
rebinds `grizli.utils.np` to a forwarding proxy providing the old cast operation
via `np.asarray(array, dtype=...)`, restoring the original binding afterward,
including on errors. It does **not** modify the global NumPy module or installed
grizli files. The scanner then consumes template arrays directly. Provenance
records NumPy version and whether the adapter was used. This scoped module
rebinding is intended for the current serial template-loading workflow; revisit
thread safety if simultaneous grizli calls are introduced.

The executable available in this sandbox is:
`/Users/jrrigby1/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/bin/python`.
The user's miniforge executable and the app-bundled Python were blocked, but
this reference executable works. Do not repeat the obsolete claim that all
Python execution is blocked. Network/PyPI DNS was unavailable when attempted.
Set `MPLCONFIGDIR` to a writable Temp directory to avoid sandbox font-cache
messages. Eazy prints an optional missing `dust_attenuation` notice; direct IGM
use succeeds without it in the verified run.

## Verification and real-data example

All five standalone suites passed at:
`~/AI_experiments/Temp/source_extraction_review/20261126_115335_775xvs2j/`.
After the NumPy fix, all **five redshift tests** passed: screening, spectral
response, synthetic break/line recovery, CSV/PNG output and normalized curve,
and compatibility-adapter cleanup. All **16 actual grizli templates** loaded.

Successfully fitted the real January 5 example on both coarse and default grids:
`Temp/FS_sources/2023-01-05/VID02418015001/2023-01-05_VID02418015001_s200a2_s000000002_s2d_source_extract.csv`.
The default-grid results are in:
`/Users/jrrigby1/AI_experiments/Temp/redshift_validation/default_grid/`.
Best galaxy-template minimum: **z=1.41089970641721**, uniform illumination.
The coarse fit's chi-square per used bin was about 1.518. The coarse PNG was
visually inspected and the default-grid run completed successfully. This is
runtime verification, not confirmation of the astrophysical redshift. Do not
present that value as a secure identification. The entire corrected batch has
not been verified here; the user was told to rerun the same command.

Example user command:

```sh
python /Users/jrrigby1/AI_experiments/Coding/nirspec_ninja/scripts/fit_source_redshifts.py ~/AI_experiments/Temp/FS_sources
```

Use `--output ~/AI_experiments/Temp/<review-folder>` for sandbox-accessible results.
The requested SCIENCE output directory is outside the sandbox writable root;
the user-run script creates it, but sandbox tools cannot access/create it.

## Proposed next work: a less overconfident redshift PDF

The user asked what would be required for an actual PDF showing template
variety/mismatch and avoiding overconfidence. The response proposed:

1. Compare source families: galaxy populations/dust/line properties plus stellar
   and cool-dwarf alternatives. Consider Solar System spectra where appropriate.
   A stellar hypothesis belongs near z=0; do not force every trace to be a galaxy.
2. Include a wavelength-dependent template/model-error term, justified and
   calibrated rather than arbitrarily inflating errors.
3. Estimate correlated spectral noise from S2D background rows or realistic
   extraction simulations. The current per-bin errors are not independent.
4. Marginalize over template coefficients, spectral resolution and relevant
   calibration uncertainties rather than optimizing each to a single value.
5. Specify transparent redshift/source-family/parameter priors. Keep the
   existing background model; do not add sophisticated background fitting.
6. Validate posterior interval coverage on known-redshift sources and realistic
   injections before describing any PDF as calibrated.

Suggested first stage was source-family comparisons, a model-error term and
noise-covariance estimates. Show both `P(z | galaxy)` and evidence/support for
the galaxy hypothesis. Normalizing a profile-likelihood curve alone does not
make it a calibrated posterior. User has **not yet asked to implement** this
extension; resume by discussing/acting on their next instruction.

## Relevant extraction context

Source extraction remains boxcar, default 84% Gaussian enclosed flux for S/N,
with measured and separately Gaussian-extrapolated flux columns. It has not
yet been refit with a wavelength-dependent intrinsic-source-plus-PSF model.
The supplied PSF FWHM reference was moved unchanged to
`src/nirspec_ninja/fixed_slit/data/prism_PSF_subsampled_x4.csv`; `psf.py` supplies
interpolation and Gaussian quadrature widths, not full empirical PSF images.

PRISM background continuum is smoothed at 0.5 µm, excluding 3.15–3.45 µm from
the fit. That interval's measured background is subtracted unsmoothed, with
cosine blends over 3.10–3.15 and 3.45–3.50 µm. This protects a real 3.3 µm
background feature reviewed in four examples. Background measurement noise is
retained in source errors; smoothing-fit systematics and resampling covariance
remain unmodeled. Grating background smoothing has **not** been optimized;
its existing 0.5 µm setting is inherited from LEGGOS. These facts matter when
building a more realistic redshift likelihood/noise model.

## Current human-review assessment (2026-11-29)

Latest report: `/Users/jrrigby1/AI_experiments/Temp/FS_source_assessment_sig20_screened/ASSESSMENT.md`.
The prior report now links here; its table is preserved as
`FS_source_assessment_sig20/ASSESSMENT_before_masks_and_screening.md`.
The compact table shows linked visit/slit, significance, spatial guess, best
family/template and galaxy-fit z. Full identifiers/parameters remain in PNGs
and JSON.

User-approved observed-frame fit exclusions: 1.03–1.14 µm (sky He I) and
3.15–3.45 µm (sky PAH). All spectral families exclude overlapping native bins;
spatial fits exclude columns by wavelength center. Raw measurements remain
visible and apertures are not zeroed there. Redshifted source PAH remains
eligible. Point-source spectral LSF retained for every source; morphological
spectral broadening remains a documented limitation. QSO templates disabled.
General source-versus-background feature verification remains deferred.

Visit screening uses `Temp/PRISM_L3files_bad_obs_visit_ids.txt` (55 unique
visits) plus V01960012001, V02957003001, V08976002001, V07076023001: 59 total.
VID/V IDs are normalized and every date/slit for a matching visit is rejected.
The glow3 table in the snippet was not supplied or applied. Review/redshift
CLIs now apply this screening and accept --reject-visits. Direct fit APIs
leave sample-policy selection to callers.

Screening ledger audits 459 extraction CSVs, with file hashes and every
selection reason. 27 match visit exclusions; none is above original
trace_sig2 >20, leaving 64 selected sources. No non-flat cut. All 64 reran
successfully, with newly masked fits: 61 curved-aperture re-extractions and
3 documented original fixed-aperture fallbacks. Original inputs verified
unchanged. Provisional results: 58 galaxy / 6 stellar best-fitting families;
58 extended / 3 unresolved / 3 uncertain spatial guesses. These independent
diagnostics can disagree; template winners are not confirmed source types.
All 429 Bobcat templates retained.

In the output folder, screening_policy.json records reject-file SHA256 and
selection/mask settings; screening_ledger.json/CSV records all inputs;
selected_inputs.json and run_summary.json record selected sources/results.
run_assessment.py reproduces the batch; verify_run.py checked all 64 PNG/JSON
products, original hashes, masks in all model families, point LSF, spatial
mask provenance and Bobcat count. Seven standalone suites passed in
Temp/source_extraction_review/20261129_114224_meygaoxs; nine review tests passed
including contamination confined to excluded bins. Both CLI screening smoke
tests rejected V01960012001 before fitting (Temp/visit_screen_smoke).

Display update: galaxy best guesses now show in-range Balmer (3646 Å),
Lyman-limit (912 Å), and Lyα/IGM (1216 Å) break guides at fitted z. These
are expected landmarks, not detections. The current assessment is ordered
stars first, then galaxies by increasing z; source numbers retain significance
rank. refresh_display.py in the screened output regenerates PNGs from saved
spectral fits without changing fitting results, and updates table ordering.

Legibility follow-up: first/second-row legends increased to 11 pt; all
putative feature labels increased to 10 pt and made black. Emission-feature
labels alternate between two rows to avoid overlap. All 64 current PNGs
refreshed; the six stellar guesses precede 58 galaxies sorted by redshift.

Neptune correction (2026-11-29): user requested removal of all visit IDs
beginning 1249. visit_screening now applies V1249* prefix rejection with
Neptune reason. Nine of 459 inputs match; three review objects (ranks 11,
24, 52) removed, leaving 61 (58 galaxy / 3 stellar guesses). Total unique
visit-screened input count is 35, accounting for overlap with old exclusions.
Current policy/ledger/selection/report updated. Historical products and the
three excluded PNG/CSV/JSON sets are preserved in excluded_neptune/ under
the screened assessment folder. Original input extractions are unchanged.

Current glow screening (2026-11-29): reject CSV glow_score_med (FITS GLOAMED)
>10, plus all visits labeled confirmed_glow or weak_glow in
Temp/prism_vetted_glow3.txt. Both CLIs accept --glow-table; direct fit screening
also enforces the numerical score cut. All 459 inputs have finite median
scores; 35 exceed10 and 32 match the 23 vetted glow visits. With overlaps,
67 inputs fail artifact/visit screening. Six additional review objects removed
(ranks 15,18,30,40,46,49), leaving 55: 52 galaxy /3 stellar guesses. Current
report/ledger/policy updated; prior products archived in excluded_glow/.
Policy and per-object records include glow-table hash, matched rows/labels,
median score and reasons. SOURCE_CLASSIFICATION.md documents all filtering.
Verification checked both cuts, file hashes, all remaining products and
unchanged input hashes; targeted screening test passed. Existing fits retained.

Aligned-2D display trial: user requested a prototype on
2025-12-28_VID08060009001_s200a2_s000000002. Trial PNG is in
FS_source_assessment_sig20_screened/aligned_2d_trial/ (same basename).
plot_review optional aligned_2d=True adds a full-width background-subtracted
flux strip with native wavelength-bin edges and sharex with the 1D spectrum;
all valid slit rows and true extraction boundaries remain visible. A single
gentle asinh stretch across wavelength has headroom above the 99.8th flux
percentile, with numeric limits printed. Existing significance overview remains.
Only this trial was refreshed; spectral fits and current batch PNGs unchanged.
Redshift-axis logic now extends beyond any best galaxy z>8, with corresponding
Y autoscaling; this example spans0–10 and shows z9.095. No claim that the
break is Balmer or that the feature/redshift is confirmed. Await user feedback
before applying the aligned strip across the batch.

Custom background trial for VID08060009001/S200A2: user requested less
smoothing because high-SNR background structure near1µm leaks into target.
Re-extracted with PRISM spline scale0.05µm instead of0.5µm; defaults unchanged.
Outputs in FS_source_assessment_sig20_screened/background_smoothing_005_trial/:
four-panel *_source_extract.png and aligned *_source_extract_review.png, plus
fresh fits/CSV/JSON. Reproducible script try_less_background_smoothing.py is in
the parent output folder. All source families refitted; original products kept.
Geometry reran:26 background rows retained, initial intrinsic width0.53″
unchanged, center shifted only0.0032pixel. Flux changes near0.7–1.03µm reach
0.022µJy and1.14–1.4µm reach0.010µJy. Some1µm residuals persist: largest
galaxy residual1.01µm about24.8ERR. Best galaxy grid z remains9.09459;
shared χ²/bin32.43 (was31.87). Reduced smoothing is not full background-feature
validation or confirmation of this galaxy/redshift. Four-panel and aligned
review PNGs were visually inspected.

User stopped the batch workflow: they will rerun extraction themselves.
Background-row guard is implemented and22 extraction/review tests passed.
Do not continue the55-source batch or produce before/after comparisons.
The batch finished55 successes before the stop reached it; no further batch
verification or report migration was performed. The user will rerun themselves. Module defaults
now exclude whole background pixels within3 Gaussian sigma, retaining both
initial-trace and widest-PSF guards; CSV schema unchanged. The0.05µm smoothing
choice remains a source-specific trial, not a changed global default.

User authorized completing the sandbox run. The55-source batch had finished
before the stop; now fully verified, without repeating fits. Current report:
Temp/FS_source_assessment_sig20_guarded_background/ASSESSMENT.md. The previous
screened report now links here. All55 extraction and aligned-review PNGs
verified;53 curved and2 fresh guarded fixed fallbacks. Both whole-pixel
background guards and valid-column counts, masks, point LSF, screening hashes,
Bobcat429 and unchanged original459 inputs checked.52 galaxy/3 stellar family
suggestions;53 extended/2 uncertain spatial labels. No before/after report.
Source VID08060009001/S200A2 retains custom0.05µm smoothing and uses rows7–25;
all other objects retain0.5µm. source-specific trial and original files remain.

Display labels: tentative lines/breaks increased to13pt black serif; current
55 review PNGs refreshed with saved fits. No fits changed. Artifact in
2026-01-12_VID06368040001/S200A1: raw-SCI patches atcols381–382, rows14–15,
19–20,24–25 near4.99µm. Three nod offsets separated0.529″ match5-pixel
repetition, suggesting a detector-fixed defect/residual replicated by nod
combination. Specific hot-pixel/cosmic-ray origin cannot be proved from S2D.
Positive WHT, noDQ extension, outlier step COMPLETE. One copy lies in source
aperture and contributes the spurious-looking4.99µm spike. User only requested
explanation and label changes; no artifact mask or fit changes applied.

CAL investigation of4.99µm artifact: S200A1 CAL contains18 exposures.
Fixed cutoutpixel(382,16)zero-based /NRS1(1464,1075)one-based is bright
in all18 (22.3–26.2MJy/sr,21–28×local median). WCS maps it directly to
S2D spots col381.54, rows14.21/19.22/24.26 across the3nods. Detector-fixed
artifact confirmed; specific physical origin still unknown.11JUMP_DET-only,
7DQ0; noHOT/DO_NOT_USE. No masking or fit changes requested/applied.
Evidence: guarded output/cal_defect_diagnostic.json and trace_cal_defect.py.

Other-S2D audit complete: all2284 Temp/Prism files read successfully.
Nine S200A1 files show exact4.99µm rows14/19/24 pattern, original+8others.
Current55 sample:8candidate files,5source-aperture intersections (original+
4other sources). Four additional source candidates: VID01208050001/S200A2
4.252µm, VID03215001003/S200A2 4.220µm, VID08018002002/S200A1 4.991µm,
VID09263005004/S400A1 5.208µm. Off-source candidates in3other review files.
Visual montages checked; only original has CAL WCS proof, others candidates.
Report/records: Temp/s2d_detector_artifact_audit/REPORT.md. Broad screen271
files is unvetted, not a confirmed prevalence count. No masking/fit changes.

Nod-artifact tool implemented/integrated: fixed_slit/nod_artifacts.py and
scripts/find_nod_artifacts.py (read-only JSON diagnostic CLI). Compact
high-significance repeated spots atHDRTAB nod spacing, similar peak amplitudes,
masked with1pixel padding before trace/background/extraction. In-memoryNaN/
DO_NOT_USE only; no original FITS edits. Partial aperture columns become
missing flux. *_nod_artifacts.json and review JSON preserve settings/footprints.
Pink outlines on extraction and both review2D panels. Isolated source lines
are preserved in regression checks; false matches/weak missed defects remain
possible and require human review.

Completed55 re-extractions,54 fresh reviews in
Temp/FS_source_assessment_sig20_nod_masked/ASSESSMENT.md. VID03215001003/S200A2
corrected significance19.24 now below20, linked extraction-only in summary.
Masks in8files,5source-aperture intersections including below-cut object.
Examples Jan12 VID06368040001/A1 and Dec28 VID08060009001/A2 have new4panel
and aligned review PNGs; respective suggested galaxy z3.797 and3.393.
Same screening,3σ background guard and0.05µm source-specific smoothing.
39 regression tests passed; all54 review/55 extraction PNGs, sidecars, missing
bins, masks/guards/templateprovenance/screen hashes/original input andS2D hashes
verified.51galaxy/3stellar guesses,52extended/2uncertain. Previous report links
now point to the current report. No before/after changes report.

2026-11-30 extraction-display update: added a short background-subtracted2D
flux strip immediately above lower-left1D spectrum, sharing its exact native
column axis with wavelength ticks. Same gentle asinh as review, valid slit
rows, actual dashed aperture edges and pink nod-artifact outlines. Current55
source extraction PNGs refreshed; all readable, original extracted CSV hashes
unchanged. Both recent examples visually inspected. No extraction/fits rerun.
Code _save_extraction_plot; output refresh_extraction_strips.py reproduces it.

2026-11-30: corrected the two width-limited spatial labels (ranks6,33) from
Uncertain to Extended. Width-grid boundary is now distinct from centroid
boundary. Strong rejection of point model supports Extended even when actual
size lies beyond fitted range; PNG width annotation is ≥1.00″(grid limit),
with a separate size-exceeds-range note. Centroid-limited/unsupported cases
can still be Uncertain. Updated saved morphology/review JSON, both review PNGs,
summary records and table; extraction CSV hashes unchanged and fits not rerun.
22 extraction/review tests passed. Added Extract links next to source review
links in current nod-masked ASSESSMENT.md; all55 extraction links verified.

2026-11-30 guide/feature follow-up: thick dark-blue dashed emission guides,
white outlines in2D. All54 current review PNGs refreshed from saved fits.
Four-feature evaluation documented in Temp/nod_artifact_followup/REPORT.md
and expanded_feature_diagnostics.png: Dec2023 VID01214005001/A2 4.2248µm
three spots27/32/37 at9–12ERR; Apr2026 VID08018003001/A2 5.1095µm spots
26/31/36 (~4.5ERR) and4.2161µm27/32/37 (3.7/2.5/5.8ERR spectral excess).
Conservative12/20ERR detector cuts miss these lower-SNR replicas. No thresholds,
masks or fits changed. Feb2024 VID01176311001/A2 5.0052µm remains unresolved:
4-point dither, blended spatial feature, compactness18.4ERR below20 and no
separated pair; spectral FWHM0.0092µm vs assumed0.0146µm makes instrumental
origin suspicious but requiresCAL to establish. Do not call it confirmed real
or confirmed hot-pixel artifact. Next modest option: joint3-copy significance,
separate consideration for blended4-point dithers. User has not requested
implementing those detector changes in this turn.

2026-11-30 user explicitly deferred using CAL exposures for extraction.
Keep the idea for later: CAL preserves individual-exposure DQ, detector
coordinates, dither mapping and temporal information that S2D combination
loses. Do not implement CAL-based extraction now. Current work remains S2D-only;
user requested a proposal for joint scoring of weaker nod-repeated artifacts.
