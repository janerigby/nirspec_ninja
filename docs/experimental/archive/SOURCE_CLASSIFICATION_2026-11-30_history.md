# Fixed-slit source classification

**Local Bobcat integration authorized and implemented, 2026-11-26.** The large
library-download plan remains halted. Scope remains PRISM spectra and
human-reviewed PNGs, with no photometry, no QSO fits, and point-source LSF by
default. See `REDSHIFT_CONTEXT.md` for the restart handoff.

Distinguish Galactic stars/cool dwarfs from galaxies before interpreting a
galaxy-template redshift. The original redshift scanner still fits **galaxies
only**. The new review-sheet tool compares spectral families for human review;
the original flow below is conceptual, not an automatic classification pipeline.

```mermaid
flowchart TD
    A[Usable extracted source] --> B{Resolved along the slit?}
    B -->|Securely extended| C[Fit galaxy spectra]
    B -->|Point compatible or uncertain| D[Compare star, cool dwarf, and galaxy spectra]
    D --> E{Which family is supported?}
    E -->|Star or cool dwarf| F[Report Galactic candidate and template match]
    E -->|Galaxy| C
    E -->|Ambiguous or poor fits| G[Keep unclassified; inspect]
    C --> H[Report galaxy redshift alternatives and uncertainty]
```

A compact galaxy can be unresolved. Secure intrinsic extension excludes an
isolated stellar photosphere, but blends, artifacts and PSF mismatch must be
checked before applying that exclusion. Along-slit extension does not determine
illumination across the slit or select the spectral LSF.

## Available templates: local audit, 2026-11-26

Grizli's local `data/templates/stars/` contains eight empirical spectra:
M6.5, M8, L1, L3.5, L6, T2, T6, T7.5. Their numerical arrays extend to
5.48942 microns, but array endpoints alone do not establish measured coverage
or realistic molecular features; provenance and any extensions need review.

`bt-settl_t400-3500_z0.0.fits` actually contains **213 spectra, 400–7000 K**,
with log(g) spanning 3–5.5 (not a complete rectangular grid), at solar
metallicity. Wavelengths run from 100 to 51189 Angstrom. This is useful for a
first cool-star/brown-dwarf comparison, but does not cover the complete PRISM
red end to 5.3 microns, hot stars, or broad metallicity/giant diversity. The
grizli default Phoenix loader requests a different, absent FITS file and may
download it: explicitly select the audited local file and parameter grid.

Neither library is currently used by our redshift scanner. Adequate general
stellar classification needs a broader atmosphere library (temperature,
gravity, metallicity and extinction); robust dwarf classification needs a
denser validated cool-atmosphere grid and empirical standards, including Y
dwarfs. Fit only common verified wavelength coverage for family comparisons;
never zero-fill the uncovered red end and count it as a prediction. Cool
spectral type/temperature alone does not establish substellar mass.

## Implemented spatial diagnostic

Successful `extract_source_s2d` calls now write an additional
`*_source_extract_morphology.json` and include `source_morphology` in the batch
report. Existing CSV headers, columns, fluxes, background and aperture
calculations are unchanged. Rerun extraction into a separate review directory
to assess existing S2Ds without replacing previous extraction products.

`source_morphology.measure_source_extent` compares the supplied wavelength
dependent PSF FWHMs with a constant intrinsic Gaussian width added in
quadrature. It integrates Gaussian profiles over spatial pixels, profiles a
shared centroid within one row of the detected center, and fits a nonnegative
amplitude independently in each wavelength column. The background is fixed
to the extraction's existing subtraction. All usable rows participate, with
at least five columns having PSF coverage and samples on both sides of the
trace. Unsupported PSF configurations return an unavailable diagnostic.

Defaults: 0.1 arcsec/row (the existing detector convention), intrinsic FWHM
0–1 arcsec in 0.01 arcsec steps, and delta chi-square >=9 for
`extended_candidate`. Smaller improvements give `point_source_compatible`;
missing coverage or a best fit at a search boundary gives `inconclusive`.
Point compatibility does not establish a star or a useful upper limit: inspect
the recorded width interval and whether it reaches the width limit. The full
profile, centroid, used pixels/columns, interval and assumptions are saved.
The interval is a threshold region of the profile, not a calibrated confidence
interval. Limits and threshold are configurable in the diagnostic API.

This is a **provisional test**, not a calibrated stellar veto. The reference
contains FWHMs only, not empirical PSF shapes or their uncertainties; Gaussian
wings, rectification, wavelength-dependent centroids, blends, background
systematics and correlated noise can imitate extension. Validate on known
point sources and injections before making the flowchart's hard exclusion.

## Recommended fitting approach

Keep grizli as the initial template source and reuse our NIRSpec spectral
response. Compare individual stellar/cool-dwarf spectra near zero redshift
against galaxy templates scanned over redshift, on the same measured bins and
with the same noise/calibration treatment. Do not fit arbitrary mixtures of
stellar types to represent one star. Galaxy mixtures have more flexibility,
so minimum chi-square alone is not a calibrated family probability; report
ambiguity and validate the comparison before assigning probabilities.

Eazy is an alternative template/IGM source and becomes especially relevant if
broadband photometry is added. Switching packages alone does not provide a
NIRSpec spatial test or calibrate source-family/redshift probabilities. First
establish morphology and template coverage, then compare spectral families,
then improve galaxy redshift uncertainty conditional on the galaxy hypothesis.

## Human review PNGs (implemented)

Run `scripts/review_source_spectra.py` on an extraction CSV or directory, with
`--output` set to a separate review directory and `--s2d-root` pointing to the
matching S2D files. Relative input directories are retained; duplicate S2D
basenames are rejected rather than guessed. Missing or mismatched S2Ds leave
explicit unavailable spatial panels while retaining the spectral review.
If a saved morphology sidecar is present, its width scan is shown instead of
the unavailable spatial profile, labeled as not refitted in this run. The trace
image still requires S2D access; the original extraction PNG can be reviewed
separately. An unreadable S2D does not prevent saving the spectral diagnostics.

Each `*_review.png` shows the background-subtracted S2D/ERR and aperture;
mean spatial profile with PSF-only and broadened predictions; measured spectrum
with galaxy, individual stellar and cool-dwarf suggestions; residuals;
and galaxy redshift fit scores. The S2D panel is grayscale, brighter signal black. Colored stripes mark unsupported bins.
CSV model arrays and JSON template provenance/fit scans accompany the PNG.
No source class is assigned, and no previous extraction products are edited.

The current local libraries include all 429 spectra from the user-supplied
Bobcat 2018 archive, alongside the previous BT-Settl/empirical alternatives.
No new Sonora library is downloaded. The compact cache is built automatically
from `~/AI_experiments/References_and_Tools/spectra.tar`; override paths with
`--bobcat-archive` and `--bobcat-cache`. See `BOBCAT_2018_ASSESSMENT.md` for the
R=4000 cache accuracy check and provenance. Bobcat is cloud-free and solar
metallicity; a poor fit cannot exclude an unusual or cloudy brown dwarf.
Quasar templates are disabled at the user's request because of their limited
wavelength coverage. Stars/cool dwarfs are fitted individually at z=0. BT-Settl
<=2500 K and empirical late-M/L/T spectra share the cool-dwarf review group;
this is not a mass label. Atmospheres are solar-metallicity; extinction and
stellar velocity are not fitted.

Scores are chi-square per fitted bin, not reduced chi-square, likelihoods or
class probabilities. Template coverage can vary; absent continuum
coverage is excluded using the LSF response support, never zero-filled as data.
The suggested fit minimizes chi-square/N among fits covering at least half
of usable bins (`--minimum-coverage`, default 0.5), with at least 20 bins.
This provisional display requirement prevents tiny spectral patches dominating
the suggestion; it also omits short-coverage templates such as the carbon star
for broad spectra. Relax it to inspect those alternatives. Scores across
families/redshifts with different bins and template flexibility are not directly
comparable. The PNG also reports scores on the intersection of all suggestions'
covered bins, without refitting. The point-source spectral LSF is the default for these discrete detections.
Uniform illumination is available only when explicitly requested; along-slit
extension alone does not imply a slit-filling source. No posterior or automated classification
is implied by the selected suggestions.

Example (run from the checkout in the JWST environment):

```sh
python scripts/review_source_spectra.py ~/AI_experiments/Temp/FS_sources \
  --s2d-root ~/AI_experiments/Temp \
  --output ~/AI_experiments/Temp/FS_source_reviews
```

PRISM eligibility requires trace_sig2 >10. The non-flat cut is now disabled
by default; an explicit --max-nonflat value can restore it.
Default redshift grid is z=0–12, dlog(1+z)=0.002. Coarser steps can accelerate
an initial visual review, but can miss narrow redshift minima. Independent ERR
and Gaussian LSF/PSF assumptions remain provisional. NumPy compatibility is
scoped to serial grizli loading; installed grizli/NumPy files are unchanged.

## Brown-dwarf library investigation: paused

The local `References_and_Tools/BD-Finder` checkout has photometric fitting
code, raw-spectrum readers/download links, and seven HDF5 photometry grids in
55 filters. It does not contain the underlying spectral libraries. Its code
declares full-PRISM coverage for Elf Owl, Diamondback and Bobcat, but actual raw
files have not been audited. The photometry grids cannot substitute for spectra.

The user rejected downloading tens of GB of atmosphere archives. A suggested
30–50-spectrum subset also requires those archive downloads, so that plan is
halted. No new libraries were downloaded or integrated. On restart, consider
only a genuinely small, directly accessible set suited to PRISM; exhaustive
parameter grids and future higher-resolution support are outside this scope.

## Spatial review feedback and proposed aperture change

The model lines in the spatial panel now evaluate the analytic pixel-integrated
Gaussian at 20 display samples per detector row. Amplitudes are still fitted
on actual detector rows; measured points/errors and fit scores are unchanged.
This removes the artificial triangular PSF-only curve caused by joining widely
spaced row-center model values. Both PSF-only and broadened models retain their
wavelength-dependent widths, source-spectrum amplitudes and spatial weights.
The redshift panel displays z=0–8; fitting grids/provenance are unchanged.

The spatial extent fit already uses PSF(lambda), but the **current extraction
aperture is fixed in rows across wavelength**. A proposed next experiment is
an aperture with half-width proportional to
`sqrt(intrinsic_FWHM^2 + PSF_FWHM(lambda)^2)`, scaled to the existing requested
Gaussian enclosed fraction (84% by default). This gives widening, generally
curved boundaries; a trapezoid is a useful approximation, not an exact PSF law.
Use fractional-pixel overlaps per column, account for clipping/DQ, and retain
the existing background method with source exclusion wide enough to avoid
contaminating its rows. Validate the shape/flux/error behavior in separate trial
products before replacing the established extraction.

The supplied effective PRISM reference is about 0.160 arcsec at 0.65 microns
and 0.225 arcsec at 5.3 microns. Use that empirical rectified-data width rather
than scaling the native-row FWHM purely as lambda/D. Intrinsically broad sources
will have smaller fractional width changes than PSF-dominated sources.
Wavelength-dependent extraction is now implemented as `aperture_mode='psf'`
in `extract_source_s2d` and `wrap_extract_sources`. The legacy fixed mode stays
the default for backward compatibility; the ten-source test explicitly uses
PSF mode and separate output products. It selects the Gaussian intrinsic width
and centroid using the original background, then recomputes the same background
estimator/smoothing after excluding the widest curved-aperture footprint.
There is no iterative background optimization. Fractional pixel weights, ERR
and background measurement variance, DQ/incomplete-column rejection and model
aperture fractions use the per-column geometry. Unsupported PSF wavelengths
are excluded. Unusable/boundary fits are skipped rather than extrapolated;
the width search can extend to 2 arcsec for a source reaching the old 1 arcsec
limit. Existing CSV format is retained; aperture_lo/hi denote the envelope.
Per-column boundaries and fit assumptions are saved in *_aperture.json.

Upper-right panels now include a stellarity **test statistic**,
`Δχ²(point) = χ²(PSF only) - χ²(best broadened profile)`, plus intrinsic FWHM.
Smaller values indicate more PSF-like morphology. This is not CLASS_STAR, a
stellar probability or a calibrated significance; PSF mismatch and correlated
pixels can produce large values even for point sources. A compact galaxy can
also be point-like. Known point sources/injections are needed for calibration.

Updated ten-source review and measured-flux comparison:
`Temp/FS_source_reviews_curved_aperture/TOP_TEN.md`.


## Science aperture and review selection update

Non-flatness is now descriptive only: bright sources may bias this metric.
Review/redshift APIs default to max_nonflat=None, and both CLIs disable that
cut by default; --max-nonflat 6 explicitly restores the old behavior. Significance
screening remains trace_sig2 >10. The reranked ten-source review is in
Temp/FS_source_reviews_no_nonflat/TOP_TEN.md; prior report links point there.
See TARGETING_METADATA.md for the aperture-keyword audit: EXP_TYPE/OPMODE and
SRCTYPE were overridden by reduction, whereas PPS_APER/APERNAME describe the
MSA/IFU science apertures, with FXD_SLIT=NONE throughout the supplied S2Ds.

## Spectral LSF limitation: retained for now

All current spectral fits use the empirical **point-source PRISM LSF**, even
for sources whose along-slit traces are extended. PSF(lambda)-dependent spatial
extraction does not incorporate morphological broadening into the spectral
model. Across-slit illumination can broaden or shift spectral features and
change model residuals and inferred redshift precision; along-slit width does
not uniquely determine that illumination. Do not treat the current fit scores,
line widths or redshift intervals as calibrated under extended illumination.
User requested documenting this limitation and leaving the LSF unchanged for
now. No intermediate/uniform illumination work is planned in this stage.

Bottom-right review panels now retain only common-bin family fit scores and
the wavelength/size of the largest galaxy residual, plus a spatial search-limit
warning when applicable. General model assumptions are documented here rather
than repeated on every PNG.

## Initial assessment batch (2026-11-29)

User requested a provisional best guess on every chart and an assessment of
all trace_sig2 >20 sources. Feature-origin verification (source versus local
background) is explicitly **deferred**, not solved by a successful template fit.

Each chart now reports morphology and its best available model. Morphology uses
the existing Δχ²(point)>=9 heuristic for Extended, otherwise Unresolved; missing
or boundary spatial fits are Uncertain. This is an along-slit spatial test with
unvalidated PSF/covariance assumptions, not a calibrated stellar classifier.
The model with the lowest mean squared standardized residual on identical
covered bins across the family-best suggestions is selected (at least 20
shared bins required). Galaxy models are nonnegative template mixtures, labeled
as such with their candidate redshift; stellar/dwarf suggestions identify the
individual template. Scores are not class probabilities and do not adjust for
model flexibility. A best available model can still be a poor explanation.

Assessments are saved in review JSON under `assessment`, including
`provisional=true` and `feature_origin_checked=false`. Existing extraction CSV
formats and measured-flux choices are unchanged. The full batch uses curved
apertures when the spatial fit is usable, with explicitly recorded fixed-aperture
fallbacks where it is not. Spectral LSF remains point-source, QSO models remain
disabled, and the non-flat cut remains disabled. Bottom-left display stays z<=8.
Batch selection is by original measured trace_sig2 >20; all 64 selected inputs
are PRISM. Each slit trace is one entry, not necessarily an independent object.

Outputs and ranked index: `Temp/FS_source_assessment_sig20/ASSESSMENT.md`.
The saved `run_assessment.py`, `selected_inputs.json` and `run_summary.json`
record the run, including reused spectral fits and aperture fallback reasons.

## Review display update (2026-11-29)

The PNG header now includes XPOSURE in seconds, taken from the matched S2D SCI
header (primary-header XPOSURE is a fallback). It is not substituted with
EFFEXPTM. Exposure time is also stored in the review JSON. Measured spectra
are thicker black lines above thinner colored model curves.

Blue dotted guides and labels mark expected prominent galaxy emission-line
positions at the galaxy model's best-fit redshift, including the nominal PAH
3.3 micron band. Guides are not detected-line or source-origin claims. Close
features share a grouped label to avoid overlap; individual positions remain
marked. Rest-frame wavelengths and the selected guide list are in
source_review.GALAXY_LINE_GUIDES.

The bottom-left score panel retains its z=0–8 range and symlog transform but
now has five explicit, numeric Y ticks evenly spaced in displayed coordinates,
with horizontal guides. This avoids single-tick panels on narrow score ranges.
Existing fitted spectra, redshift scans and assessments are unchanged by these
display edits. The 64-source batch PNGs are refreshed in place.

## Sky masks and visit screening (2026-11-29)

User-approved observed-frame exclusions: **1.03–1.14 microns** (sky He I
1.0833) and **3.15–3.45 microns** (sky PAH 3.3). Spectral fitting excludes
any native bin overlapping these closed intervals; native bin edges and gaps
are retained. These cuts apply at observed wavelengths, not rest wavelengths:
redshifted source PAH, e.g. near 4.6 microns, remains eligible. Measured flux
is still displayed, with excluded bands shaded gray. Galaxy, stellar and dwarf
comparisons all use the same masks. Spatial width fits and their displayed
profiles exclude the corresponding columns by wavelength center; the raw S2D
image remains visible. Aperture sums are not zeroed in these intervals.
New masks are recorded in fit/spatial JSON. Background estimator/smoothing and
original data are unchanged; geometry derived from masked spatial fits can
change re-extracted fluxes in the separate new run.

`visit_screening.py` normalizes VIDxxxxxxxxxxx and Vxxxxxxxxxxx to V IDs.
The supplied PRISM_L3files_bad_obs_visit_ids.txt contributes 55 unique visits;
user additions V01960012001 (bright GMC), V02957003001/V08976002001 (failed
visits), V07076023001 (obviously bad data; solar weather suspected) bring the
union to 59. Rejection applies to every date/slit of a matched visit, as in the
user's snippet. The referenced glow3 table is not a further selection criterion
in that snippet and was not supplied/applied here. The reject file is read-only.
Review and redshift CLIs accept --reject-visits, defaulting to the supplied Temp
file, and record the policy/file SHA-256. Direct fitting APIs operate on the
supplied spectrum; callers doing sample selection must apply visit screening.

The screened rerun audits all 459 extracted CSVs: 27 match the visit exclusions.
None of those 27 has trace_sig2 >20, so the 64-source fitting sample is unchanged.
Outputs: Temp/FS_source_assessment_sig20_screened/. screening_policy.json,
screening_ledger.json/CSV, selected_inputs.json and run_summary.json record
selection rules, file hashes, kept/rejected files and reasons. No non-flat cut.
All retained spectra are refitted; old unmasked fits are not reused.

The assessment Markdown table is reduced to short linked visit/slit identifiers,
trace significance, spatial guess, short best-model label and galaxy-fit z.
Full dates, filenames and template parameters remain in the PNGs/ledger/JSON.

The screened run completed all 64 sources successfully. Provisional family
winners: 58 galaxy, 6 stellar; spatial guesses: 58 extended, 3 unresolved,
3 uncertain. There are 61 curved extractions and 3 recorded fixed fallbacks.
Verification checked every PNG/JSON, spectral and spatial masks, point LSF,
Bobcat count, reject-file hash and unchanged original input hashes.

## Break guides and report ordering (2026-11-29)

For galaxy best guesses, orange dashed spectrum guides mark the expected
Balmer break (3646 Å), Lyman limit (912 Å), and Lyα/IGM break (1216 Å),
redshifted to the galaxy fit. Only landmarks in the plotted wavelength range
are shown. They mark expected positions, not detected breaks or confirmed
redshifts. The compact assessment groups stellar guesses first, then galaxy
guesses by increasing fitted redshift; linked numbers retain significance rank.

Spatial/spectrum legends use 11-point text; putative spectral-feature labels
use 10-point black text. Guide colors still distinguish emission lines from
breaks. These are display-only changes; fitted values are unchanged.

## Neptune exclusion (2026-11-29)

User identified visit IDs beginning 1249 as Neptune targets. The screening
policy now rejects normalized V1249* IDs across all dates/slits, with that
reason and matched prefix in provenance. Nine input extractions match;
three previously reviewed sources (significance ranks 11, 24, 52) are removed.
Current assessment has 61 sources (58 galaxy, 3 stellar guesses). Total
visit-screened inputs is now 35; one Neptune input already matched the file
reject list. Previous reports/results and excluded PNGs are preserved under
FS_source_assessment_sig20_screened/excluded_neptune/. Original source data
and user selection files are unchanged.

## Glow filtering (2026-11-29; current policy)

Reject extraction median glow score **>10**, using `glow_score_med` in the
CSV metadata (propagated FITS keyword `GLOAMED`). Exactly 10 is retained.
Missing/nonfinite scores are recorded as unavailable, not silently treated as
zero; all 459 current inputs have finite scores. This numerical cut also
applies in direct spectral-fitting screening.

Additionally read `Temp/prism_vetted_glow3.txt`, select rows whose
`human_judgement` is `confirmed_glow` or `weak_glow`, and reject every
extraction from their visits across dates/slits. Visit IDs come from VID/V
paths or the first 11 digits after `jw` in rate filenames. Other judgement
labels do not trigger rejection. Both review/redshift CLIs accept
`--glow-table`; the default is this supplied file. This supersedes the earlier
note that the glow table was not supplied/applied. The user's snippet defined
hasglow but did not filter rows with it; the implementation uses the requested
two labels explicitly.

The table supplies 23 affected visits, matching 32 input extractions;
35 extractions have median score >10. Cuts overlap each other and existing
visit/Neptune exclusions: 67 inputs now fail at least one of these artifact/
visit screens. With the original trace_sig2 >20 requirement, six more review
objects (ranks 15,18,30,40,46,49) are removed, leaving 55 (52 galaxy / 3
stellar guesses). The policy stores both screening-file SHA256 hashes;
per-object ledger/JSON records score availability/value, matched glow rows,
judgements and all screening reasons. Pre-glow report/ledger and excluded
review products are archived under `excluded_glow/`. No refitting was needed;
original source CSVs and user selections remain unchanged.

## Source wings in background rows (2026-11-29)

The prior background mask used all whole rows outside the 84%-enclosed source
aperture (the widest aperture for PSF mode). That aperture is optimized for
source S/N and is too small to define source-free background. An audit of all
55 currently retained sources found nearby background rows in every case;
background_row_audit.json records rows and a Gaussian, uniform-weight leakage
estimate. Estimated aperture-flux subtraction bias ranges across the sample;
median maximum-over-wavelength estimate2.3%, largest13.1%. These are model
estimates, not measured/calibrated contamination fractions.

The extractor now excludes whole background pixels within three Gaussian
sigma of the trace, separately from the unchanged84% extraction target.
Initial subtraction uses the detected trace's3σ guard. PSF mode also requires
pixels outside3σ of the widest intrinsic-plus-PSF profile over wavelength,
retaining the initial guard as well so subtraction/refitting cannot shrink
that exclusion. A single set of background rows is used across wavelength.
If fewer than two background rows remain, extraction is unavailable rather
than silently using close rows. Each output has a *_background.json sidecar
with initial/final guard radii/centers, rows and smoothing scale; PSF aperture
JSON also records the guard. CSV schemas are unchanged. Statistical background
variance is recomputed for the new row weights/counts. No new background model.

Three sigma encloses99.73% for an ideal Gaussian; this is a practical exclusion,
not a guarantee for diffraction wings, galaxy outskirts, neighboring sources,
or spatial background gradients. The model still assumes Gaussian spatial
profiles. Full feature-origin validation and morphological spectral broadening
remain unresolved.

VID08060009001/S200A2 trial uses19 rows (7–25) instead of26, preserving the
custom0.05µm smoothing. The fit's best galaxy grid minimum shifts from9.095
 to3.393, indicating sensitivity rather than a secure redshift. Tests of
source recovery, error propagation, masking and review passed (22 tests).
A fresh55-source extraction/refit runs in
Temp/FS_source_assessment_sig20_guarded_background/; other sources retain0.5µm
smoothing. All reviews have the aligned2D strip. Old screened outputs remain
available for comparison; rejected inputs are not reintroduced.

The guarded-background sandbox run is complete:55/55 sources successfully
re-extracted and refitted, with53 curved and2 fresh fixed-aperture fallbacks.
Current report: Temp/FS_source_assessment_sig20_guarded_background/ASSESSMENT.md.
It contains only current results (no before/after comparison), grouping stellar
guesses then galaxies by z. All55 four-panel extraction PNGs and aligned
review PNGs are readable. Verification checked initial/final whole-pixel3σ
background guards, at least two background pixels in valid columns, all
sidecars, fit masks/point LSF/Bobcat429, screening-file hashes and unchanged
original459 source inputs. Current provisional families:52 galaxy,3 stellar;
spatial guesses53 extended,2 uncertain. These remain human-review suggestions.

## Review labels and detector-artifact example (2026-11-29)

Tentative emission-line and break labels now use13-point black serif text.
Current55 review PNGs are refreshed from saved fits; no extraction or fit
values changed for this display update.

VID06368040001/S200A1 shows repeated compact bright patches at columns381–382
(about4.99µm), spatial rows14–15,19–20,24–25. They occur in raw S2D SCI,
not just the background-subtracted display. The first copy lies in the source
aperture and produces the strong4.99µm spike. The three nod offsets in HDRTAB
are separated by0.529″, consistent with the5-pixel repetition. This strongly
suggests a detector-fixed residual (e.g. hot pixel) replicated by nod combination;
the S2D alone cannot establish the specific cause. WHT is positive at these
pixels, S_OUTLIR says COMPLETE, and this S2D has no DQ extension. Current
SCI/ERR/WHT validity masks therefore retain the patches. No new masking or
classification change was requested/applied for this investigation.

The supplied S200A1 MultiExposure CAL file now confirms a detector-fixed
artifact: all18 calibrated exposures have a bright pixel at zero-based cutout
(x,y)=(382,16), NRS1 detector1-based(1464,1075). Its SCI is22.3–26.2MJy/sr,
about21–28times a surrounding5×5 median. WCS maps this exact pixel to
S2D column381.54 and rows14.21,19.22,24.26 for nods2,1,3, respectively,
matching the repeated4.99µm spots. Eleven exposures markJUMP_DET only;
seven haveDQ0; none marksHOT orDO_NOT_USE. This establishes detector-fixed
origin but not whether the physical cause is dark-current/hot-pixel behavior,
persistence or a calibration defect. No masking/data/fit changes applied.
cal_defect_diagnostic.json in the guarded output records all18 measurements,
DQ flags, mapped coordinates and CAL checksum; trace_cal_defect.py reproduces it.

## Other S2Ds: repeated compact-spike audit (2026-11-29)

Scanned all2284 S2Ds in Temp/Prism, with no read failures. Nine S200A1 files
(including the original) have the same4.99µm three-spot pattern at rows14,19,24;
montages were visually checked. Eight current55-source files have similar
repeated-spike candidates; five intersect a source extraction aperture,
including the original. Thus four additional current source spectra have
candidate contamination. Only VID06368040001 has CAL-confirmed fixed-pixel
provenance; others are S2D pattern matches, not individually CAL-confirmed.

Audit/report/montages: Temp/s2d_detector_artifact_audit/REPORT.md.
scan_results.json records every file; matching_499_pattern.json and
current_sample_candidates.json record selected cases, aperture/background
intersections and pixel coordinates. The broader screen flags271 files,111
with≥3copies, but these are unvetted candidates, not a calibrated defect rate.
Report documents thresholds, approximate nod-spacing matching and limitations.
No spectrum masks, source selections or fit values were changed.

## Nod-pattern artifact masking (2026-11-29)

`fixed_slit/nod_artifacts.py` is a small exploratory detector-pattern tool.
`python scripts/find_nod_artifacts.py <S2D-or-folder> --output <report.json>`
reports proposed masks without editing FITS. Source extraction invokes it by
default before trace fitting, background selection and aperture sums. Spatial
review invokes the same mask, so both2D panels and spatial fits exclude it.

Require compact positive excess against9-column spectral and7-row spatial
medians, peak≥20ERR and connected footprint≥12ERR, height≤3rows/width≤4columns.
At least two similar spots must align within1column, differ by nod separation
from HDRTAB YOFFSET (approx0.105″/row, tolerance1.2rows), and differ in peak
excess by at most a factor4. No nod metadata means unassessed, not a blanket
mask. Each matched footprint is expanded by1pixel to cover resampling wings.

Pixels becomeNaN and DO_NOT_USE in memory only; original S2Ds are never edited.
Masked source-aperture columns remain missing, rather than partial sums or
interpolated flux; background counts/variance use surviving pixels. CSV schemas
are preserved. A *_nod_artifacts.json sidecar records settings, groups,
coordinates, footprint bounds and masked columns/pixel count; review JSON
records the same diagnostic. This heuristic can miss weaker defects or falsely
match compact astrophysical knots; it is not a calibrated artifact classifier.

Regression checks cover repeated compact defects, preservation of isolated
source lines and extended emission, absent nod metadata, missing extraction
bins and byte-identical input FITS. Latest products are in
Temp/FS_source_assessment_sig20_nod_masked/. The two recent examples run first,
then the other53 retained sources; same visit/glow exclusions, source-specific
0.05µm smoothing and3σ background guard. No before/after comparison report.

The nod-masked batch completed55 extractions and54 redshift/source-family
reviews. VID03215001003/S200A2 now has trace_sig2=19.24 and is listed below
cut, with its extraction PNG linked; it was not a technical failure. Masking
was applied in8files, with source-aperture intersections in5(including that
below-cut object). Pink outlines show the full masked footprints in extraction
and review2D panels. All54 fitting products,55 extraction PNGs, mask sidecars,
missing aperture bins, screening/mask/background rules, original source hashes
and S2D hashes verified. Regression run passed39 tests (includes repeated
helper-suite discovery). Current report: Temp/FS_source_assessment_sig20_nod_masked/ASSESSMENT.md.
Provisional family winners51 galaxy/3stellar; morphology52extended/2uncertain.
No before/after report. Originals and previous products retained.

## Aligned extraction strip (2026-11-30)

Source extraction PNGs now include a short background-subtracted flux2D strip
immediately above the lower-left1D spectrum. They share the same native-column
axis and wavelength-labelled ticks, so PRISM's nonlinear sampling is retained
without resampling. The strip uses the review's gentle asinh prescription,
black for brighter, blank invalid pixels, dashed true aperture boundaries and
pink nod-artifact outlines. Nearby background rows remain visible. All55
current extraction PNGs refreshed and checked; spectrum CSV hashes unchanged.
No extraction, background subtraction or template fitting was rerun for this
pure display update. Reproducer: refresh_extraction_strips.py in the nod-masked
assessment output folder. Future source extractions include this strip.

## Extent versus size-limit treatment (2026-11-30)

A spatial width pegged at the upper grid edge no longer makes the
point-versus-extended assessment inconclusive by itself. When the point-source
model is rejected by the existing Δχ² threshold and the centroid is not at
its search limit, the source is Extended. The PNG separately labels the
intrinsic width as a grid-limit lower bound and says the size exceeds the
fitted range. Centroid-limit fits, unavailable diagnostics and weak point-model
rejection at a boundary remain Uncertain. New morphology records distinguish
width_hits_boundary and centroid_hits_boundary while retaining fit_hits_boundary
for compatibility. This changes interpretation/labels, not extraction geometry.

The two affected current objects (ranks6 and33) are now Extended; their review
PNGs, morphology sidecars and assessment records were updated from saved fits.
Spectral CSVs, redshift fits and fixed-aperture fallback geometry are unchanged.
Twenty-two extraction/review tests passed. Assessment rows now include an
Extract link beside the review-PNG identifier, retaining the compact five-column
table; below-cut objects already link directly to their extraction PNG.

## Guide contrast and missed weak nod patterns (2026-11-30)

Emission guides are now1.5pt dark-blue dashed/high-opacity; aligned2D guides
also have white outlines. All54 review PNGs refreshed; saved fits unchanged.
Evaluation: Temp/nod_artifact_followup/REPORT.md and diagnostic figure.
December VID01214005001/S200A2 has4.2248µm spots at rows27,32,37 (9–12ERR).
April VID08018003001/S200A2 has5.1095µm spots26,31,36 (~4.5ERR each) and
4.2161µm spots27,32,37 (weaker, middle~2.5ERR). These match nod spacing but
miss the conservative20ERR peak/12ERR footprint cuts. Lower-significance joint
pattern scoring is needed; thresholds/masks were not changed here.
February VID01176311001/S200A2 5.0052µm feature is four-point-dither/blended,
not a separated triple. Spectral width~0.0092µm vs adopted pointLSF~0.0146µm
makes it suspicious, but S2D alone does not establish detector origin. Its
compactness statistic18.4ERR fails20ERR, and no second separated compact peak
passes. Corresponding CAL exposures are needed to distinguish overlapping
bad-pixel replicas from real compact source emission. Do not claim a secure
emission-line origin or fixed-pixel confirmation from this evaluation.

Deferred by user (2026-11-30): use CAL exposures as additional inputs for
extraction/artifact rejection. They retain per-exposure DQ, detector coordinates,
dither mapping and time dependence unavailable after S2D combination. This is
future work; current extraction remains S2D-only.
