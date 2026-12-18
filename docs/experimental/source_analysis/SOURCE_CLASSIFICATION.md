# Experimental PRISM source assessment

Organization update (2026-12-09): this dated record moved here from its former location. Read [CONTEXT.md](CONTEXT.md) for current state; root paths and older sample totals below may be historical.

These tools help a human identify interesting serendipitous sources in JWST
NIRSpec fixed-slit PRISM spectra. They are under development, not a production
classification engine. Classifications, sizes and redshifts are provisional.

**Known extraction issue:** the original fixed-slit reduction targets spatially
smooth zodiacal light. Across-slit moves can put discrete sources outside the
slit; combining those exposures can reject real source pixels and manufacture
spectral breaks. CAL/CRF inspection confirms this for VID08060009001/S200A2 near
3.8µm. Its current redshift suggestions must not be interpreted physically.
An S2D-only extraction cannot restore rejected data. See the
[source-aware extraction proposal](../DISCRETE_SOURCE_EXTRACTION.md).

## Start here

[Current assessment](/Users/jrrigby1/AI_experiments/Temp/FS_source_assessment/ASSESSMENT.md)
contains review-PNG and extraction-PNG links. The repository-root ASSESSMENT.md
opens the same report. Read RESTART_SOURCE_CLASSIFICATION.md to resume the work.
Module placement and experimental entry points are described in
[src/nirspec_ninja/fixed_slit/experimental/README.md](../../../src/nirspec_ninja/fixed_slit/experimental/README.md).
Historical notes/prototype scripts are archived in docs/experimental/archive/;
they are not required reading and may refer to deleted temporary output versions.

## What is measured

Source extraction uses a Gaussian intrinsic spatial width combined in quadrature
with the supplied wavelength-dependent PSF FWHM. The aperture targets84% enclosed
flux and uses fractional pixel weights; legacy fixed-aperture fallback remains
when a usable width fit is unavailable. Background rows are independent of that
S/N aperture: whole pixels must lie outside both the initial trace3σ envelope
and the widest intrinsic-plus-PSF3σ envelope. At least two background pixels
per usable spectral column are required. Real non-Gaussian wings, other sources
and spatial background gradients can still contaminate those rows.

Background is an inverse-variance weighted mean, followed by the existing robust
spline smoother (normally0.5µm). The raw3.15–3.45µm background feature is retained
with cosine blends across3.10–3.15 and3.45–3.50µm. The deep
VID08060009001/S200A2 source uses a custom0.05µm smoothing scale. Errors retain
background measurement noise, but not resampling covariance or smoothing
systematics. Partial/masked source-aperture bins remain missing, not partial
sums or interpolated measurements. Original CSV schema/metadata formatting and
original FITS files are preserved; geometry/diagnostics go in JSON sidecars.

The spatial diagnostic compares point-source and intrinsically broadened
pixel-integrated Gaussian profiles. Δχ²≥9 is a heuristic Extended threshold.
A width at the upper grid edge can still establish Extended; its size is shown
as a grid-limit lower bound. Centroid-limit or unsupported fits remain Uncertain.
These metrics are uncalibrated and do not independently identify a galaxy.

Spectral fitting compares grizli FSPS continuum mixtures plus line complexes,
individual stellar templates, and cool-dwarf templates including all429 local
Bobcat spectra. Bobcat comes from the supplied spectra.tar; a compactR4000
cache covers0.5–5.8µm. Do not download huge spectral libraries. QSO templates
are disabled. No photometry is used. Coverage is tracked for each family;
family comparison uses shared usable bins. Redshift scans extend to12;
plots show0–12 and extend beyond a higher best fit.

All source families currently use the point-source spectral LSF from the
existing local PRISM calibration. Morphological spectral broadening remains
unmodeled. Fit curves are not calibrated redshift probabilities. The galaxy
legend describes the FSPS mixture and the supplied A_V of its leading continuum
component, ranked by integrated F_nu contribution over used wavelengths redward
ofLyα. That component A_V is not an inferred extinction for the whole galaxy.
Stellar/cool-dwarf labels retain physical parameters but omit internal indices.

## Artifact masks

Strong compact spots repeated at HDRTAB nod separations retain the original
≥20ERR peak/≥12ERR footprint rule. The three-copy extension fits a small2×2
resampled-pixel footprint with signed amplitudes and combines scores as
(z1+z2+z3)/sqrt(3). It requires joint≥7, every copy≥2, at least two≥3,
amplitude ratio≤4, three distinct offsets, common spectral column, spacing
within0.6row of the approximate0.105″/row prediction, valid local coverage,
and valleys between replicas. It does not handle blended four-point dithers.

These are ranking statistics, not calibrated significances: errors are correlated
and positions/footprints are searched. Wrong-spacing controls produced occasional
matches. Real compact knots could be falsely matched; weak defects can be missed.
Accepted footprints receive padded NaN/DO_NOT_USE masks in memory only. Original
S2Ds are not edited. Pink outlines show masks on extraction/review2D panels;
*_nod_artifacts.json records every decision. A strict two-copy rule remains;
the weaker joint rule requires all three copies.

Current joint-score evaluation:15 additional groups in11 files; all affected
sources re-extracted and eligible spectra refitted. The December4.225µm and
April4.216/5.109µm examples are detected. Two wrong-spacing controls each yielded
one candidate across55 files. Read joint_score_results.md in the output for
results. The February5.005µm feature in VID01176311001/S200A2 remains suspicious
but unconfirmed: four-point dither, blended profile, narrower than the adopted
LSF; the current three-copy rule deliberately does not mask it.

## Sample screening and plots

The current dataset audits459 original extraction CSVs, selecting55 for this
experiment. Screening excludes the supplied bad-visit list plus the four user
additions; all normalized V1249* visits (Neptune); glow_score_med>10 (FITS
GLOAMED); and every visit with confirmed_glow or weak_glow in the supplied
prism_vetted_glow3.txt. No non-flat cut. Original selection uses trace_sig2>20;
corrected significance is checked again after masking. Fifty-four sources remain
eligible; VID03215001003/S200A2 is below20 and retains an extraction-only row.
The ledger records all reasons/input hashes and the policy hashes screening files.

Observed-frame1.03–1.14µm (skyHeI) and3.15–3.45µm (skyPAH) are excluded from
spectral fits, including overlapping bins; spatial fits exclude their columns.
Measured flux remains visible. Redshifted source PAH stays eligible. Expected
line/break guides are predictions at fittedz, not detected-line identifications.
FXD_SLIT matching the actual SCI slit flags Probably targeted without changing
CSV schemas. XPOSURE is displayed from SCI metadata. Extraction PNGs contain a
short aligned2D strip above the1D spectrum; reviews have a full-width aligned2D
strip. Both preserve native sampling and show actual aperture boundaries.

## Reproduce / deferred work

Use the configured JWST Python environment; the system Python/git launchers on
this machine require unavailable Xcode tools. CLI examples and runtime path are
in REDSHIFT_CONTEXT.md. `assess_fixed_slit_sources.py` reruns an existing selection
or a rank subset; `refresh_fixed_slit_assessment.py` redraws without refitting.
`find_nod_artifacts.py` writes read-only mask proposals. The dataset validation
script checks original input hashes, masks, aperture guards and current products.

The initial CAL extraction path now separates transverse positions and extracts
only the brightest eligible group; see the fixed-slit README. Its 2D products
are named S2DnodN. The current55-source S2D assessment remains unchanged pending
source-by-source reruns and review.

Deferred by user: general source-versus-background
feature verification, morphological spectral-LSF broadening, calibrated posterior
inference. Catalog crossmatching was rejected. Preserve user selection files.
Do not add unrequested comparison data or before/after reports.
