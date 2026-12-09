# Proposal: discrete-source extraction across fixed-slit moves

Purpose: recover source spectra without treating different across-slit sky
positions as repeated measurements of the same source.

Initial implementation: `fixed_slit/source_cal.py` and
`scripts/extract_cal_sources.py` / `scripts/extract_cal_source_sample.py`.
Per user preference, only the brightest eligible position is extracted in1D;
every transverse group still gets a separate S2DnodN FITS. The existing
zodiacal-light reduction and original source-assessment products are unchanged.

## Known issue

The fixed-slit products were originally reduced for zodiacal-light measurements.
That diffuse emission changes little across small telescope moves; discrete
sources can leave the slit entirely. Combining those pointings can dilute a
source and reject its real pixels selectively with wavelength.

For VID08060009001/S200A2, the0.194″ slit samples three transverse positions
spanning1.611″. The source center is inside only the middle position. Two bright,
fully covered CAL exposures show smooth continuum through3.8µm; their CRF masks
reject83–84% of mapped aperture samples at3.5–3.7µm, versus4–5% at3.85–4.05µm.
This produces the artificial break in the combined S2D. The55-source footprint
audit finds22 products with transverse spans exceeding slit width; that measures
potential coverage problems, not confirmed corruption in every case.

## Extraction design

1. **Recognize transverse moves before combination.** Use each exposure's slit
   sky footprint/WCS, slit width and source position to distinguish along-slit
   nods from across-slit shifts. Initially separate distinct transverse positions;
   retain exposure identities and mark source coverage as inside, partial,
   outside or uncertain. Do not infer exact across-slit source position from
   its along-slit trace alone.
2. **Start from CAL exposures before Stage3 source rejection.** Preserve their
   original detector-quality masks. Use CRF/CON products to diagnose existing
   rejection, not as the sole input for recovering rejected source flux.
   Off-source pointings must not enter the source average as faint detections;
   they are only possible background measurements after validation.
3. **Extract and check exposures separately.** Rectify individual CAL slit
   images as needed, trace the source at each nod, and measure local background
   away from its wings. Track bad pixels, slit-end clipping and missing bins.
   Rectification and the current aperture/background tools can be reused;
   a wholly new native-detector extractor is not required for the first trial.
4. **Select the brightest eligible position.** Keep other positions as2D
   diagnostics, without extracting or averaging their source spectra. Within
   the selected position, combine only compatible coverage and illumination.
   Check wavelength shifts from across-slit source position and wavelength-dependent
   slit losses. Treat uncertain losses as a limitation, not an arbitrary fitted
   normalization or a claimed total-flux correction. Validate any new rejection
   against the source trace; retain detector-artifact checks.

## First validation and deliverables

Implemented pilot: three transverse products for VID08060009001/S200A2,
with only the03101 group extracted. Median fluxes are1.063µJy at3.5–3.7µm
and1.039µJy at3.85–4.05µm, removing the artificial jump. An isolation check
adds100MJy/sr to all six off-source CAL exposures in a temporary copy; the
selected group's SCI, ERR, WHT, wavelength and variance arrays remain exactly
unchanged. Inputs are preserved. This is a targeted validation, not a complete
calibration of slit losses, artifacts or uncertainties across the sample.

The current version retains original detector masks and targeted CAL detector
v2 flags, and skips generic inter-exposure outlier rejection by policy.
Exposures at the same transverse position are rectified together. Automatic
post-combination nod-pattern masking is off in this CAL path. See
FS_OUTLIER_REJECTION_POLICY.md for the ridge-clipping evidence and scope.
Further validation should compare individual exposures and a no-transverse-move
control, especially before making redshift claims.

Pilot on VID08060009001/S200A2 using03101_00001 and03101_00003 separately;
hold the slit-end-clipped03101_00002 aside initially. Require agreement in their
continuum and repeatable features, disappearance of the artificial3.8µm step,
and retained rejection of genuine bad pixels. Then test a source with negligible
transverse motion as a control before expanding the sample.

Deliver per-exposure diagnostic spectra, coverage/rejection plots, a proposed
combined spectrum and exposure-membership provenance. Preserve existing inputs
and products; agree any downstream CSV/schema changes before implementation.
Refit redshifts only after validating the source spectra.

The existing combined S2Ds remain useful for finding candidates and auditing
footprints/contributions. Source recovery needs CAL inputs, but can still
produce new, appropriately grouped S2Ds for extraction.
