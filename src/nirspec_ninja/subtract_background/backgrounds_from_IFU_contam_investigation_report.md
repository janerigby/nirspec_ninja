# Investigating target contamination in backgrounds measured within an IFU

This investigation tests whether apparently blank parts of the SGAS1050 IFU
pointings can supply a background spectrum without subtracting target emission.
The G235M data show that masking bright regions, even with emission-line images,
does not establish an uncontaminated sky selection. Restricting the selection
to narrow peripheral strips also leaves target lines in three of four regions.
These results motivate selecting candidate background regions by their distance
from bright emission, followed by spectral validation, rather than declaring
unmasked pixels to be source-free.

Investigation date: 2026-12-12.

## Data and initial masking

The input is the unsubtracted SGAS1050 G235M/F170LP cube with 0.1 arcsec L3
spaxels:

| PID | Observation | Visit | Visit ID | Observation date |
|---|---|---|---|---|
| 04125 | 026 | 001 | 04125026001 | 2024-06-01 |

Cube filename:
`Level3_SGAS1050_NOBG_NIRCAMALIGN_XY0p1_g235m-f170lp_s3d.fits`.
These identifiers were checked in both the primary header and all 16 rows of
the cube's `HDRTAB`, which records the contributing calibrated exposures.
The combined cube contains two spatially separated pointing footprints, both
from the observation/visit above. Pointing 1 is the upper-left footprint in
the diagnostic; pointing 2 is the lower-right. These are geometric labels,
not separate observation or visit numbers.

The initial method estimated a background from the median of unmasked spatial
pixels at each wavelength. It excluded invalid pixels and two layers around
the IFU coverage boundary, then masked positive spatial contrast in:

1. A full-range median residual image (called white light in the diagnostics).
2. Sixteen consecutive groups of wavelength channels, each collapsed to a
   median image.
3. Continuum-subtracted images of the two strongest automatically detected
   emission lines, individually and combined.

Each wavelength plane's spatial median was removed before constructing the
images. The detection threshold was four times the image's spatial robust
scatter, defined as `1.4826 × MAD`. Detections from the three methods were
combined and padded by two spatial pixels in all eight directions. These
thresholds measure spatial contrast; they are not calibrated significances.

The initial background spectrum retained Hβ, the [O III] doublet, and Hα from
the target. Broad wavelength-band medians dilute narrow lines, so line images
were added. They improved the spatial mask, but target-line residuals remained.
Passing these tests is therefore insufficient evidence that a pixel measures
only sky. Low-surface-brightness emission can extend beyond the bright regions
identified by these contrast thresholds.


## Test of peripheral regions

The user marked illustrative narrow strips at the top and bottom of each
pointing, following the slanted native-field edge directions rather than rows
of the rotated L3 array. These drawings were translated into approximately
three-spaxel-wide strips. The selections retained the existing coverage cuts
and excluded every pixel flagged by any of the three masking methods.

**The extraction uses saved L3 spaxels. It is not an extraction from original
2D detector rows.** The annotations specified the intended spatial directions;
the exact implemented selections are shown below.

At each wavelength, the spectrum is the spatial median, without sigma clipping.
The combined-strip spectrum pools all retained spaxels before taking the
median; it does not average the four strip spectra. Black curves use the same
robust spline smoothing as the other background diagnostics. The unsmoothed
spectra are the relevant evidence for narrow-line contamination.

![G235M peripheral-strip selections and extracted spectra](report_figures/G235M_F170LP_edge_strip_diagnostics.png)

The top panels show candidate strips and retained/rejected pixels. The second
row shows the continuum-subtracted line image and the combined-strip spectrum.
The last two rows show each strip separately. Blue outlines mark the IFU
coverage. The strips are close to the edge but remain subject to the standard
two-layer perimeter exclusion.

## Results

G235M retains 237 of 246 candidate spatial pixels after applying all three
masks. Three of the four peripheral regions visibly retain target emission
lines: both pointing-1 strips and the pointing-2 bottom strip. The pointing-2
top strip is less clear and should not be described as demonstrably source-free.

For context, these are descriptive peak excesses above a local continuum:

| Region | Retained pixels | Rejected pixels | [O III] near 2.31663 μm (MJy/sr) | Hα near 3.03675 μm (MJy/sr) |
|---|---:|---:|---:|---:|
| Pointing 1, top | 78 | 0 | 0.230 | 0.194 |
| Pointing 1, bottom | 64 | 7 | 0.339 | 0.278 |
| Pointing 2, top | 32 | 2 | 0.028 | 0.058 |
| Pointing 2, bottom | 63 | 0 | 0.089 | 0.058 |
| All four strips pooled | 237 | 9 | 0.206 | 0.156 |
| Full unmasked field, before restricting to strips | 1,144 | — | 0.260 | 0.219 |

Peak excess is the maximum within three channels of the line center minus the
median of neighboring channels 7–20 channels away. These are not integrated
line fluxes, fitted amplitudes, or detection significances. Noise can produce
positive maxima, especially in the smaller pointing-2 selections. Spatial
resampling correlations and background systematics have not been included in
an uncertainty estimate. Pixel counts are unique spatial pixels with coverage
at some wavelength; actual contributing counts vary with wavelength.

Restricting the combined selection to the peripheral strips reduces the two
strongest peak excesses by approximately 21% and 29%, respectively, but does
not remove them. Some individual peripheral selections are more contaminated
than the full-field median. A region's position near an edge, or its survival
of all three masks, does not guarantee a suitable background measurement.


## Conclusions and implications

The user's interpretation is supported by this example: **the initial
mask-bright-regions approach does not adequately reject diffuse target-related
emission.** The peripheral-strip test further argues that it may not be
possible to select truly source-free background regions within small,
source-filled IFU pointings like these. We have not established such a region
in this observation. This does not prove that no clean pixel exists, or that
all NIRSpec IFU observations lack usable internal sky.

The target lines establish target-related contamination. They do not separate
intrinsic extended emission from PSF wings or instrumental scattering. In all
of those cases, treating the contaminated spectrum as sky and subtracting it
would remove target-related signal.

The next selection criterion should therefore be geometric: propose regions
as far as possible from bright emission detected in white light and emission
lines, while respecting the small IFU footprint, valid coverage, and exclusion
masks. There is an unavoidable tradeoff between greater source separation and
enough pixels for a useful spectrum. Such selections are **candidate background
regions**, not certified source-free sky; their unsmoothed grating spectra
must still be examined for target lines. Internal-IFU background estimates
should remain provisional until independently validated against suitable
external background measurements.

## Reproducibility

The dataset identity is PID 04125, observation 026, visit 001. The analyzed
cube filename is given above. Its contributing CAL filenames, taken directly
from `HDRTAB`, are:

- `jw04125026001_03101_00001_nrs1_cal.fits`
- `jw04125026001_03101_00002_nrs1_cal.fits`
- `jw04125026001_03101_00003_nrs1_cal.fits`
- `jw04125026001_03101_00004_nrs1_cal.fits`
- `jw04125026001_03101_00005_nrs1_cal.fits`
- `jw04125026001_03101_00006_nrs1_cal.fits`
- `jw04125026001_03101_00007_nrs1_cal.fits`
- `jw04125026001_03101_00008_nrs1_cal.fits`
- `jw04125026001_05101_00001_nrs1_cal.fits`
- `jw04125026001_05101_00002_nrs1_cal.fits`
- `jw04125026001_05101_00003_nrs1_cal.fits`
- `jw04125026001_05101_00004_nrs1_cal.fits`
- `jw04125026001_05101_00005_nrs1_cal.fits`
- `jw04125026001_05101_00006_nrs1_cal.fits`
- `jw04125026001_05101_00007_nrs1_cal.fits`
- `jw04125026001_05101_00008_nrs1_cal.fits`

The exploratory extraction is implemented in
[`Scratch_analysis/extract_annotated_edge_strips.py`](../../../Scratch_analysis/extract_annotated_edge_strips.py).
It records approximate strip centerlines and width, applies the current masks,
and writes separate raw/smoothed spectra, inclusion masks, per-wavelength
spatial statistics, diagnostic PNGs, and JSON measurements under
`Scratch_analysis/edge_strips/`. The figure above is a saved copy of that
G235M diagnostic, preserving the evidence used for this report.

The user-annotated reference image and input cube were preserved. No background
subtraction or FS/dedicated-background comparison was performed for this report.
