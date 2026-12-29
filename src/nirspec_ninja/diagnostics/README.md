# Reduction diagnostics

These tools measure whether 1/f cleaning reduces detector noise and whether
spatial gradients in fixed-slit spectra could affect extraction or sky estimates.

## Inspect adaptive trace modeling

See [Diagnosing the adaptive trace method](DIAGNOSING_ADAPTIVE_TRACE_METHOD.md) for a
panel-by-panel explanation using Cosmic Eye slice 11.

The five-panel IFU slice plots show how adaptive trace modeling combines a
smooth spatial model with residual corrections before cube construction
(Law & Clarke, [doi:10.3847/1538-3881/ae589a](https://doi.org/10.3847/1538-3881/ae589a)).
A shows linearly interpolated data; B shows the full spline model; C shows
original data minus the spline evaluated at detector positions, then linearly
interpolated. D shows the combined image, with a thin orange outline around
the region using spline plus residuals. Elsewhere D retains linear interpolation.
E shows combined output minus linear interpolation alone, isolating the change
from spline-plus-residual treatment without another fit or cube build. Its
symmetric asinh scale covers the full difference range by default; gray marks
pixels where either output is missing.

LEGGOS automatically writes one PNG per IFU slice under
`diagnostics/adaptive_trace/` beside the saved Spec3 intermediate FITS files.
Slices with no selected spline are labeled as linear only in D, with zero
difference in E wherever comparison is possible. Existing up-to-date
plots are reused; plotting errors warn without aborting science processing.

To plot existing diagnostics:

```tcsh
python -m nirspec_ninja.diagnostics.adaptive_trace /path/exposure_nrs1_a3001 --slices 9 11 13
```

The prefix must have matching `_linear_interp`, `_spline_full`,
`_spline_residual`, `_spline_used`, and `_crf` FITS files. The CRF `REGIONS`
extension supplies slice boundaries. Python callers can use
`plot_trace_slices(prefix, output_dir, slices=[11], intensity_limits=(0, 8))`.
A/B/D share intensity limits; by default their upper limit is the slice's
99th percentile in the linear image. C defaults to ±3 in the saved SCI units.
Bright values can be clipped by these display limits.

The combination includes residual noise and assumes `psf_optimal=False`.
It precedes later DQ masking, pixel replacement, and cube construction; these
qualitative plots do not establish flux conservation or absence of cube artifacts.

## Compare noise before and after cleaning

Use the original RATE, the cleaned RATE, and the exposure's custom background mask:

```sh
python -m nirspec_ninja.diagnostics.flicker_noise_diagnostics \
  exposure_rate.fits exposure_rate_after_cleaning.fits exposure_mask.fits \
  --fit-method fft --report-file flicker_noise_rms.txt
```

Python callers can use `measure_noise` or `write_noise_report` from
`nirspec_ninja.diagnostics.flicker_noise_diagnostics`. Supply the actual cleaning
method (`median` or `fft`); an omitted method is recorded as unknown.

Both RATE images and the mask must have the same 2D shape, and the images
must use the same units. Measurements use the same finite background pixels
in both images, excluding DO_NOT_USE and NON_SCIENCE flags.

The notebook Spec2 worker writes `flicker_noise_rms.txt` in L2a. All exposures
in that directory share the report. LEGGOS also uses this report writer.

### Report columns

| Columns | Meaning |
| --- | --- |
| `File`, `Npix`, `Units` | Exposure filename, number of background pixels used, and SCI units. |
| `RMS_pre`, `RMS_post` | Noise RMS before and after cleaning. |
| `MAD_pre`, `MAD_post` | Scaled MAD noise estimates before and after cleaning. |
| `RMS_%`, `MAD_%` | Percent reduction; negative values indicate increased noise. |
| `Method` | Cleaning method. |
| `Exp_s`, `Readout` | Effective exposure time in seconds and readout pattern. |
| `Ngroups`, `Nints`, `Nframes`, `Gap` | Ramp sampling metadata. |
| `Group_s`, `Frame_s` | Group and frame times in seconds. |
| `Det`, `Subarray` | Detector and subarray. |

Missing metadata is recorded as unknown. Noise values have four significant
digits and percentages two decimal places; returned values retain full precision.

## Measure fixed-slit gradients

```python
from nirspec_ninja.diagnostics.fs_gradients import make_fs_gradient_report
make_fs_gradient_report(fs_root, output_dir, target)
```

For grouped LEGGOS reductions, the rerun command fits the shared groups listed
in `FS/background_groups.json`. Calling this helper on a pointing with a
`background_group.json` reference redirects to its entire group, preventing
competing per-pointing background fits. The standalone legacy helper still
accepts an ungrouped root containing `L3/`.

Each `FS/backgrounds/<group-id>/FS_bkg_override.txt` has one row per canonical
pointing ID and four slit columns. Two pointings therefore offer eight choices.
The group plot, in `diagnostics/L2_L3_spatial_gradients_<GRATING>.png`, has four slit panels
per pointing and two shared comparison panels. Slit colors are fixed; line
styles and P1/P2 labels distinguish pointings, with IDs listed above the plot.
Equal-weight pointing/slit spectra are pooled at each wavelength before smoothing.
The shared spectrum panel runs from zero to the maximum fitted background
(including interpolated gaps) plus 25% headroom. Individual-spectrum outliers
and the JBT comparison do not expand its limits; they may extend outside the panel.

| Value | Use | Why |
| --- | --- | --- |
| `1` | Include the slit, excluding fitted source rows. | Measure sky away from a trace. |
| `0` | Plot as DO NOT USE; exclude from background estimates. | Keep contaminated or unsuitable slits out of the sky estimate. |
| `-1` | Include every otherwise valid row, even if a source is fitted. | Override a false detection caused by spatial background curvature. |

Slit line colors are fixed across all six panels: S200A2 blue, S400A1 orange,
S1600A1 green, and S200A1 red. Rejected slits retain their color with dashed
lines and DO NOT USE labels. Source centers and excluded regions are green.

The source mask extends from the fitted center by ±3 Gaussian sigma,
equivalently ±1.274 fitted FWHM (total width 2.548 FWHM), enclosing 99.73% of
the fitted Gaussian flux. For example, a 3-row FWHM gives a mask half-width
of 3.82 rows. Rows are excluded when their centers lie within those bounds;
partly overlapping rows are not additionally expanded. The fit identifies
the strongest continuum trace, using a 2.5-sigma detection threshold; it does
not independently mask every source or model non-Gaussian wings. No source
mask is applied when detection fails or the override is `-1`.
Real source wings and secondary sources can therefore remain outside the mask.
A fit can also mistake an edge gradient for a source, so inspect the S2D data
before accepting its mask. Ordinary pixel, edge, and gap masks always apply.
The exact fitted width, bounds, and excluded row indices are saved in each
slit's `trace` entry in `gradient_summary.json`.

The combined background spectrum uses the union of the selected slits' usable
wavelength coverage. At each wavelength it takes an equal-weight median of
the slits with valid measurements there, rather than truncating every spectrum
to their common overlap. Thus contributing slits can change with wavelength.
Smoothing does not extend beyond measured coverage; a remaining mismatch with
the IFU wavelength range requires a separate decision about extrapolation.

The spatial non-flatness score is `100 × max(|R − M|)/|M|`, where `M` is the
median spatial profile and `R` its 3-row running median. Source-masked rows
are excluded, except for `-1`. The score measures remaining spatial structure,
not source significance; it requires at least two contiguous 3-row windows,
and is undefined with too few usable rows or a
near-zero background. Scores and human choices are saved in `spatial_flatness.csv`.

In an initial LEGGOS comparison of 48 slit/grating evaluations from six objects,
the median score was 10.7% for human-rejected slits and 1.9% for accepted slits.
Eight rejected and 36 accepted evaluations had defined scores; four were
undefined. Rejected slits scored higher in 86% of rejected–accepted pairs,
but the distributions overlapped. The supplied CSVs had no whole-slit (`-1`)
overrides; one separately recomputed override scored 3.4% without source masking.

**Provisional criterion, requiring further testing:** consider rejecting a slit
as a background measurement when its masked spatial non-flatness exceeds
approximately **8%**. A strong residual gradient makes a spatially uniform
sky estimate less representative. This threshold has not been validated and
is not applied automatically. Test it across more objects, gratings, and slit
geometries, inspecting both false rejections and missed contamination. Lower
scores do not establish clean sky, and undefined scores require inspection.
Whole-slit overrides use unmasked source rows and should be assessed separately.

At each wavelength, the sky estimate is the spatial median of each good slit,
then an equal-weight median across slits. Equal weights prevent longer slits
from dominating. PRISM, H gratings and M gratings use the same robust cubic
smoothing spline, with independent scales expressed as fractions of each fitted
spectrum's measured wavelength span:

| Option | Default fraction | Percent of measured span |
| --- | --- | --- |
| `--prism-smoothing` | `0.02` | 2% |
| `--Hsmoothing` | `0.4` | 40% |
| `--Msmoothing` | `0.2` | 20% |

The span is the last minus first finite wavelength of the combined raw median;
chip gaps inside it remain part of the span. Larger fractions give stronger
smoothing. Fractions must be finite and in `(0, 1]`. These options are available
on the diagnostics rerunner, `leggos_fs`, and `leggos_targets`.

Continuum anchors are medians in equal-width wavelength bins of approximately
one fifth of the smoothing scale. The bins partition the full measured span,
so a few leftover red-end pixels cannot form a separate, equally weighted anchor.

In the rightmost spectral panel, dashed black endpoint tangents extend the
smoothed fit to the grating/filter limits from CRDS
`jwst_nirspec_wavelengthrange_0008.asdf`. These display extensions preserve
the fitted endpoint slopes; they are not measurements. Saved background CSVs
retain their measured extent. Interior gap interpolation has its own legend entry.

**The options take fractions, not microns.** In particular, `--prism-smoothing 0.1`
now means 10% of the measured span. The new default `0.02` gives about 0.094 μm
for a full 0.6–5.3 μm PRISM spectrum, close to the previous fixed 0.1 μm scale.
H previously used 20%; its new default is 40%. M remains at 20%.
The old `--grating-smoothing` and `--grating-smoothing-fraction` options have
been replaced by the independent H/M controls.

`GRATING_FILTER_smoothed_bkg.csv` saves the fitted black curve in MJy/sr,
including inferred gap values and interpolation flags. The raw median is
retained separately. In Python, use `prism_smoothing_fraction`,
`high_smoothing_fraction`, and `medium_smoothing_fraction`; setting the PRISM
fraction to `None` disables its smoothing for diagnostic comparisons.
Legacy `grating_smoothing_um` and `grating_smoothing_fraction` Python overrides
remain supported, but are not command-line options. Gap portions of the black
curve are dashed; JBT's predicted total is overlaid when available.

The selected file and scales are recorded in `diagnostic_settings.json`.

See [FS subtraction](../subtract_background/README.md) for using the reviewed curve.

### Rerun LEGGOS diagnostics from the command line

The rerun tool is part of this package; the separate `JWST_pipeline` checkout
is no longer required. With `nirspec_ninja` installed in your reduction environment:

```tcsh
python -m nirspec_ninja.diagnostics.rerun_leggos_gradients \
  --root /path/to/reductions --targets SGAS1110 --use-bkg-overrides
```

After installing or updating the package (`python -m pip install -e .` from
the repository root), the equivalent command is `nirspec-rerun-leggos-gradients`.
Use `--help` for all options. For migrated reductions the tool discovers
`FS/backgrounds/<group-id>/members.json` and refits the shared groups from existing
pointing S2Ds. It does not repeat calibration or discrete-source extraction.
Legacy pointings are excluded once the group manifest exists.

`--root` defaults to `~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p`.
The only active selection for a migrated reduction is
`FS/backgrounds/<group-id>/FS_bkg_override.txt`; the final curves are
`FS/backgrounds/<group-id>/GRATING_FILTER_smoothed_bkg.csv`, and plots are in
that group's `diagnostics/` subdirectory. Edit `1` (mask sources), `0` (exclude),
or `-1` (whole valid slit), then rerun diagnostics. Saved fits are rejected after
selection, membership or input S2D changes until refitted.

To migrate old selections and build the groups the first time, run
`python -u -m nirspec_ninja.pipeline.leggos_fs --backgrounds-only`.
Do not delete `FS/`. Pointing-local selections take precedence over the old
shared `FS/diagnostics/FS_bkg_override.txt` during this one-time migration;
originals are preserved as `.migrated` backups. Existing group choices are
never overwritten. `selection_migration.json` records the import provenance.
`--use-bkg-overrides` remains an optional compatibility flag; group overrides
are always used.

`--dry-run` lists
matching objects without writing products; `--no-jbt` disables the predicted
background overlay. To explicitly select all three defaults:

```tcsh
python -u -m nirspec_ninja.diagnostics.rerun_leggos_gradients --prism-smoothing 0.02 --Hsmoothing 0.4 --Msmoothing 0.2
```

Individual slit spectra remain unsmoothed. Only the combined raw median is
fitted for the black curve. Median anchor bins have width one-fifth of the
resolved micron scale, followed by a curvature-penalized cubic spline with
robust outlier reweighting. The scale is approximately a half-response period,
not a Gaussian width. Inspect the result before adoption.

The raw `PRISM_FILTER_median_bkg.csv` is preserved, while
`PRISM_FILTER_smoothed_bkg.csv` contains the fitted spectrum used for FS
subtraction. The scale is recorded in its JSON sidecar and the plot title.
Keep `runfs_gradients=False` in LEGGOS when subtracting this reviewed curve.

In the rightmost spectral panels of `L2_L3_spatial_gradients_<GRATING>.png`, thin slit
and JBT spectra sit beneath the black median background, which is drawn last.
Dashed black segments mark interpolated gaps.
The rightmost panel's y-limits follow the finite black median curve (including
gap estimates), with 5% padding on each end. Individual slit and JBT spectra
do not expand that range.

## Exposure-specific investigations

`inspect_fs_gradients.py` and the scripts in `dataset_specific/` contain
investigations of particular exposures, including column structure and ramp
stripes. Their input and output paths are specific to those data sets; review
them before running on your own data.
