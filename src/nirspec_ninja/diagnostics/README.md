# Reduction diagnostics

These tools measure whether 1/f cleaning reduces detector noise and whether
spatial gradients in fixed-slit spectra could affect extraction or sky estimates.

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

`fs_root` contains `L3/`; normally write results to `FS/diagnostics/`. The
L3-only plots show where a slit is contaminated and whether its remaining
rows can provide sky. Row coordinates are linear, with gaps left blank.
Slit order follows the finder chart: S200A2, S400A1, S1600A1, S200A1.

Review `FS_bkg_override.txt`, created with all entries set to `1`. Existing
files are never overwritten. Evaluations are per object directory and grating;
position-specific entries take precedence over the base target.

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
from dominating. Grating spectra use a robust cubic smoothing spline with a
default scale of 20% of each spectrum's usable wavelength span: the background is expected to vary smoothly, and a
joint fit across both chips avoids independently fitted chip-edge jumps.
PRISM uses the same robust spline method with a default scale of 0.1 μm;
`--prism-smoothing MICRONS` changes that scale. Inferred gap portions of the black curve
are dashed; JBT's predicted total background is overlaid when available.

`GRATING_FILTER_smoothed_bkg.csv` saves that exact black curve in MJy/sr,
including gap estimates and interpolation flags. The raw median is retained
separately. Review the choices and rerun before using the curve for subtraction.
In LEGGOS, use `python -m nirspec_ninja.diagnostics.rerun_leggos_gradients --use-bkg-overrides` to apply edited
local files. Override files are now always used; the flag is optional. `grating_smoothing_fraction` sets the fraction
of the span between the first and last finite median samples (default 0.2;
chip gaps remain part of the span). Larger fractions give stronger smoothing.
`grating_smoothing_um` optionally overrides this with a fixed micron scale;
`prism_smoothing_um` sets the PRISM scale in Python (default
0.1; pass `None` to disable PRISM smoothing).
The selected file and scales are recorded in `diagnostic_settings.json`.

See [FS subtraction](../subtract_background/README.md) for using the reviewed curve.

### Rerun LEGGOS diagnostics from the command line

The rerun tool is part of this package; the separate `JWST_pipeline` checkout
is no longer required. With `nirspec_ninja` installed in your reduction environment:

```bash
python -m nirspec_ninja.diagnostics.rerun_leggos_gradients \
  --root /path/to/reductions --targets SGAS1110 --use-bkg-overrides
```

After installing or updating the package (`python -m pip install -e .` from
the repository root), the equivalent command is `nirspec-rerun-leggos-gradients`.
Use `--help` for all options. The tool discovers existing `FS/L3` products,
preserves separate position directories, and writes plots and fitted-background
CSVs to each object's `FS/diagnostics/`. It does not repeat pipeline reduction.

`--root` defaults to `~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p`.
Background selection always reads `FS_bkg_override.txt`. A pointing's local
file takes precedence; otherwise its shared `FS/diagnostics/FS_bkg_override.txt`
is used directly so edits propagate. Only when neither exists is a local
all-use starter created. Existing files are never overwritten. The selected
path is printed and saved in diagnostic metadata as `background_override_table`.
The former central crowding-table options have been removed.
`--use-bkg-overrides` remains accepted as an optional compatibility flag.

Paths below are relative to each target/position reduction directory:

- `FS/pointings/<id>/diagnostics/FS_bkg_override.txt`: choices for one pointing; takes precedence when present.
- `FS/diagnostics/FS_bkg_override.txt`: shared choices for pointings without a local override file.

Edit `1` (use with source masking), `0` (exclude), or `-1` (use the whole valid
slit without source masking), then run
`python -u -m nirspec_ninja.diagnostics.rerun_leggos_gradients` to regenerate
the fitted backgrounds. The command automatically selects the override file
and prints its path; existing files are never overwritten.

`--dry-run` lists
matching objects without writing products; `--no-jbt` disables the predicted
background overlay. Grating smoothing defaults to 20% of the usable wavelength span.
`--grating-smoothing-fraction 0.6` increases smoothing to 60% of that span.
`--grating-smoothing MICRONS` overrides fractional smoothing with a fixed scale.

To explicitly select the default PRISM smoothing scale of 0.1 μm:

```bash
python -m nirspec_ninja.diagnostics.rerun_leggos_gradients \
  --root /path/to/reductions --targets SGAS1110 --use-bkg-overrides \
  --prism-smoothing 0.1
```

The scale must be positive and finite; omitting it uses 0.1 μm.
Individual slit spectra in the rightmost plot remain unsmoothed for both PRISM
and gratings. Only the combined raw median is fitted to produce the black curve. Median anchor bins
have width scale/5 (0.02 μm in this example), followed by a curvature-penalized
cubic spline with robust outlier reweighting. The scale is approximately a
half-response period, not a Gaussian width. Inspect the result before adoption;
0.1 μm is a trial setting, not a validated optimum.

The raw `PRISM_FILTER_median_bkg.csv` is preserved, while
`PRISM_FILTER_smoothed_bkg.csv` contains the fitted spectrum used for FS
subtraction. The scale is recorded in its JSON sidecar and the plot title.
Keep `runfs_gradients=False` in LEGGOS when subtracting this reviewed curve.

In the rightmost spectral panels of `L2_L3_spatial_gradients.png`, thin slit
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
