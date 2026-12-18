# Sky background estimation and subtraction

These tools measure backgrounds using **FS**, **peripheral IFU**, or
**dedicated IFU pointing**, and subtract supplied spectra from NIRSpec IFU data.

For evidence and limitations of measuring backgrounds within science IFU
pointings, see the [IFU contamination investigation report](backgrounds_from_IFU_contam_investigation_report.md),
including the G235M peripheral-strip diagnostic.

## How background pools work

We pool sky measurements to estimate the background that is subtracted from
the science data. The three methods use different sets of measurements.

For example, suppose observations contain science pointings **A, B, C, D** and
a dedicated **sky pointing**, with matching grating/filter and observing episode:

| Background method | Measurements in its pool |
| --- | --- |
| Peripheral IFU | Selected peripheral IFU regions from A + B + C + D |
| Fixed slits (FS) | Selected fixed slits from A + B + C + D + the sky pointing |
| Dedicated IFU sky | Only the IFU measurements from the sky pointing |

The FS measurements from the dedicated pointing belong in the FS pool, and
the resulting FS background is used for FS background subtraction. The sky
pointing's IFU measurements supply the dedicated IFU method; they do not enter
the peripheral IFU pool. Each method's background is used for its corresponding
subtraction, rather than combining the three methods into one background.

FS selections and source masks apply independently to every pointing/slit,
including those in the sky pointing. Selected FS measurements have equal
weight per pointing/slit, with smoothing after pooling. Different grating/filter
configurations and separate observing episodes remain separate. Sunburst and
J1241/WAZ sky FS inclusion and rerun commands are documented in the
[reduction guide](../../../REDUCE_LEGGOS_NIRSPEC.md#add-dedicated-sky-fixed-slits-to-the-fs-background-pool).

## FS_no1600 and science-only method comparisons

Use `FS_no1600` to test or subtract a background from the usable fixed slits
with **S1600A1 always omitted before pooling**. Other reviewed slit choices,
source masks, per-slit medians, and pooling weights are unchanged. If no usable
narrow slits remain, this method is unavailable; there is no FS fallback.

Comparison PNGs now show FS (black), FS_no1600 (blue), peripheral IFU (green),
and dedicated IFU (red), when available. Both comparison FS methods use science
pointings only. Peripheral IFU comes from the science fields; dedicated IFU
comes from Sky. Subtraction FS_no1600 pools can include the same eligible Sky
slits used by the existing FS production workflow. These are distinct products:

- `backgrounds/comparison_FS/<episode>/`: science-only FS for comparisons.
- `backgrounds/comparison_FS_no1600/<episode>/`: science-only narrow-slit comparison.
- `backgrounds/FS_no1600/pooled/<episode>/`: narrow-slit subtraction pool.
- `backgrounds/fs_method_variants.json`: pool membership, fingerprints, and unavailable cases.

Original FS fits and user-edited selections are preserved. Spectrum CSV column
names, units, comparison CSV schema, and comparison PNG filenames are unchanged.
The metric CSV gains rows for FS_no1600. PNG tables gain the new method column.
Raw spectra and residuals are steps; smooth fits remain continuous curves.

Regenerate all targets' comparisons from existing S2Ds and saved IFU spectra:

```tcsh
tcsh ~/AI_experiments/Coding/nirspec_ninja/scripts/regenerate_background_comparisons.tcsh ~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p --dry-run
tcsh ~/AI_experiments/Coding/nirspec_ninja/scripts/regenerate_background_comparisons.tcsh ~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p
```

The script uses the existing JWSTDP Python environment. It runs every science
target with saved background inputs, without a PID filter, including combined
products. It re-extracts reviewed slit spectra and regenerates comparison PNGs;
it does not rerun Detector1, Spec2, IFU measurements, cube building, or science
subtraction. A failure is recorded while remaining targets continue; the command
exits unsuccessfully if any target failed. Results are summarized in
`Reduced_v3.0p/fs_no1600_comparison_summary.json`. Use `--targets NAME ...` to
limit the run; `--reuse-variants` validates and reuses previously prepared pools.
Newly added targets or changed selections should use the default rebuild.

For one target, `python -m nirspec_ninja.subtract_background.compare_backgrounds
/path/to/target` also prepares these pools before plotting. Explicit external
spectra can be supplied with `--fs-dir` and `--fs-no1600-dir`; callers are then
responsible for their science-only membership.

To use the new subtraction method in LEGGOS, select
`background_source='FS_no1600'` in `run_pipeline`, or pass
`--background-source FS_no1600` to `leggos_targets` / `combined_cubes`.
Corrected cubes use the additional `BGSUB_FS_no1600` tag and
`BGSOURCE=FS_no1600`, preserving existing ordinary BGSUB products. Single-epoch
cube and multi-epoch detector subtraction retain the existing application
rules. Background-fit uncertainty is still not added to science ERR.

## Measure a dedicated IFU background

For an already reduced background pointing, measure all existing unsubtracted
L3 cubes without rerunning any reduction stages:

```bash
python -m nirspec_ninja.subtract_background.ifu_background \
  /Reduced_v3.0p/J1241+2219-BACKGROUND
```

The directory command searches `L3/` recursively, excludes `BGSUB` products,
and writes into `backgrounds/dedicated_IFU/<sky-target>/<cube-stem>/`, matching
the automatic LEGGOS outputs. It does not require a background flag in the FITS
header. All grating/filter configurations and existing spatial scales are used.

`ifu_background.py` takes the spatial median of valid spaxels in each wavelength
plane of a dedicated sky cube, in MJy/sr. The actual coverage footprint is
eroded inward by two 8-connected spatial pixel layers in each wavelength plane,
following rotated IFU edges rather than the rectangular L3 array boundary.
Enclosed holes are filled only to define the outside boundary; invalid pixels
remain excluded. This mask applies to measurements and diagnostics. Custom
inclusion masks are applied afterward and do not redefine the IFU boundary.
It uses the saved cube WCS wavelength
coordinates and the same robust cubic spline smoother as the FS diagnostics.
M-grating smoothing defaults to 20% of the measured wavelength span; H defaults
to 40% and PRISM to 2%. No source masking is inferred automatically.

```bash
python -m nirspec_ninja.subtract_background.ifu_background \
  ~/AI_experiments/Scratch/Level3_J1241+2219-BACKGROUND_NOBG_SKYALIGN_XY0p1_*_s3d.fits
```

Each L3 sky cube gets a `backgrounds/dedicated_IFU/<sky-target>/<cube-stem>/` directory with raw
`GRATING_FILTER_median_bkg.csv`, `GRATING_FILTER_smoothed_bkg.csv`, spatial
scatter/counts, provenance JSON and a four-panel PNG. Spectrum columns match
the FS diagnostic CSVs. Fitted values inside missing spectral coverage are
marked `interpolated=1`; there is no extrapolation beyond measured coverage.
The input cube is preserved. This command measures backgrounds only.

The plots show a median spatial residual map, x/y residual profiles and the
raw/smoothed spectrum. The common median spectrum is removed before collapsing
wavelength, so spectral coverage differences do not mimic spatial gradients.
Profiles first median over the other spatial axis, then over wavelength.
Inspect these diagnostics before using the spectrum for subtraction.

Use `--Msmoothing`, `--Hsmoothing` or `--prism-smoothing` to change the fraction.
Optional `--spatial-mask mask.npy` selects a boolean `(y, x)` inclusion mask;
the used mask is saved with the outputs. Nonfinite SCI, DO_NOT_USE,
NON_SCIENCE and nonpositive/nonfinite WMAP are excluded. A missing WMAP is
allowed. Spatial scatter is 1.4826 MAD, not uncertainty on the median or fit;
resampled cube correlations and background systematics are not estimated.
Do not identify dedicated backgrounds solely from `BKGDTARG`: these products
may retain the science target's header metadata.

For the common output layout and cleanup of existing reductions, see
[Background output layout](../../../docs/BACKGROUND_OUTPUT_LAYOUT.md).

## Apply dedicated IFU backgrounds

`leggos.run_pipeline` and the full-target launcher default to `background_source='auto'`.
Sunburst (PID02555), including numbered pointings such as `SUNBURST1` and
`SUNBURST2`, uses the saved smoothed 1D spectra in the sibling
`SUNBURST1SKY/L3/` tree. WAZ/J1241+2219 also defaults to dedicated IFU sky;
other targets default to FS. Explicit `background_source='FS'` overrides this.
`dedicated_background_dir` (launcher `--dedicated-background-dir`) can select
another reviewed directory. Missing backgrounds raise an error, with no FS fallback.
The full-target launcher processes sky pointings before science pointings.

For existing Sunburst NOBG cubes, apply the saved smoothed backgrounds directly:

```bash
python -m nirspec_ninja.subtract_background.dedicated_background \
  /Reduced_v3.0p/SUNBURST1 /Reduced_v3.0p/SUNBURST2
```

This keeps NOBG cubes and writes BGSUB cubes with `BGSOURCE=IFU` and `BGFILE`
in the primary header. It subtracts a spatially uniform, wavelength-dependent
surface brightness from the saved smoothed CSV, not the dedicated cube itself.
One CSV per configuration is selected, preferring the 0.1 arcsec measurement
when several scales exist. The same reviewed background serves all selected
science epochs. No extrapolation is made outside spectral coverage; missing
background bins are flagged by default. Background-fit uncertainty is not
added to science ERR.

## Compare FS, peripheral IFU, and dedicated IFU pointing

Compare measured methods for an existing reduced target:

```bash
python -m nirspec_ninja.subtract_background.compare_backgrounds \
  /Reduced_v3.0p/SGAS1050
```

The method names in plots and new metric CSVs are **FS**, **peripheral IFU**,
and **dedicated IFU pointing**. FS comes from `backgrounds/FS/` (or legacy
`FS/diagnostics/`); peripheral IFU comes from `backgrounds/peripheral_IFU/`.
Only the pooled peripheral CSVs enter this comparison, not the spectra of
individual candidate regions. A matching dedicated sky pointing's saved L3
measurements are added when available. Missing dedicated sky is allowed;
ambiguous associations require `--dedicated-ifu-dir`. Existing saved CSVs are
required; this comparison reuses raw extractions and refits them with matched
smoothing for diagnostics only.

Explicit trees can also be supplied:

```bash
python -m nirspec_ninja.subtract_background.compare_backgrounds \
  --fs-dir /path/to/backgrounds/FS \
  --peripheral-dir /path/to/backgrounds/peripheral_IFU \
  --dedicated-ifu-dir /path/to/sky/L3 \
  --output-dir /path/to/comparison
```

Omit the dedicated option when unavailable. `--ifu-dir` remains an alias for
`--dedicated-ifu-dir`. At least two methods must share a configuration.
Each shared configuration gets `GRATING_FILTER_background_methods_comparison.png`
and `GRATING_FILTER_background_methods_noise_metrics.csv`, normally in
`<target>/backgrounds/comparisons/`. Existing FS/IFU comparison files are preserved.

The figure overlays raw spectra, smoothed spectral shapes in absolute MJy/sr,
and raw-minus-smoothed residuals. Groups, cube scales and configurations retain
separate labels and native wavelength grids. Smoothed estimates across missing
coverage are dashed.
Raw and smoothed panels share limits based on the 1st–99th percentiles of
each measured curve, with 10% padding; SUNBURST uses 0–0.45 MJy/sr.
Residual limits use the same percentile rule and are symmetric about zero.
Out-of-range points remain in the saved spectra and all statistics.
The chart table shows FS, peripheral IFU, and dedicated
IFU in separate columns. It omits coverage and wavelength-bin columns and
reports accepted sky area (arcsec²) and sky area × integration time (arcsec² s).
These are wavelength medians over the same common measured coverage as the
scatter, after summing source contributions. FS uses nominal slit widths and
actual rectified WCS row lengths, with existing spatial masks; IFU uses accepted
spaxels and the cube's `PIXAR_A2`. Each source contributes its own `EFFEXPTM`.
Pooled areas sum across pointings; they are not unique footprint areas or
independent-sample counts. Missing geometry/time is marked `not recorded`.
Multiple spectra retain the legend's numbered labels.
The chart shows robust residual scatter and, directly below it, its ratio to
the smallest displayed scatter (minimum = 1). Ratios are undefined for a zero
minimum. RMS and adjacent-bin statistics remain in the existing CSV but are
omitted from the chart table.

The chart's statistics use the measured coverage common to all displayed
spectra, excluding unmeasured bins, nonfinite fits, and interpolated estimates.
Comparison fits use one smoothing scale in μm per grating/filter, computed as
0.4 (H), 0.2 (M), or 0.02 (PRISM) times the outer span of common measured raw
coverage. Interior gaps do not shorten the span; flagged raw gaps are excluded
from fit constraints. Each full raw spectrum is refitted on its native grid.
The command accepts `--Hsmoothing`, `--Msmoothing`, and `--prism-smoothing`.
Matched fits and JSON provenance are saved under `comparisons/matched_smoothing/`;
source subtraction fits are unchanged. The plot's smoothing-scale row, curves,
residuals, and noise CSV all use the matched fits.
The existing CSV schema is retained; its smoothed-spectrum paths identify the
matched fits. CSV statistics retain pairwise coverage, so their values can
differ from the chart's shared-coverage values.
Metrics are:

- Robust scatter: `1.4826 × median(abs(residual − median(residual)))`.
- RMS: `sqrt(mean(residual²))`, without recentering.
- Adjacent-bin noise: robust scatter of consecutive residual differences / √2.

Adjacent differences do not cross gaps; native bins have equal weight.
The new CSV identifies `method_a`, `method_b`, source CSV paths, common coverage,
sample counts, per-spectrum metrics, and A/B ratios. Undefined statistics are
NaN. These are descriptive residual statistics: target-line contamination,
smoothing choices, native sampling and spectral correlations affect them.
They are not uncertainties on a clean background measurement. Malformed or
unpaired raw/smoothed files raise an error rather than silently disappearing.

The residual is raw minus the saved robust cubic-spline background fit. Default
smoothing scales are 2% (PRISM), 20% (M), or 40% (H) of each measured wavelength
span; the chart reports the actual scale in microns for each spectrum.
Robust scatter describes typical residual structure while resisting spikes.
RMS is more sensitive to large excursions and offsets. Adjacent-bin noise
emphasizes short-scale fluctuations but correlated neighboring bins can reduce
it. Before interpreting these as random-noise comparisons, use consistent
absolute smoothing scales and reviewed line-free regions. These charts do not
automatically select line-free regions.

## Estimate sky from the fixed slits

### Use the reviewed smooth background

First [inspect the fixed-slit diagnostics](../diagnostics/README.md), edit the
slit choices if needed, and rerun them. This matters because always-open slits
can contain sources, and smooth spatial gradients can trigger false detections.
As a provisional criterion, consider rejecting backgrounds with masked spatial
non-flatness above approximately 8%; this requires further testing and is not
an automatic cut. See the diagnostic guide for the initial comparison and limitations.
The black spectrum is saved as `backgrounds/FS/<group>/GRATING_FILTER_smoothed_bkg.csv`
in MJy/sr, including explicitly marked estimates through chip gaps.

In the LEGGOS driver, `run_bgsub=True, background_source='FS'` selects this
saved curve; `runfs_background=True` is equivalent. Set `runfs_gradients=False`
to reuse a reviewed CSV without regenerating it. Subtraction is off by default.
The LEGGOS wrapper checks exposure headers per target/grating/filter. For one
epoch, the curve is subtracted directly from the saved cube. For multiple
epochs, separate `FS/<date-obs>/diagnostics/` curves are applied to their
respective exposures before cube combination. The unsubtracted cube is
retained and reused. Missing CSVs cause an error; wavelengths outside coverage
are flagged or the cube is withheld. Source paths and hashes are recorded so
the subtraction can be reproduced. Fitted-background uncertainty is not yet
estimated and is not added to science ERR.

Python callers can supply `diagnostic_spectra_dir=...` to
`build_subtracted_cube`. This selects the saved curve instead of recomputing
sky from per-exposure slits.

Background measurement is independent of its application. `subtract_cube_background`
accepts an estimate dictionary on the exact saved cube wavelength grid;
`build_subtracted_cube` also accepts `epoch_by_file` and a
`background_provider(grating, filter, wavelength_um, epoch)` callable.
The LEGGOS `run_pipeline` accepts the same provider when background application
is enabled, bypassing FS CSV lookup. The provider returns `wavelength`,
`brightness` (MJy/sr), `uncertainty`, `n_slits`, `n_rows` arrays and a `used`
list of provenance dictionaries (with a `slit` label for detector reporting).
These quantities describe the supplied spectrum; they do not require FS
measurement. Supply NaN uncertainty when it is unknown. Cube subtraction
requires only `wavelength`, `brightness`, and `used`. See the
[epoch workflow](../pipeline/README.md#build-leggos-background-subtracted-cubes).
Both dedicated-IFU and saved-FS subtraction write `BGSUB` products. Their primary
FITS headers record `BGSOURCE` (`FS`, `IFU`, `SUPPLIED` or `MIXED`) and `BGFILE`
(the CSV path, or `MULTIPLE` with paths in HISTORY).
The legacy single expected-background file cannot be used for a
multi-epoch combination: supply an explicit epoch provider instead.

### Measure separate per-exposure backgrounds

`fs_background.py` estimates contemporaneous sky surface brightness from
calibrated fixed-slit S2D pixels. It can exclude slits with detected sources,
checks exposure and wavelength-configuration matches, and tracks wavelength
coverage. It subtracts the estimated spectrum from calibrated IFU data before
combining exposures into a cube.

```python
from nirspec_ninja.subtract_background.fs_background import estimate_background, build_subtracted_cube
```

Use this method when the fixed slits provide a suitable sky measurement.
Background statistical errors are approximate and are not added to science
ERR because the estimate is shared by many science pixels.

See [fixed-slit source detection](../fixed_slit/README.md) for source screening.

## Subtract a supplied sky spectrum

`exp_bg_sub` interpolates an expected-background spectrum onto an existing
IFU cube's wavelength grid and subtracts it.

```python
from nirspec_ninja.subtract_background.subtraction import exp_bg_sub
exp_bg_sub("science_s3d.fits", "target_background.txt", "subtracted_s3d.fits")
```

## Exploratory brightness masking within science IFU cubes

Use this third method when a science cube contains blank sky. It measures a
spatial median spectrum after source masking, with the same coverage cuts,
MJy/sr units and smoothing as the dedicated IFU method. It does not subtract
anything or join the FS/dedicated comparison automatically.

```bash
python -m nirspec_ninja.subtract_background.source_free_background \
  ~/AI_experiments/Scratch/Level3_SGAS1050_NOBG_NIRCAMALIGN_XY0p1_*_s3d.fits
```

The source finder subtracts each plane's spatial median and collapses the
residual cube into a full-range median image and 16 wavelength-index band
median images. Positive contrast above 4 spatial MAD scatter units in any
image is masked, then expanded by two pixels in all eight directions. These
are provisional contrast criteria, not calibrated detection significances.
The two strongest emission lines are also found automatically in a spatial
95th-percentile spectrum (to suppress isolated bad spaxels while retaining
source emission). A 31-channel running median removes its continuum; peaks
must exceed five times the robust adjacent-difference noise in height and
prominence. Lines are ranked by prominence times FWHM, with nonoverlapping
windows extending 1.5 FWHM on either side (at least two channels).
Each line image has a per-spaxel median continuum removed using neighboring
sidebands. Both individual line images and their equal-weight mean contribute
to the mask alongside the white-light and band images. Fewer than two lines
are used if significant peaks with valid sidebands cannot be found.
Adjust `--threshold`, `--bands` and `--padding` after examining the diagnostic.
The union mask applies at every wavelength. `--spatial-mask sky.npy` can further
restrict the sky using a boolean `(y, x)` inclusion mask (True means allowed).
Existing selection files are read without modification.

Each input gets a separate `<cube-stem>_source_free_background/` directory,
with the existing raw/smoothed CSV schema, spatial scatter and per-wavelength
counts, provenance, saved source-exclusion and final sky-inclusion `.npy` masks,
and PNG diagnostics. The source-mask diagnostic shows the image before masking,
excluded and retained pixels, detection contrast, and raw/smoothed spectrum.
It also shows the combined emission-line image and the automatically selected
wavelength windows. The line image is saved as `_emission_line_image.npy`;
selected wavelengths and detection settings are recorded in provenance.
The contrast panel is black and white, saturated at the masking threshold;
the line image uses black and white from zero to its 95th absolute percentile.
The additional standard diagnostic shows spatial residuals after masking.
The command fails if a measured plane retains fewer than three sky spaxels
or less than `--min-sky-fraction` (default 0.2) of its valid interior pixels.

Review the mask and spectra before use: diffuse emission, source wings and
lines with different spatial distributions can escape the masks. Sources
covering much less than 5% of the field can be missed by line selection. Large
sources can bias the spatial baseline and scatter. A field with no blank sky
requires another method. Spatial scatter is not a statistical uncertainty;
resampling correlations and masking systematics are not estimated. Input cubes
are unchanged. Keep these provisional products separate from dedicated sky
CSV directories to avoid confusing exploratory measurements with dedicated sky.

## Propose regions far from bright IFU emission

`distant_sky.py` proposes candidate background regions by angular distance from
bright white-light and continuum-subtracted line emission. This addresses the
[contamination investigation](backgrounds_from_IFU_contam_investigation_report.md):
passing a brightness mask alone does not establish clean sky.

```bash
python -m nirspec_ninja.subtract_background.distant_sky \
  ~/AI_experiments/Scratch/Level3_SGAS1050_NOBG_NIRCAMALIGN_XY0p1_*_s3d.fits
```

The saved celestial WCS supplies angular distances, independent of the rotated
L3 array axes. For each disconnected coverage footprint, the code identifies
supported bright structures in the white-light and two line images (threshold
4, connected support of at least three spaxels). Bands do not define the
bright-emission distance reference, since isolated band detections can be
artifacts, but all three methods still exclude pixels from consideration.
The standard two-layer perimeter cut applies. Candidate pixels also need at
least 80% of the best spectral coverage in their pointing.

The algorithm ranks local distance maxima, then grows connected patches by
adding the most distant neighboring pixels first. Defaults are two separate
50-pixel patches per pointing; `--pixels` and `--per-pointing` control the
area/separation tradeoff. Regions are kept apart by two layers of pixels. A
pointing without a supported bright reference receives no candidate rather
than an infinite-distance ranking. Footprints that overlap in a combined cube
are treated as one component; this method does not recover individual exposure
or pointing boundaries in that case.

Outputs go to `<cube-stem>_distant_sky_candidates/`, separately from prior
measurements and user annotations. They include white-light and line images,
a distance map, candidate boundaries, and separate raw/smoothed spatial-median
spectra, plus a combined spectrum from the median of all retained candidate
pixels pooled at each wavelength. `--line-markers` accepts observed wavelengths
in microns to mark in every spectrum panel; by default the automatically
selected line centers are marked. Selection JSON records each patch's minimum/median/maximum separation,
settings and paths; masks and distance maps are also saved. Candidate spectra
use the existing CSV schemas and smoothing. L3 spaxels, not original detector
pixels, supply the measurements. Remaining target-line residuals require
review; there is no universal distance within this small IFU that guarantees
an uncontaminated background.


## Peripheral IFU outputs and standalone batch processing

LEGGOS automatically measures peripheral IFU spectra after science cube
production (including reused NOBG cubes) and compares available methods.
The FS-only launcher also refreshes the comparison when saved science cubes
exist. Dedicated sky pointings are measured as **dedicated IFU pointing**;
they do not receive a peripheral science-field measurement. Measurement and
comparison do not alter the configured background subtraction method.

For every science cube, the authoritative pooled spectra are saved at:

```text
<target>/backgrounds/peripheral_IFU/<cube-stem>/
    GRATING_FILTER_median_bkg.csv
    GRATING_FILTER_smoothed_bkg.csv
    GRATING_FILTER_spatial_stats.csv
    GRATING_FILTER_smoothed_bkg.json
    GRATING_FILTER_peripheral_IFU_diagnostics.png
    measurement.json
    regions/       # candidate masks, selection metadata and individual spectra
```

The main diagnostic shows white light, continuum-subtracted emission lines,
IFU outlines, the distance ranking, selected regions, each candidate's raw and
smoothed spectrum, and the pooled spectrum. Distances and pixel counts are
shown. Automatically selected emission-line centers are marked. A no-candidate
field is reported as unavailable; it is never replaced by a full-field median.
Measurements are reused when the input cube and settings have not changed and
all published products still exist. All three methods retain the existing
spectral CSV column names and units.

To process **all PIDs with saved science NOBG cubes** under one reduction root,
without Detector1, Spec2, cube building or subtraction:

```bash
python -m nirspec_ninja.pipeline.background_diagnostics \
  --output-root ~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p
```

There is no PID filter. Dedicated sky directories are excluded from peripheral
measurement, but their spectra are added to comparisons where available. Missing
dedicated CSVs are measured from existing NOBG sky cubes; saved dedicated CSVs
are reused. `--comparison-only` measures nothing.
Nested combined cubes are included. `--dry-run` lists targets without writing;
`--comparison-only` reuses saved spectra; `--measure-only` omits comparisons.
`--targets SGAS1050 OTHER_TARGET` limits the run. A batch summary is saved as
`background_methods_summary.json`; failures are recorded while other targets
continue, and the command exits with an error if any target failed.

Selection is tunable in all LEGGOS launchers and this standalone batch command:

| Option | Default | Meaning |
|---|---:|---|
| `--peripheral-pixels` | 50 | Retained spatial pixels per patch |
| `--peripheral-regions` | 2 | Patches per disconnected pointing footprint |
| `--peripheral-min-distance` | 0 | Optional minimum separation from bright emission, in arcsec |

Fifty pixels is a provisional area choice, not an optimized scientific cut.
There is no fixed source-separation threshold by default: patches grow around
the most distant local maxima until they contain the requested number of pixels.
Smaller patches generally favor greater minimum separation but noisier spectra.
At 0.1 arcsec sampling, 50 pixels occupy approximately 0.5 square arcsec; at
other scales the same pixel count corresponds to a different angular area.
A minimum-distance cut can withhold candidates if insufficient pixels remain.
Python `run_pipeline` uses `peripheral_ifu_pixels`,
`peripheral_ifu_regions_per_pointing`, and `peripheral_ifu_min_distance_arcsec`;
`run_background_diagnostics=False` disables this additional measurement stage.
Smoothing is controlled by the existing `--prism-smoothing`, `--Hsmoothing`,
and `--Msmoothing` arguments. These affect fits and residual-noise comparisons,
not the geometric region selection.

## Experimental equal FS + dedicated IFU background

This experiment tests whether combining the reviewed FS pool with dedicated IFU
sky permits less smoothing and exposes differences between the methods. It
reads existing raw measurements, writes separate products, and does not apply
background subtraction or change selections.

From the repository, using the JWST Python environment (tcsh):

```tcsh
set jwstpython = ~/AI_experiments/References_and_Tools/JWSTDP-3.0.0-10-py314-macos-arm64/bin/python
setenv PYTHONPATH "$cwd/src"
$jwstpython scripts/try_combined_backgrounds.py --output-root /path/to/Reduced_v3.0p
```

The runner selects the existing S1241/J1241+2219/WAZ directory and SUNBURST.
Use `--targets J1241+2219 SUNBURST` to specify directory names explicitly.
Saved, current FS pools (`backgrounds/pooling.json`) and dedicated IFU raw
spectra are required. Missing or stale inputs raise an error. The dedicated
spectrum (preferring 0.1 arcsec sampling) is shared across science pointings;
existing FS groups remain separate.

Each raw FS pool and raw dedicated IFU spectrum get half the weight where both
are measured, before spline smoothing. Where only one is measured it gets all
the weight; neither is extrapolated or interpolated across raw gaps for the
combination. Alignment uses the existing coarsest-input union grid. There is no
noise model, fitted offset, scaling correction, or inverse-variance weighting.

Products are written beneath each science target:

```text
backgrounds/experimental_FS_dedicated/<FS-pool>/smoothing_<factor>x/
    GRATING_FILTER_median_bkg.csv
    GRATING_FILTER_smoothed_bkg.csv
    GRATING_FILTER_components.csv
    GRATING_FILTER_smoothed_bkg.json
    GRATING_FILTER_diagnostics.png
```

The established raw/smoothed CSV schemas and MJy/sr units are preserved. The new
components CSV records both aligned raw spectra and their actual weights; JSON
records input hashes, weighting and smoothing. PNG panels show raw spectra,
matched-scale fits, and raw FS minus dedicated IFU. FS is black, dedicated IFU
red, and the blend blue. The blend label denotes the nominal equal weights;
check the components CSV for single-method coverage.

By default the runner tries smoothing factors 1, 0.5 and 0.25. The base scale is
the standard grating fraction (PRISM 0.02, M 0.2, H 0.4) of the common measured
wavelength span. Each panel uses that same absolute scale for both methods and
the blend. Override with `--smoothing-factors 1 0.5`. Smaller scales are an
experiment, not an established optimum. Shared systematics need not improve,
and halving the smoothing scale is not a prediction of the SNR gain. Spline
estimates through missing combined coverage retain the `interpolated` flag.

## FS_200

LEGGOS measures `FS_200` by default alongside the other background methods,
using only S200A1 and S200A2. This also runs when IFU cubes are unavailable
or comparison plotting is disabled.
Reviewed usable measurements from these two slits are selected before the
existing equal-weight pooling and smoothing. S200B1, S400A1 and S1600A1
never contribute. If neither allowed slit is usable, the method is unavailable.

Select `background_source='FS_200'` in `run_pipeline`, or
`--background-source FS_200` with `leggos_targets` or `combined_cubes`.
Corrected cubes use `BGSUB_FS_200` and `BGSOURCE=FS_200`.
Preparing FS variants also adds this method to background comparisons:
`backgrounds/comparison_FS_200/<episode>/` contains science-only estimates;
`backgrounds/FS_200/pooled/<episode>/` contains subtraction estimates,
including eligible dedicated-sky measurements from the same two slits.
Existing reviewed slit selections still apply.

Comparison PNGs show FS_200, peripheral IFU and dedicated IFU by default,
where available. Add `--include-other-fs` to `background_diagnostics`,
`regenerate_background_comparisons`, `compare_backgrounds`, `leggos_fs`, or
`leggos_targets` to also show FS and FS_no1600 curves and table columns.
Python callers can pass `include_other_fs=True` to `compare_methods`,
`refresh_background_diagnostics`, or `run_pipeline`.
All measured methods remain in the saved comparison fits and noise-metric CSVs.
