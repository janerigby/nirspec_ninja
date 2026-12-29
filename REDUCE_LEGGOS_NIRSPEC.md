# How to reduce the LEGGOS NIRSpec data

We reduce the LEGGOS NIRSpec IFU observations to measure spatially resolved
spectra with the sky background removed. This guide uses the JWST pipeline and
[nirspec_ninja](https://github.com/janerigby/nirspec_ninja) to calibrate exposures,
prepare reviewed backgrounds, and produce unsubtracted and background-subtracted cubes.

For additional programs, including WAZ (02566) and Sunburst (02555), see
[additional IFU datasets](docs/ADDITIONAL_IFU_DATASETS.md). Existing LEGGOS
astrometric corrections remain active for future reductions of those targets.

The basic sequence is **download data → reduce and calibrate → review sky-slit choices → prepare backgrounds → review subtraction methods → subtract backgrounds**.

For existing reductions whose slit choices are already reviewed, start with
[background preparation and readiness](#prepare-all-backgrounds-and-check-readiness).
One command updates the available background methods and shared pools, then
reports which targets are ready. Routine pool updates preserve your selection
table and existing measurement settings.


## 1. Install the STScI JWST pipeline (currently v3.0.0)

You need to install the JWST pipeline.  Start at the
[STScI JWST pipeline documentation](https://jwst-pipeline.readthedocs.io/) and its
installation instructions. You will need a terminal and Git; the environment
creation example below also requires a working Conda installation. The shell
commands throughout this guide use tcsh. If Conda is not already
initialized for your shell, run `conda init tcsh`, then open a new terminal
before continuing.

Jane recommends this approach to install.  The pipeline has official release "builds", currently twice a year.
Select the build you want (usually the latest stable build).  Then, get the appropriate yaml configuration file  [from this directory](https://ssb.stsci.edu/stasis/releases/jwst/), by clicking the release you want, then delivery/, then the  YAML file that's appropriate for your computer.   You can download the YAML file, or just copy its URL. 

The example below uses  **jwst pipeline version 3.0.0.** The Clean Flicker Noise bug fixes
were tested against that release. Although the driver accepts newer versions,
its patch tools are specific to the tested 3.0.0 code; do not assume another v3
release is interchangeable. See the [patch documentation](src/nirspec_ninja/pipeline/patches/README.md).

Here's an example, for version 3 of the pipeline, and an Apple Silicon mac:
```tcsh
conda env create --name leggos-jwst3 --file \
  https://ssb.stsci.edu/stasis/releases/jwst/JWSTDP-3.0.0/delivery/latest-py314-macos-arm64.yml
conda activate leggos-jwst3
```


Check the interpreter and pipeline version:

```tcsh
python -c "import sys, jwst; print(sys.executable); print(jwst.__version__)"
```

Confirm that this reports the intended environment and `3.0.0`. Activate that
same environment in every new terminal before running the commands below.

## 2. Get and install nirspec_ninja

nirspec_ninja is a python repo of useful tools for reducing LEGGOS and other datasets.  You'll need it.   Clone the repository into a directory where you keep software:

```tcsh
mkdir -p "$HOME/software"
cd "$HOME/software"
git clone https://github.com/janerigby/nirspec_ninja.git
cd nirspec_ninja
python -m pip install --no-deps --no-build-isolation -e .
python -m pip check
```

The editable installation (`-e`) uses this checkout directly. `--no-deps` keeps
pip from upgrading the STScI environment's scientific packages. If `pip check`
reports missing dependencies, resolve those in this environment before reducing;
this command intentionally does not install missing dependencies for you. The
package requirements are listed in [pyproject.toml](pyproject.toml).

```tcsh
python -c "import nirspec_ninja; print(nirspec_ninja.__file__)"
```

This should point into your checkout.

For optional JBT predicted-background overlays, install the optional package if
it is not already present:

```tcsh
python -m pip install jwst-backgrounds
```

JBT means the JWST Backgrounds Tool; its prediction is a comparison curve, not
the measured fixed-slit spectrum used for subtraction. You can instead use
`--no-jbt` when regenerating the diagnostic plots.

## 3. Choose your data directories and configure the reference cache

The shell examples below use **tcsh**. Set these variables to real paths
on your computer; these are examples, not required locations:

```tcsh
setenv RAW_ROOT "$HOME/SCIENCE/JWST_Data/LEGGOS/Raw_LEGGOS"
setenv REDUCED_ROOT "$HOME/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p"
setenv FINDER_ROOT "$HOME/SCIENCE/JWST_Data/LEGGOS/Aperture_placement"
mkdir -p "$RAW_ROOT" "$REDUCED_ROOT" "$FINDER_ROOT"
```

`RAW_ROOT` contains downloaded ramps. `REDUCED_ROOT` contains the reduction
products. Keep their roles separate: the downloader's `--output-root` is the
raw-data destination; the reduction launcher's `--output-root` is the calibrated
product destination.

There are still machine-specific defaults near the top of
[src/nirspec_ninja/pipeline/leggos.py](src/nirspec_ninja/pipeline/leggos.py).
Before the first reduction, edit these in your checkout:

- `dir_calib`: a writable parent directory for calibration reference files. The
  driver sets `CRDS_PATH` to `<dir_calib>/crds_cache/jwst_ops`.
- `dir_outputdata`: your chosen reduction root. This also sets the location of
  `ifu_geometry_cache_dir` when the module is imported. Set it even if you plan
  to supply `--output-root`, so the geometry cache goes to the intended disk.

Use full path strings, rather than a literal `~`, in those Python settings.
An example configuration, to adapt to your username and disks, is:

```python
dir_calib = "/path/to/LEGGOS/Ref_files/"
dir_outputdata = "/path/to/LEGGOS/Reduced_v3.0p/"
```

CRDS supplies the reference files that turn detector measurements into calibrated
spectra. The driver sets the CRDS server and defaults to `jwst_1584.pmap`,
preserving an explicit shell `CRDS_CONTEXT`. Preflight uses that context. It downloads required
references before the parallel Detector1/Spec2 jobs. Allow internet access and
space for that cache, and retain the printed context with your reduction logs.
Setting `CRDS_PATH` in your shell alone does not override the driver's setting.

## 4. Download the raw NIRSpec data for both programs

LEGGOS uses programs **03843 and 04125**. Use the package downloader to retrieve
level-1 `*_uncal.fits` ramps from MAST:

```tcsh
python -m nirspec_ninja.archive.MAST_download_PID 03843 04125 \
  --source MAST --instrument nirspec --output-root "$RAW_ROOT"
```

This queries MAST and organizes files by PID and archive target name. It selects
NIRSpec products, not NIRCam imaging. For public AWS downloads, replace
`--source MAST` with `--source AWS`; that route additionally requires `boto3`.
See [download options](src/nirspec_ninja/archive/TOOLS.md).

The reduction launcher expects a layout like:

```text
Raw_LEGGOS/
  PID03843/
    SGAS1110-IFU-POS1/
      ..._uncal.fits
    SGAS1110-IFU-POS2/
      ..._uncal.fits
  PID04125/
    COSMIC.EYE/
      ..._uncal.fits
    ...
```

The downloader derives directory names from archive target names; the tree above
illustrates the expected structure, not a guaranteed complete archive listing.
Preserve separate position directories. The launcher accepts new target names and recognizes existing LEGGOS names
with position suffixes. Do not combine positions
just to make a command run.

## 5. Check the full-reduction jobs before starting

```tcsh
python -m nirspec_ninja.pipeline.leggos_targets \
  --input-root "$RAW_ROOT" --output-root "$REDUCED_ROOT" --dry-run
```

Check every input-to-output mapping. Output target/position directories are flat
under `REDUCED_ROOT`, without an intervening PID directory. All PID directories
under `RAW_ROOT` are selected by default; use `--pids 03843 04125` to restrict
the run to the original LEGGOS programs. Every selected
PID directory must exist and contain target directories with UNCAL files.

This dry run checks target discovery and prints jobs; it is not a complete
calibration-reference or scientific-quality check.

## 6. Calibrate the data and build cubes before background subtraction

**This is a real reduction, not a dry run.** `--skip-background-subtraction` runs Detector1,
Spec2, Spec3, and fixed-slit extraction/diagnostics, but skips applying the
background subtraction. You get calibrated exposures, unsubtracted IFU cubes,
fixed-slit spectra, and candidate background fits to inspect. Review the sky-slit
choices in steps 7–9, then apply the reviewed backgrounds in step 10 without
repeating Detector1 or Spec2. Only `--dry-run` previews jobs without running them.

For all programs under `RAW_ROOT` (optionally filter with `--pids 03843 04125`):

```tcsh
python -u -m nirspec_ninja.pipeline.leggos_targets \
  --input-root "$RAW_ROOT" --output-root "$REDUCED_ROOT" --cores 6 --skip-background-subtraction
```

For a single-program example, see [both pointings in PID09359](docs/ADDITIONAL_IFU_DATASETS.md#example-both-pointings-in-pid09359).

### What the initial reduction runs

`-u` makes Python print progress without output buffering. Six Detector1/Spec2
workers are the default; lower `--cores` if memory is limited. Targets are
processed sequentially; exposures within those stages run in parallel. Spec3
also has internal parallelism (adaptive trace modeling uses half the available
cores), so `--cores` is not a global CPU limit.

The initial run does the following:

1. **Detector1:** calibrates the raw ramps to count-rate images and applies the
   configured 1/f-noise cleaning. LEGGOS installs and verifies its combined
   Clean Flicker Noise correction in the cleaning worker; a separate manual
   patch-install step is not part of this sequence.
2. **Spec2:** calibrates individual IFU exposures. A separate fixed-slit branch
   processes the always-open slits from the same observations.
3. **Spec3:** combines exposures into IFU cubes and fixed-slit spectra. The
   full-target launcher requests 0.1-arcsecond IFU spatial pixels.
4. **Fixed-slit extraction/diagnostics:** extracts slit spectra and writes plots,
   slit-selection starter tables, and candidate fitted backgrounds.
5. **Discrete-source extraction (on by default):** extracts detected continuum
   sources from the original fixed-slit CAL exposures into separate source products.
   Use `--no-fs-sources` with the full-target launcher to skip this stage.

Keep `--skip-background-subtraction` for the first pass on a new target. Without it, the driver
requests background subtraction (fixed slits by default for ordinary new targets),
using saved sky selections, and can stop for review after preparation. The first
pass provides unsubtracted reference products for checking the later subtraction.
The code contains LEGGOS-specific
astrometric offsets and cube geometry in `dataset_settings.py`; new targets
use pipeline astrometry and automatic footprints. Dedicated backgrounds are
calibrated separately into `L2b/bkg` by default. Sky-only directories also
produce IFU cubes in `L3/` and fixed-slit reductions in `FS/`, using their
background CALs and RATEs without changing the FITS background flags.

The main products are IFU CAL exposures in `L2b/sci/`, unsubtracted cubes
in `L3/`, and pointing-specific fixed-slit products in `FS/pointings/<id>/`.
Reviewed local backgrounds and slit choices live in `backgrounds/FS/<group-id>/`.
See step 11 for the final product locations.

The pipeline reference covers [pointing and background groups](src/nirspec_ninja/pipeline/README.md#leggos-pointing-and-background-groups),
[rebuilding the fixed-slit branch](src/nirspec_ninja/pipeline/README.md#rebuild-the-leggos-fixed-slit-branch),
and [running discrete-source extraction separately](src/nirspec_ninja/pipeline/README.md#extract-leggos-fixed-slit-sources).
Use those procedures when reprocessing existing reductions; continue below for
the first review.

### Review adaptive trace plots after cube construction

Inspect the automatically generated five-panel IFU slice PNGs in
`diagnostics/adaptive_trace/` beside the saved Spec3 intermediate FITS files.
They show the interpolated data, spline model, residuals, combined image and
change from interpolation alone. Look for poor trace fits or unexpected
corrections around continuum traces and emission lines, then check the final
cube spectra for remaining wiggles. These intermediate plots alone do not
establish flux conservation or the absence of cube artifacts.

See [the illustrated adaptive trace guide](src/nirspec_ninja/diagnostics/DIAGNOSING_ADAPTIVE_TRACE_METHOD.md)
for interpretation and [plotting existing intermediates](src/nirspec_ninja/diagnostics/README.md#inspect-adaptive-trace-modeling).
Review these plots before deleting the trace intermediates.

### Diagnostic review checklist

| When | Plots to inspect | Main question |
| --- | --- | --- |
| After initial cube construction | Adaptive trace slice plots, beside Spec3 intermediates in `diagnostics/adaptive_trace/` | Are trace fits and corrections sensible, and do final spectra retain wiggles? |
| Before choosing FS slits | Finder charts (step 7) and `backgrounds/FS/<group-id>/L2_L3_spatial_gradients_<GRATING>.png` (steps 8–9) | Which slits are uncontaminated, and does the fitted sky follow their spectra? |
| Before choosing peripheral IFU | `backgrounds/peripheral_IFU/<cube-stem>/*_peripheral_IFU_diagnostics.png` | Do selected patches avoid target light, and do their spectra agree? |
| Before choosing dedicated IFU | `backgrounds/dedicated_IFU/<sky-target>/<cube-stem>/*_diagnostics.png` | Is the sky spatially uniform, and does its fit follow the measured spectrum? |
| After background preparation | `<family>/backgrounds/comparisons/<epoch>/*_background_methods_comparison.png` | Do available methods agree over their common measured coverage? |
| After subtraction | NOBG and BGSUB cube images and spectra in the same regions (step 11) | Is the applied background level and wavelength coverage consistent with the adopted sky estimate? |

Paths are relative to the target directory unless marked `<family>`.
See the relevant steps below for generation commands and scientific cautions.

## 7. Make finder charts to identify contaminated fixed slits

Human inspection matters: the LEGGOS lensing-cluster fields are crowded, and an always-open fixed
slit can contain a galaxy or star instead of clean sky.


Use an actual NIRSpec exposure for pointing information and, when available, a
NIRCam image with celestial WCS as the background. Adapted from Jane's diary:

```tcsh
python -m nirspec_ninja.finder.nirspec_finder \
  "$REDUCED_ROOT/COSMIC.EYE/L2a/sci/jw04125018001_02101_00001_nrs1_rate.fits" \
  --image /path/to/cosmiceye-jw04125-o017_t039_nircam_clear-f150w_i2d_sci.fits \
  --output "$FINDER_ROOT/cosmiceye_G235M_finder.png" --regions --FSzoom
```

Replace the exposure and imaging paths with files you actually have. The diary's
NIRCam filename is an existing-image example; this guide does not download that
particular mosaic. `--regions` also writes DS9 regions, and `--FSzoom` centers the
view on the IFU and nearby fixed slits. Without `--image`, the finder retrieves
WISE W1 imagery, which may be too coarse to identify contamination in crowded
cluster fields. See [finder inputs and options](src/nirspec_ninja/finder/README.md).

Make charts for the relevant pointings/configurations. A single exposure's chart
does not reconstruct all dithers. In Jane's SGAS2111 example, the finder suggested
that S200A2 was compromised for both PRISM and the grating; treat this as an
inspection example, not a universal slit exclusion.

## 8. Review the fixed-slit plots and select sky slits

For every target or position, open:

```text
<REDUCED_ROOT>/<target-or-position>/backgrounds/FS/<group-id>/L2_L3_spatial_gradients_<GRATING>.png
```

Compare the spatial profiles and individual spectra with the finder and S2Ds.
The rightmost plot shows unsmoothed individual slit spectra and the fitted black
median background. Its y-range follows the black curve, so extreme individual
spectra may extend outside the panel. The purple JBT prediction is a comparison.

Edit `backgrounds/FS/<group-id>/FS_bkg_override.txt`, beside the
plot. Existing canonical choices are preserved; new groups without previous choices
start at `1`, which requires review. Choices are per pointing/slit within the
group, which has one grating/filter configuration:

| Value | Effect on the background fit |
| --- | --- |
| `1` | Include the slit, excluding fitted source rows. |
| `0` | Exclude the slit; keep its diagnostic plots and extracted products. |
| `-1` | Include otherwise valid rows without source masking; use only after checking that a detected trace is spurious. |

For example, the first pointing below uses S200A2 and S200A1; the second
uses S400A1 with source masking and S1600A1 without source masking:

```text
pointing_id S200A2 S400A1 S1600A1 S200A1
<pointing-a-id> 1 0 0 1
<pointing-b-id> 0 1 -1 0
```

Keep the generated header and exact pointing IDs for your actual data.
Ordinary pixel, edge, and gap masks still apply to `-1`. Review separate position
directories separately. No slit is automatically proven suitable by its starter
value or by a small spatial non-flatness score.

## 9. Refit the selected fixed-slit backgrounds

After changing slit choices, refit the local measurements and inspect their
updated diagnostic plots. This uses existing fixed-slit S2Ds:

```tcsh
python -u -m nirspec_ninja.diagnostics.rerun_leggos_gradients \
  --root "$REDUCED_ROOT"
```

For one object, add `--targets SGAS2111` (use its actual directory name).
Override files are always used.

Smoothing is independently controlled for each disperser family. All three
options take **fractions of the measured wavelength span**, not microns:

| Option | Default | Meaning |
| --- | --- | --- |
| `--prism-smoothing` | `0.02` | 2% of the PRISM span |
| `--Hsmoothing` | `0.4` | 40% of an H-grating span |
| `--Msmoothing` | `0.2` | 20% of an M-grating span |

```tcsh
python -u -m nirspec_ninja.diagnostics.rerun_leggos_gradients --root "$REDUCED_ROOT" --prism-smoothing 0.02 --Hsmoothing 0.4 --Msmoothing 0.2
```

These options also work on `leggos_fs` and `leggos_targets`; those reduction and
local-refitting commands use the listed defaults when options are omitted.
Routine background preparation instead retains existing settings unless you
explicitly override them. For full PRISM coverage, 2% is about 0.094 μm.
Fractions must be in `(0, 1]`. The span includes intervening chip gaps.

For example, an H-grating background with a measured span of 1.5 μm uses a
0.6 μm smoothing scale at the default `--Hsmoothing 0.4`. Increase that fraction
for stronger smoothing without changing the M or PRISM settings. These controls
fit the shared background only; discrete-source continuum smoothing has separate
settings. See the [pipeline smoothing reference](src/nirspec_ninja/pipeline/README.md#background-smoothing-options).

At each wavelength, the estimate takes a spatial median within each selected
slit, then an equal-weight median across slits. A robust cubic smoothing spline
fits that combined median; the individual plotted spectra stay unsmoothed.
Smaller smoothing fractions preserve finer structure; inspect the fit for each object.
Dashed black segments indicate inferred gaps; there is no extrapolation beyond
measured wavelength coverage.

Group plots, trace metadata, fitted CSVs and slit selections live together in
`backgrounds/FS/<group-id>/`. Shared subtraction pools are prepared separately
at the family directory, using the same reviewed pointing/slit measurements.
Diagnostic products include:

- `GRATING_FILTER_smoothed_bkg.csv`: fitted black curve in MJy/sr, used for
  subtraction; columns are `wavelength_um,median_bkg_MJy_sr,interpolated`.
- `GRATING_FILTER_median_bkg.csv`: unsmoothed combined median.
- Matching fitted-curve JSON sidecars and `diagnostic_settings.json`: settings
  and provenance, including smoothing and slit choices.

Examples are `PRISM_CLEAR_smoothed_bkg.csv` and
`G235H_F170LP_smoothed_bkg.csv`. Editing the selection table alone does not change
these curves: rerun this step and review the updated plots before subtracting.

### Prepare all backgrounds and check readiness

After reviewing the local FS fits, run this command from any directory:

```tcsh
python -u -m nirspec_ninja.pipeline.prepare_backgrounds \
  --output-root "$REDUCED_ROOT"
```

Preparation measures missing or stale peripheral and dedicated IFU backgrounds,
updates shared pools once per family, and validates your selected methods.
It uses existing CALs, reviewed slit choices, S2Ds and saved single-epoch NOBG
measurement cubes; missing inputs are reported rather than rebuilt.

Read the printed `READY`/`BLOCKED` results and `background_readiness.json`.
Resolve blockers for the selected method before subtraction. Existing choices
and measurement settings are preserved unless explicitly overridden.
Use `--targets NAME ...` to limit the requested targets or `--dry-run` for
read-only validation. Comparison plotting failures are reported separately
and do not block an otherwise valid subtraction.

See [Prepare backgrounds for subtraction](docs/PREPARE_BACKGROUNDS.md) for
saved-spectrum reuse, forced rebuilding, parameter overrides and publication
safeguards.

### Background-method comparisons

Preparation generates comparisons by default for FS_200 (black), peripheral IFU
(green) and dedicated IFU sky (red), where available. At least two methods are
needed; otherwise comparison generation is skipped. Use `--no-plots` to skip
comparisons explicitly.
Comparison fits use matched smoothing without changing subtraction spectra.
Inspect the plots and metrics under `<family>/backgrounds/comparisons/<epoch>/`.

See [background comparisons](docs/PREPARE_BACKGROUNDS.md#compare-background-methods)
for saved-spectrum comparisons, plot-only regeneration and smoothing controls.

## 10. Choose the method and subtract backgrounds

Review the root-level `background_selection.csv` created by preparation. Keep
the target, epoch, grating, filter and assignment identifiers; edit only `method`
for standard backgrounds. The code resolves the corresponding file automatically.

| Method | Spectrum used for subtraction |
| --- | --- |
| `DEDICATED_IFU` | Contemporaneous dedicated IFU sky. |
| `PERIPHERAL_IFU` | Saved peripheral spectrum from the science IFU field. |
| `FS` | Reviewed fixed-slit measurements. |
| `FS_no1600` | Reviewed FS measurements excluding S1600A1. |
| `FS_200` | Reviewed S200A1 and S200A2 measurements only. |
| `USER_SUPPLIED` | The spectrum specified in the optional final `user_background` column. |

Leave `user_background` blank for standard methods. For a custom background,
see [file requirements](docs/BACKGROUND_SELECTION.md#select-and-review-backgrounds).

By default, the pipeline gets the background from dedicated IFU sky pointings
when available, and otherwise the fixed slits. Other options are user-selectable,
including peripheral IFU, other combinations of fixed slits, and a user-supplied
background.

Before choosing peripheral IFU, inspect the diagnostic PNG's patch locations
for diffuse target light and compare the individual spectra.
For dedicated IFU sky, inspect the diagnostic PNG's residual
map, x/y gradients and measured-versus-fitted spectrum for contamination,
spatial structure or a poor fit.

After editing methods, rerun preparation to validate every choice. Resolve all
selected-method blockers. A read-only check is:

```tcsh
python -u -m nirspec_ninja.pipeline.prepare_backgrounds \
  --output-root "$REDUCED_ROOT" --dry-run
```

Then perform science subtraction:

```tcsh
python -u -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT"
```

See the [cube-building reference](src/nirspec_ninja/pipeline/README.md#build-leggos-background-subtracted-cubes)
to select individual targets or different spatial pixel scales.

The launcher discovers science reductions from existing `L2b/sci/*_cal.fits`,
without needing the raw drive, UNCALs or RATEs. Optional `--pids` filters the CAL
`PROGRAM` values. The default spatial sampling is 0.1 arcsec. Shared
target/grating/filter pointings also receive combined mosaics unless
`--no-combine-pointings` is supplied.

The launcher reuses existing calibrations and NOBG cubes, retaining both.
It skips Detector1, Spec2, cleaning, FS processing and background fitting.

Use `--rebuild-nobg` after changing CAL inputs, offsets or cube settings.
Changing only background selections, smoothing or pool provenance does not
require rebuilding NOBG.

Targets and requested pixel scales run sequentially. The launcher has no
`--cores` option. Fine spatial pixels and many exposures can require substantial
memory. Backgrounds must satisfy the two-day epoch rule.

Default `--gap-policy flag` flags uncovered wavelengths;
`--gap-policy withhold` withholds products with incomplete coverage. Background
fits are not extrapolated. Their uncertainty is not added to science ERR.
Check coverage and residuals before scientific analysis.

## 11. Check the final products

| Location | What to look for |
| --- | --- |
| Reduction-root `background_selection.csv` | Background method to be used for each target/epoch configuration; path need only be supplied if method is USER_SUPPLIED |
| Reduction-root `background_readiness.json` | Selected-method readiness, blockers and separate preparation/plot issues. |
| `<target>/L3/*NOBG*_s3d.fits` | Retained unsubtracted IFU cubes. |
| `<target>/L3/*BGSUB*_s3d.fits` | Cubes corrected using the selected backgrounds. |
| `<target>/backgrounds/FS/<group-id>/` | Reviewed local FS measurements, selections and diagnostics. |
| `<family>/backgrounds/FS/pooled/` | Shared FS subtraction spectra; corresponding slit-restricted pools use FS_no1600 and FS_200. |
| `<target>/backgrounds/peripheral_IFU/<cube-stem>/` | Peripheral measurements and region diagnostics. |
| `<sky-target>/backgrounds/dedicated_IFU/<sky-target>/<cube-stem>/` | Dedicated sky measurements. |
| `<family>/backgrounds/comparisons/<epoch>/` | Background-method comparisons where available. |
| `<target>/FS/pointings/<id>/sources/<SLIT>_<GRATING>_<FILTER>/` | Discrete-source spectra and diagnostics. |
| `<target>/background/` | Exposure-level subtraction reports and evaluated backgrounds when detector-level subtraction is required. |

Subtraction filenames contain `BGSUB`; explicit slit-restricted launcher choices
can produce `BGSUB_FS_200` or `BGSUB_FS_no1600`. Inspect `BGSOURCE`, `BGFILE`,
`BGSELECT` and `HISTORY` to identify the actual method and inputs, particularly
when different epochs use different choices. Direct cube subtraction also saves
a `.background.json` sidecar. Combined products and their membership records
are under the family's `L3/`.

Compare NOBG and BGSUB images and spectra in the same regions to verify the
applied background level and wavelength coverage. Where source-free regions
exist, assess the remaining sky signal. Subtracting a smooth spectrum does not
remove random noise. Without a source-free region, this comparison alone cannot
validate the sky level.

For changed slit selections, repeat the local fit/review and preparation in
step 9, then subtract again.
For a method-only change, edit the selection table, rerun preparation, and
repeat subtraction. Neither requires repeating the early reduction.

## 12. Clean up pipeline intermediates after validation

Inspect the [adaptive trace diagnostics](src/nirspec_ninja/diagnostics/DIAGNOSING_ADAPTIVE_TRACE_METHOD.md)
and validate the science and background products before cleanup. Stop all jobs
using the reduction directory. Preview the candidates:

```tcsh
python -m nirspec_ninja.pipeline.cleanup "$REDUCED_ROOT" --group trace
```

Follow the [cleanup guide](src/nirspec_ninja/pipeline/cleanup/README.md) for
deletion commands, retention rules and lock handling. Deleting CALs prevents
repeating subtraction without regenerating them. Background refitting needs the
combined `FS/pointings/<id>/L3/*_s2d.fits`; individual FS L2b S2Ds are needed
only for optional L2 diagnostic overlays. Deleting RATEs increases the cost of
recalibration.

Keep final cubes, spectra and PNGs for every tested background method, including
rejected methods, plus metrics, selections, masks, settings and provenance.

## Quick fixes for common problems

- **A command looks for the wrong disk:** supply `--input-root` and
  `--output-root` to the full reduction; supply `--root` to background fitting;
  supply `--output-root` to cube rebuilding. These option names differ.
- **Slit selections seem wrong:** the log prints the authoritative
  `backgrounds/FS/<group-id>/FS_bkg_override.txt`. Edit that group table.
- **Missing dedicated-sky FS inputs for Sunburst or WAZ:** follow
  [dedicated sky fixed-slit setup](docs/ADDITIONAL_IFU_DATASETS.md#dedicated-sky-fixed-slits-initial-setup-when-needed).
- **Missing or stale pools:** run `prepare_backgrounds` and inspect
  `background_readiness.json`. It reports the affected assignments and prepares
  each shared pool once. Missing reviewed source inputs must be supplied; an
  unavailable optional method need not block a valid selected method.
- **Legacy layouts, obsolete options or conflicting copies:** consult the
  [one-time migration guide](docs/BACKGROUND_LAYOUT_MIGRATION.md). Routine
  preparation uses canonical locations and leaves archived products alone.
- **Changes seem ignored:** slit edits require refitting/review and preparation;
  method edits require preparation. Repeat subtraction afterward to update the
  science cubes. Background-only changes do not require `--rebuild-nobg`.
- **Readiness passes but comparisons fail:** comparison plotting has a
  separate failure report. Resolve selected-method blockers before subtraction;
  a plotting failure alone does not make a valid background unusable.

For more detail, see the [pipeline guide](src/nirspec_ninja/pipeline/README.md),
[diagnostics guide](src/nirspec_ninja/diagnostics/README.md), and
[background preparation guide](docs/PREPARE_BACKGROUNDS.md).
