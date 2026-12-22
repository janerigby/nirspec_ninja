# How to reduce the LEGGOS NIRSpec data

This is a step-by-step guide to reducing the LEGGOS NIRSpec integral field spectroscopy (IFS)
observations, starting from the raw data, and finishing by producing calibrated, background-subtracted data cubes.  It uses the jwst pipeline and the [nirspec_ninja](https://github.com/janerigby/nirspec_ninja) helper package.

For additional programs, including WAZ (02566) and Sunburst (02555), see
[additional IFU datasets](docs/ADDITIONAL_IFU_DATASETS.md). Existing LEGGOS
astrometric corrections remain active for future reductions of those targets.

The basic sequence is **download data → reduce and calibrate it → inspect fixed slits for suitable backgrounds → flag bad sky slits → fit backgrounds → build background-subtracted cubes**.


## 1. Install the STScI JWST pipeline (currently v3.0.0)

You need to install the JWST pipeline.  Start at the
[STScI JWST pipeline documentation](https://jwst-pipeline.readthedocs.io/) and its
installation instructions. You will need a terminal and Git; the environment
creation example below also requires a working Conda installation. The shell
commands throughout this guide assume csh (or tcsh). If Conda is not already
initialized for your shell, run `conda init tcsh`, then open a new terminal
before continuing.

Jane recommends this approach to install.  The pipeline has official release "builds", currently twice a year.
Select the build you want (usually the latest stable build).  Then, get the appropriate yaml configuration file  [from this directory](https://ssb.stsci.edu/stasis/releases/jwst/), by clicking the release you want, then delivery/, then the  YAML file that's appropriate for your computer.   You can download the YAML file, or just copy its URL. 

The example below uses  **jwst pipeline version 3.0.0.** The Clean Flicker Noise bug fixes
were tested against that release. Although the driver accepts newer versions,
its patch tools are specific to the tested 3.0.0 code; do not assume another v3
release is interchangeable. See the [patch documentation](src/nirspec_ninja/pipeline/patches/README.md).

Here's an example, for version 3 of the pipeline, and an Apple Silicon mac:
```csh
conda env create --name leggos-jwst3 --file \
  https://ssb.stsci.edu/stasis/releases/jwst/JWSTDP-3.0.0/delivery/latest-py314-macos-arm64.yml
conda activate leggos-jwst3
```


Check the interpreter and pipeline version:

```csh
python -c "import sys, jwst; print(sys.executable); print(jwst.__version__)"
```

Confirm that this reports the intended environment and `3.0.0`. Activate that
same environment in every new terminal before running the commands below.

## 2. Get and install nirspec_ninja

nirspec_ninja is a python repo of useful tools for reducing LEGGOS and other datasets.  You'll need it.   Clone the repository into a directory where you keep software:

```csh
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

```csh
python -c "import nirspec_ninja; print(nirspec_ninja.__file__)"
```

This should point into your checkout.

For optional JBT predicted-background overlays, install the optional package if
it is not already present:

```csh
python -m pip install jwst-backgrounds
```

JBT means the JWST Backgrounds Tool; its prediction is a comparison curve, not
the measured fixed-slit spectrum used for subtraction. You can instead use
`--no-jbt` when regenerating the diagnostic plots.

## 3. Choose your data directories and configure the reference cache

The shell examples below use **csh (or tcsh)**. Set these variables to real paths
on your computer; these are examples, not required locations:

```csh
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
- `dir_inputdata`: the fallback raw PID directory for direct Python calls. The
  command-line launcher below instead takes `--input-root` explicitly.
- `dir_bkgfiles`: used by the older supplied/expected-background subtraction
  path. The fixed-slit subtraction in this guide uses saved diagnostic CSVs,
  so it does not read this directory.

Use full path strings, rather than a literal `~`, in those Python settings.
An example configuration, to adapt to your username and disks, is:

```python
dir_calib = "/path/to/LEGGOS/Ref_files/"
dir_inputdata = "/path/to/Raw_LEGGOS/PID04125/"
dir_outputdata = "/path/to/LEGGOS/Reduced_v3.0p/"
```

CRDS supplies the reference files that turn detector measurements into calibrated
spectra. The driver sets the CRDS server, clears an inherited `CRDS_CONTEXT` in
the main process, and resolves a context during preflight. It downloads required
references before the parallel Detector1/Spec2 jobs. Allow internet access and
space for that cache, and retain the printed context with your reduction logs.
Setting `CRDS_PATH` in your shell alone does not override the driver's setting.

## 4. Download the raw NIRSpec data for both programs

LEGGOS uses programs **03843 and 04125**. Use the package downloader to retrieve
level-1 `*_uncal.fits` ramps from MAST:

```csh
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

```csh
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

```csh
python -u -m nirspec_ninja.pipeline.leggos_targets \
  --input-root "$RAW_ROOT" --output-root "$REDUCED_ROOT" --cores 6 --skip-background-subtraction
```

### Example: both pointings in PID09359

**No PID argument is needed when the input path identifies the program.**
Point `--input-root` directly to `PID09359`. Alternatively, supply the parent
directory and use `--pids 09359` to select only that program.

After completing the environment and reference-cache setup in steps 1–3,
use your existing raw data (skip the download in step 4):

```csh
setenv RAW_ROOT "/Volumes/Rawdata/Raw_LEGGOS/PID09359"
# Choose a writable destination for this program's calibrated products:
setenv REDUCED_ROOT "$HOME/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p_PID09359"
mkdir -p "$REDUCED_ROOT"

# Preview the inputs and output destinations:
python -m nirspec_ninja.pipeline.leggos_targets \
  --input-root "$RAW_ROOT" --output-root "$REDUCED_ROOT" \
  --skip-background-subtraction --dry-run

# Run the initial reduction:
python -u -m nirspec_ninja.pipeline.leggos_targets \
  --input-root "$RAW_ROOT" --output-root "$REDUCED_ROOT" \
  --cores 6 --skip-background-subtraction
```

With no `--targets` filter, this selects every immediate subdirectory of
`PID09359` containing `*_uncal.fits` files (searched recursively). If the two
pointings occupy separate raw directories, both are reduced separately, with
their existing directory names directly under `REDUCED_ROOT`. Check that the
preview lists the two expected directories. If both pointings are inside one
raw target directory, it is one target job; fixed-slit placement grouping happens
within that reduction. New target names do not require a code change.

Follow steps 7–9 using the same `REDUCED_ROOT` to inspect the slit selections
and refit the backgrounds. Then preview and run step 10 for this program:

```csh
python -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT" --pids 09359 --dry-run
python -u -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT" --pids 09359
```

The cube launcher reads existing calibrated products; it does not need
`--input-root` or `--skip-background-subtraction`.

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
   Use `--no-fs-sources` with the full-target launcher to skip this stage, or
   `runfs_sources=False` when calling `leggos.run_pipeline` in Python.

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

Key products for each target/position are:

```text
<target-or-position>/
  L2a/sci/           # count-rate products and cleaning diagnostics
  L2b/sci/           # calibrated IFU exposures: *_cal.fits
  L3/                # IFU cubes: *_s3d.fits
  FS/
    L2b/             # fixed-slit Spec2 products
    pointing_groups.json  # settings, canonical IDs and original CAL membership
    pointings/<id>/       # same ID as the finder filename and chart header
      pointing.json       # this placement's membership and FS directory
      L2b/                # links to original CALs and exposure S2Ds
      L3/                 # S2Ds combining only this placement's dithers
      extracted_bkg/      # spatial-median spectra from those S2Ds
      background_group.json # reference to the shared background group
      diagnostics/        # legacy diagnostics retained with a relocation notice
      sources/            # discrete sources, grouped further by slit/configuration
    background_groups.json # explicit pointing/exposure -> background membership
    backgrounds/<group-id>/
      members.json          # configuration, episode, pointings and input exposures
      FS_bkg_override.txt   # one row per pointing, four slit choices per row
      selection_migration.json # provenance of imported selections
      *_median_bkg.csv      # median across selected pointing/slit measurements
      *_smoothed_bkg.csv    # authoritative background for IFU subtraction
      *_smoothed_bkg.json   # input/selection signatures and fit provenance
      diagnostics/          # pointing rows and shared background comparison plots
```

FS placement grouping uses the same geometry and complete-link clustering as the
finder: default `auto`, with no pair of IFU/fixed-slit centers more than 1 arcsec
apart. Large moves and roll changes separate; nearby dithers stay together.
Visits, named targets and grating/filter configurations remain separate.
A gap strictly greater than two days between consecutive exposure intervals
forces a new pointing, even for identical placements and in `visit` mode.
Crossing midnight alone does not split a pointing. Precise EXPSTART/EXPEND
timing is preferred, with DATE-OBS/TIME-OBS as the fallback.
`--pointing-grouping auto|visit|exposure` and `--pointing-separation ARCSEC` are
available on the target launcher and standalone source command; Python callers
use `pointing_grouping` and `pointing_separation` on `run_pipeline` or
`run_fixed_slit_pipeline`. Generate finders with the same settings and exposure
selection. Matching RATE attitudes are preferred; original CAL attitudes are
used when RATEs are unavailable.

For example, the finder
`Target_jw04125_obs022_visit001_2024-02-27_PRISM-CLEAR_p01_03101_NRS_IFU_coverage_FSzoom.png`
labels its FS products as
`FS/pointings/Target_jw04125_obs022_visit001_2024-02-27_PRISM-CLEAR_p01_03101/`.
Finder JSON records `pointing_id` and `fs_directory`; combined S2D primary FITS
headers record `FSPOINT` and `FSDIR`. Display-only finder prefixes do not change
that directory ID. Dates use the first date of the target/visit/configuration time block.

Rerunning with the same membership reuses these directories. If the input
selection or grouping settings change, archive the affected pointing directories
and `pointing_groups.json` before regrouping. Original `FS/L2b` CALs are retained.
Older combined `FS/L3` products are retained but excluded from pointing processing
and diagnostic discovery after a pointing plan exists. Rerunning extraction
without Spec3 requires existing S2Ds in each pointing's `L3`, rather than using
older combined S2Ds.

Pointing products and background groups have different boundaries. Each target
reduction and grating/filter gets one background per observing episode, across
visits and sky placements. A gap strictly greater than two days starts a new
episode; midnight alone does not. Two pointings offer eight independently
selectable measurements (four slits each). Their selected spectra are pooled
with equal weight per pointing/slit at each wavelength before smoothing.
Dithers inside one pointing are combined first, so extra dithers do not create
extra background votes. Coverage is the union of selected measurements; no
edge extrapolation is added.

The background fit and its selection live only in `FS/backgrounds/<group-id>/`.
`FS/background_groups.json` explicitly maps exposures to groups, and each
pointing has a `background_group.json` reference. IFU subtraction follows this
mapping: one shared group permits direct cube subtraction; multiple groups
are applied to the matching detector exposures before combination. Saved fit
signatures reject changed selections, membership or S2Ds until refitted.

To separate widely displaced fields within an episode, optionally create
`FS/background_group_map.json` with pointing-ID -> label assignments, e.g.
`{"<pointing-a>": "field-a", "<pointing-b>": "field-b"}`. Unlisted pointings use
`shared`. Labels cannot merge different configurations or bridge a >2-day gap.
Changing membership requires archiving `FS/backgrounds/` and
`FS/background_groups.json` first, preserving `FS/L2b/` and `FS/pointings/`.

A RATE is a count-rate image; a CAL is a calibrated exposure; an S2D is a
rectified two-dimensional slit spectrum; an S3D is a cube with two spatial
coordinates and one wavelength coordinate. Inspect cleaning/artifact reports as
well as the final products before using the data for science.

### Rebuild the complete fixed-slit branch

Use the LEGGOS FS launcher from your JWST Python environment:

```csh
python -u -m nirspec_ninja.pipeline.leggos_fs
```

It discovers target/position directories from their existing `L2a/sci/*_rate.fits`
without requiring IFU CALs. It reruns FS Spec2, builds the pointing-separated
S2Ds, measures background spectra and diagnostics, identifies discrete sources,
and extracts them. Detector1 and IFU processing are not run.
The default reduction root is `leggos.dir_outputdata`; use `--output-root PATH`
to select another root, `--targets NAME ...` for selected target directories,
and `--cores N` to control FS Spec2 workers. `--pids PID ...` filters input
PROGRAM headers. Run with `--dry-run` first to list inputs and stages.

To remake downstream products using original FS CALs without repeating Spec2:

```csh
python -u -m nirspec_ninja.pipeline.leggos_fs --reuse-calibrated
```

The launcher prints job counts and progress, rejects an empty input selection,
and writes `leggos_fs_summary.json` in the reduction root. Failed targets are
reported while other targets continue, and any failure makes the command exit
unsuccessfully. In csh, capture both output streams with:

```csh
python -u -m nirspec_ninja.pipeline.leggos_fs |& tee leggos_fs.log
```

After installing/updating package entry points, `nirspec-leggos-fs` is the
equivalent console command. Background slit selection always uses
`FS/backgrounds/<group-id>/FS_bkg_override.txt`. The obsolete central crowding
table is not read. Source significance defaults to 4 sigma and can be changed
with `--source-significance-threshold`.

**Do not delete the FS directories before migrating or rerunning.** The first
shared-background run imports each pointing's existing local choices, falling
back to the shared `FS/diagnostics/FS_bkg_override.txt` when needed. It preserves
the original tables as `.migrated` backups and records their provenance. It does
not delete CALs, S2Ds or source products. Existing group selections are never
overwritten. Older per-pointing plots/curves are retained with a relocation
notice and are excluded from grouped IFU subtraction.

The authoritative locations, relative to the target/position directory, are:

- `FS/backgrounds/<group-id>/FS_bkg_override.txt`: edit all pointing/slit choices for the common background here.
- `FS/backgrounds/<group-id>/diagnostics/L2_L3_spatial_gradients_<GRATING>.png`: inspect four slit panels per pointing and the final shared background panels.

To migrate and refit from the existing pointing S2Ds without rerunning calibration,
S2D creation, or source extraction:

```csh
python -u -m nirspec_ninja.pipeline.leggos_fs --backgrounds-only |& tee leggos_fs_backgrounds.log
```

Edit the selected file using `1` to use a slit with source masking, `0` to
exclude it, or `-1` to use the whole valid slit without source masking. Rerun
the diagnostics to apply edits and regenerate the fitted background curves:

```csh
python -u -m nirspec_ninja.diagnostics.rerun_leggos_gradients
```

To rebuild S2Ds, background diagnostics and spectra, and discrete-source
detections/extractions from existing FS CALs instead:

```csh
python -u -m nirspec_ninja.pipeline.leggos_fs --reuse-calibrated |& tee leggos_fs_retry.log
```

Both commands automatically use the override files and print the selected path.
Editing a table alone does not update an existing background curve or IFU cube.

### Run only discrete-source extraction on existing reductions

To process all targets with existing `FS/L2b/*_cal.fits`, without repeating
the reduction or background diagnostics:

```csh
python -u -m nirspec_ninja.pipeline.leggos_extract_fs_sources --root "$REDUCED_ROOT"
```

For one target/position:

```csh
python -u -m nirspec_ninja.pipeline.leggos_extract_fs_sources \
  --root "$REDUCED_ROOT" --targets SGAS1110-IFU-POS1
```

Add `--dry-run` to preview the selected targets. With no `--root`, the command
uses `~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p`. The default detection threshold
is corrected significance strictly above 4σ; change it with, for example, `--threshold 6`.

The stage groups original CAL exposures by visit, slit, detector, grating and
filter, excludes S200B1, and separates across-slit positions. CAL artifact
detection is enabled; generic Stage3 outlier rejection is skipped for these
source products. It extracts the strongest supported continuum source per
group. Additional sources within one slit require explicit source positions
through the [single-source runner](src/nirspec_ninja/fixed_slit/README.md#cal-input-for-discrete-sources).

Detected sources that cannot support the PSF-width aperture are retried with a
fixed aperture, retaining usable pixels even when clipped. Broad sources may
use a single clean sky row, or the farthest rows outside the aperture if the
usual three-sigma wing guard leaves none. Such nearby rows can contain source
light and oversubtract the spectrum. If no local sky rows remain, the spectrum
is saved without background subtraction. These fallback spectra carry warnings
in the CSV header, plot and terminal summary. Their flux is the observed usable
aperture flux; total-flux extrapolation is disabled. Statistical errors include
the measured background noise where available, but exclude background systematic
uncertainty. Review these warnings before interpreting the spectrum.

Outputs go into `<target-or-position>/FS/pointings/<id>/sources/<SLIT>_<GRATING>_<FILTER>/`,
for example `FS/pointings/<id>/sources/S200A2_G235M_F170LP/`, with spectra and plots directly
inside that directory. There are no timestamp or random suffix directories.
Visit and detector remain in filenames and metadata, preserving distinct spectra
when more than one visit/detector shares a slit/configuration. Reruns update matching
products and remove a group's old spectrum/plot if it is now skipped.
Each pointing has a `sources/source_extraction_summary.json` recording detection and skip details.
The standalone source command also writes an aggregate `FS/sources/source_extraction_summary.json`. Intermediate
rectified FITS and per-position JSON reports are discarded by default. Add
`--keep-intermediates` to the source-only command to retain them for debugging;
the full-target launcher uses `--keep-source-intermediates`, and Python calls
use `keep_source_intermediates=True`. Retained intermediates go under
`<SLIT>_<GRATING>_<FILTER>/_intermediates/`. Older timestamp directories are not migrated.
The launcher prints specific skip reasons. Inspect the summary for skipped or failed
groups. The source-only command continues through other groups and targets,
and returns a nonzero exit status if any failed. The later IFU background-cube
launcher does not rerun source extraction.

## 7. Make finder charts to identify contaminated fixed slits

Human inspection matters: the LEGGOS lensing-cluster fields are crowded, and an always-open fixed
slit can contain a galaxy or star instead of clean sky.


Use an actual NIRSpec exposure for pointing information and, when available, a
NIRCam image with celestial WCS as the background. Adapted from Jane's diary:

```csh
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
<REDUCED_ROOT>/<target-or-position>/FS/backgrounds/<group-id>/diagnostics/L2_L3_spatial_gradients_<GRATING>.png
```

Compare the spatial profiles and individual spectra with the finder and S2Ds.
The rightmost plot shows unsmoothed individual slit spectra and the fitted black
median background. Its y-range follows the black curve, so extreme individual
spectra may extend outside the panel. The purple JBT prediction is a comparison.

Edit `FS/backgrounds/<group-id>/FS_bkg_override.txt`, one directory above the
plot. Existing choices are migrated; measurements without previous choices
start at `1`, which requires review. Choices are per pointing/slit within the
group, which has one grating/filter configuration:

| Value | Effect on the background fit |
| --- | --- |
| `1` | Include the slit, excluding fitted source rows. |
| `0` | Exclude the slit; keep its diagnostic plots and extracted products. |
| `-1` | Include otherwise valid rows without source masking; use only after checking that a detected trace is spurious. |

For example, this illustrative row uses S200A2 and S200A1 only:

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

After editing the tables, regenerate plots and background CSVs from existing
fixed-slit L3 products:

```csh
python -m nirspec_ninja.diagnostics.rerun_leggos_gradients \
  --root "$REDUCED_ROOT" --use-bkg-overrides
```

For one object, add `--targets SGAS2111` (use its actual directory name).
Override files are always used; `--use-bkg-overrides` is an optional compatibility flag.

Smoothing is independently controlled for each disperser family. All three
options take **fractions of the measured wavelength span**, not microns:

| Option | Default | Meaning |
| --- | --- | --- |
| `--prism-smoothing` | `0.02` | 2% of the PRISM span |
| `--Hsmoothing` | `0.4` | 40% of an H-grating span |
| `--Msmoothing` | `0.2` | 20% of an M-grating span |

```csh
python -u -m nirspec_ninja.diagnostics.rerun_leggos_gradients --prism-smoothing 0.02 --Hsmoothing 0.4 --Msmoothing 0.2
```

These options also work on `leggos_fs` and `leggos_targets`. Omit them to use
the defaults. H has increased from 20% to 40%; M remains 20%. PRISM changed
from a fixed 0.1 μm scale to 2% (about 0.094 μm for full PRISM coverage).
The old `--grating-smoothing`/`--grating-smoothing-fraction` options are removed.
Fractions must be in `(0, 1]`. Each span uses the first and last finite samples
of that combined median, including intervening chip gaps. Fit metadata stores
both the requested fractions and resolved micron scale.

For example, an H-grating background with a measured span of 1.5 μm uses a
0.6 μm smoothing scale at the default `--Hsmoothing 0.4`. Increase that fraction
for stronger smoothing without changing the M or PRISM settings. These controls
fit the shared background only; discrete-source continuum smoothing has separate
settings. See the [pipeline smoothing reference](src/nirspec_ninja/pipeline/README.md#background-smoothing-options).

At each wavelength, the estimate takes a spatial median within each selected
slit, then an equal-weight median across slits. A robust cubic smoothing spline
fits that combined median; the individual plotted spectra stay unsmoothed.
Median anchor bins have width one-fifth of the smoothing scale, with outlier
reweighting in the spline fit. The scale is approximately a half-response period,
not a Gaussian-kernel width. Smaller values preserve finer structure. Inspect
the result: these defaults do not establish an optimal scale for every object.
Dashed black segments indicate inferred gaps; there is no extrapolation beyond
measured wavelength coverage.

Group plots and trace metadata live in `FS/backgrounds/<group-id>/diagnostics/`;
the authoritative background CSVs and fit metadata live one directory above.
Diagnostic products include:

- `GRATING_FILTER_smoothed_bkg.csv`: fitted black curve in MJy/sr, used for
  subtraction; columns are `wavelength_um,median_bkg_MJy_sr,interpolated`.
- `GRATING_FILTER_median_bkg.csv`: unsmoothed combined median.
- Matching fitted-curve JSON sidecars and `diagnostic_settings.json`: settings
  and provenance, including smoothing and slit choices.

Examples are `PRISM_CLEAR_smoothed_bkg.csv` and
`G235H_F170LP_smoothed_bkg.csv`. Editing the selection table alone does not change
these curves: rerun this step and review the updated plots before subtracting.

### Add dedicated sky fixed slits to the FS background pool

For science pointings A, B, C, D plus a dedicated sky pointing, the peripheral
IFU pool uses A+B+C+D; the FS pool uses selected fixed slits from A+B+C+D+sky;
the dedicated IFU background uses only the sky pointing's IFU measurements.
Each background is used for its corresponding subtraction. See
[how background pools work](src/nirspec_ninja/subtract_background/README.md#how-background-pools-work)
for the example and selection rules.

We include fixed slits from dedicated sky observations to increase the measured
sky available for FS background subtraction and comparison. Sunburst uses `SUNBURST1SKY`;
J1241+2219/WAZ uses its unambiguous same-family SKY/BKG/BACKGROUND sibling.
Each sky pointing gets its own FS calibration, pointing S2Ds, background fits,
and `backgrounds/FS/<group>/FS_bkg_override.txt` selection table.
Existing selection tables are preserved; new tables default to source masking
(`1`), rather than assuming the entire slit is free of sources.

To update existing reductions for PID02555 and PID02566, activate the usual
JWST Python environment, then run from this repository (csh syntax):

```csh
setenv REDUCED_ROOT /Users/jrrigby1/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p
python -m nirspec_ninja.pipeline.leggos_fs \
  --output-root "$REDUCED_ROOT" --pids 02555 02566 --sky-only --dry-run
python -u -m nirspec_ninja.pipeline.leggos_fs \
  --output-root "$REDUCED_ROOT" --pids 02555 02566 --sky-only
```

This uses existing sky Detector1 RATEs; it does not rerun Detector1. Review the
sky FS plots and selection tables before the next step. If the sky FS CALs and
pointing S2Ds already exist, use `--backgrounds-only` on the sky command to
refit without repeating Spec2/Spec3 or source extraction.

```csh
python -u -m nirspec_ninja.pipeline.leggos_fs \
  --output-root "$REDUCED_ROOT" --pids 02555 02566 --backgrounds-only
python -m nirspec_ninja.pipeline.background_diagnostics \
  --output-root "$REDUCED_ROOT" --targets SUNBURST J1241+2219 --reuse-saved-ifu-spectra
```

Use the actual science/combined directory names if they differ. The first
command refits existing science and sky S2Ds, preserving CALs and source
extractions. The second refreshes the final pools and comparison plots,
including combined targets that have no FS CAL directory of their own.
Use the same smoothing options as your previous fits if you changed defaults.

Sky contributions use the same grating/filter and must overlap, or lie within
two days of, a science episode. Science episodes are established first; a sky
pointing cannot bridge separate episodes. Each selected pointing/slit has equal
weight, with smoothing after pooling. Sky selections and trace settings are
read from the sky's own fitted background group. Missing sky FS products cause
an explicit error. Inputs and sky member names are recorded in the pooled JSON
under `backgrounds/FS/pooled/`; the four-column slit selection format is unchanged.
This also works for a single science pointing without a combined manifest.

For these objects, FS subtraction now resolves each science background group
to its validated science + sky pool under `backgrounds/FS/pooled/`. A missing or
stale pool is an error; it does not fall back to a science-only curve. The local
science-only fits are retained as inputs. Dedicated IFU subtraction remains a
separate method.

After refitting, regenerate the FS-subtracted cubes:

```csh
python -u -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT" --pids 02555 02566 --rebuild-nobg
```

This uses the FS pool for individual and combined FS-subtracted cubes. The
rebuild flag permits the changed background paths in combined `inputs.json`;
it also rebuilds the NOBG reference cubes from existing CALs. Detector1 and
Spec2 are not rerun by this cube command.

### Re-run the background comparison plots

To refresh the plots from saved background spectra (for example, to show the
new sky-area and area × integration-time table), run:

```csh
python -m nirspec_ninja.pipeline.background_diagnostics \
  --output-root "$REDUCED_ROOT" --reuse-saved-ifu-spectra
```

This processes all science targets with saved `NOBG` cubes, across all PIDs.
To restrict it to particular reduced-directory names, add, for example,
`--targets J1241+2219 SUNBURST`. Use the actual directory names under
`$REDUCED_ROOT`. Add `--dry-run` to list the selected targets.

Outputs are written to each target's
`backgrounds/comparisons/<GRATING>_<FILTER>_background_methods_comparison.png`;
the batch status is saved in `$REDUCED_ROOT/background_methods_summary.json`.
The plots compare FS, peripheral IFU, and dedicated IFU backgrounds where
available; at least two measured methods are needed. The table reports
accepted sky area (arcsec²), sky area × integration time (arcsec² s), and
residual scatter over common measured wavelength coverage.

Comparisons refit every raw spectrum with the same smoothing scale in μm per
grating/filter: 0.4 (H), 0.2 (M), or 0.02 (PRISM) times the outer span of their
common measured wavelength coverage. Interior gaps are excluded from the fit
constraints but do not shorten that span. Native wavelength sampling is retained.
Comparison fits and their scale metadata are saved under
`backgrounds/comparisons/matched_smoothing/`; subtraction-background fits are
unchanged. The plot and comparison CSV statistics use these matched fits.
The comparison command accepts `--Hsmoothing`, `--Msmoothing`, and
`--prism-smoothing` to change those fractions.

`--reuse-saved-ifu-spectra` reuses the saved source spectra and refreshes combined-target
pools; it does not remeasure the peripheral IFU or rebuild science cubes.
After changing FS selections or smoothing, first refit them with step 9 above.
Omit `--reuse-saved-ifu-spectra` to also measure peripheral IFU backgrounds from the
existing `NOBG` cubes and extract missing dedicated-IFU spectra.

For a single target, to redraw directly from its saved spectra and existing
pools without refreshing measurements or pools:

```csh
python -m nirspec_ninja.subtract_background.compare_backgrounds \
  "$REDUCED_ROOT/J1241+2219"
```

From inside `Reduced_v3.0p`, the SUNBURST equivalent is:

```csh
python -m nirspec_ninja.subtract_background.compare_backgrounds SUNBURST
```

## 10. Build the FS-background-subtracted IFU cubes

Preflight the existing CALs and background curves:

```csh
python -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT" --dry-run
```

Then build the cubes:

```csh
python -u -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT"
```

For one target/position or different spatial pixel scales:

```csh
python -u -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT" --targets SGAS1110-IFU-POS1 \
  --cube-resolutions 0.1 0.05
```

This command discovers reductions from `L2b/sci/*_cal.fits`. **It does not need
the raw drive, UNCALs, or RATEs.** Optional `--pids 03843` filters by the CAL
headers' `PROGRAM` values; without it, all discovered recognized reductions are
selected. The default spatial scale is 0.1 arcsec.

Detector1, Spec2, additional cleaning, fixed-slit processing, and background
fitting are skipped. Spec3 regenerates the unsubtracted `NOBG` cubes and creates
additional `FSBGSUB` cubes in `L3/`. The fitted background is evaluated on the
reference cube's wavelength grid, subtracted from the calibrated IFU exposures,
and those exposures are combined into a new cube. This is not just subtracting
an array from an already combined cube.

Targets and requested pixel scales run sequentially; internal Spec3 parallelism
still applies. This launcher has no `--cores` option. Fine spatial pixels and
many exposures can require substantial memory.

Missing matching background CSVs stop the run. Default `--gap-policy flag`
flags uncovered wavelengths; `--gap-policy withhold` withholds cubes with
incomplete background coverage. Fitted-continuum uncertainty is not yet estimated
or added to the science ERR array. Check coverage and residuals before science
analysis.

## 11. Find and check the final products

| Location within each target/position | What to look for |
| --- | --- |
| `L3/*NOBG*_s3d.fits` | Regenerated unsubtracted IFU cubes. |
| `L3/*FSBGSUB*_s3d.fits` | Fixed-slit-background-subtracted IFU cubes. |
| `FS/backgrounds/<group-id>/*_smoothed_bkg.csv` | Original fitted backgrounds used as inputs. |
| `FS/pointings/<id>/sources/<SLIT>_<GRATING>_<FILTER>/` | Discrete-source CSVs and diagnostic plots; intermediate products only when requested. |
| `FS/pointings/<id>/sources/source_extraction_summary.json` | Detection, warnings and extraction status for each source group. |
| `FS/background/<reference-cube-name>/*_background.csv` and `.fits` | Per-exposure background products evaluated on the cube's wavelength grid. |
| `FS/background/background_report.txt` and `.json` | Source curves, coverage, input exposures, and subtraction status. |

The cube-grid CSVs have `wave,surf_bright,sb_error,n_slits,n_rows` columns, with
wavelength in μm and surface brightness in MJy/sr. For saved fitted curves,
uncertainty and spatial row counts are not measured; read the comments and
report rather than interpreting their placeholders as measurements.

Compare NOBG and FSBGSUB cubes in source-free regions, inspect the report for
missing wavelength coverage, and check that real source emission remains. To
revise the subtraction, edit slit choices or smoothing, repeat **step 9**, then
repeat **step 10**. The early reduction does not need to be repeated for those
background changes.

## Quick fixes for common problems

- **A command looks for the wrong disk:** supply `--input-root` and
  `--output-root` to the full reduction; supply `--root` to background fitting;
  supply `--output-root` to cube rebuilding. These option names differ.
- **The cube-only command requests `/Volumes/Rawdata`:** update your checkout;
  the current packaged `background_subtract_IFUcubes` discovers existing CALs.
- **Slit selections seem wrong:** the log prints the authoritative
  `FS/backgrounds/<group-id>/FS_bkg_override.txt`. Edit that group table, not
  the `.migrated` legacy backups.
- **No fitted background is found:** check `FS/backgrounds/<group-id>/`, not
  the retained legacy pointing curves. No usable selected measurements can
  make a curve unavailable. Refit after any selection or S2D change.
- **Changes seem ignored:** start a new Python process after editing code, and
  regenerate fitted CSVs after editing slit selections. Rebuilding cubes reads
  saved CSVs; it does not refit them.

For more detail, see the [pipeline guide](src/nirspec_ninja/pipeline/README.md),
[diagnostics guide](src/nirspec_ninja/diagnostics/README.md), and
[background-subtraction guide](src/nirspec_ninja/subtract_background/README.md).
