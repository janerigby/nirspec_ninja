# Pipeline processing on multiple CPUs

These tools run the JWST pipeline on many NIRSpec exposures. The fixed-slit notebook and LEGGOS
script use shared helpers while keeping their own reduction settings.

## Choose a workflow

The full-target launcher automatically adds all-pointings cubes for shared
grating/filter configurations after science reduction. Use
`--no-combine-pointings` to disable this, or `--skip-background-subtraction` to defer it.
With `--background-source auto`, all targets prefer contemporaneous dedicated
IFU sky, otherwise reviewed FS pools. Epochs split at gaps greater than two days.
See [selection tables and provenance](../../../docs/BACKGROUND_SELECTION.md). Sky pointings are excluded from science mosaics.

To build missing Sunburst mosaics from existing calibrated exposures:

```tcsh
python -u -m nirspec_ninja.pipeline.combined_cubes \
  --targets SUNBURST-POS1 SUNBURST-POS2 SUNBURST-POS3 \
  --background-source IFU
```

Outputs are under `SUNBURST/L3/combined/<GRATING>-<FILTER>/`, at 0.1 arcsec
by default. The first run builds each missing NOBG mosaic once, then applies
the validated same-epoch sky. Mixed epochs require separate backgrounds applied
to CAL exposures before resampling. Later runs reuse
NOBG cubes and refresh BGSUB cubes without resampling. `--dry-run` validates
inputs; `--rebuild-nobg` rebuilds cubes after input or cube-setting changes.
This command runs no Detector1, Spec2, or fixed-slit reductions. Dedicated
IFU background spectra must already exist. Expected-background mosaics are
not supported; the full-target launcher retains individual products in that mode.

- The [fixed-slit notebook](../../../Reduce-and-extract_fixedslit-multicores_v2.ipynb) reduces large amounts of NIRSpec fixed slit data. It   runs Detector1, mask generation, Spec2, Spec3 and extraction in separate cells. Source-spectrum analysis is a standalone script.
  It applies 1/f cleaning to RATE data during Spec2.
- The [LEGGOS pipeline](leggos.py) reduces NIRSpec IFS observations of galaxies.  It applies 1/f cleaning
  during Detector1 and has separate IFU and fixed-slit stage settings.  It can use the backgrounds measured in the fixed slits to make background-subtracted IFU data cubes.

Dedicated IFU sky pointings automatically produce spatial-median background
spectra and gradient diagnostics after each IFU Spec3 cube build, including the
PRISM cube stage. These are identified by a sky-only reduction role (`L2b/bkg`)
or a pointing name ending in `-BACKGROUND`, `-BKG` or `-SKY` (also accepting `_`
and `.` separators). This handles dedicated pointings whose headers retain
`BKGDTARG=False`. Their IFU cubes are left unsubtracted for sky measurement.
The reviewed names `SPT0418-47-IFU-OFFSET` and `SPT2147-50-IFU-OFFSET`
are also recognized as dedicated sky; other `-OFFSET` names are not.
For each grating/filter and spatial scale, CSVs, provenance and a diagnostic
PNG go under `L3/<cube-stem>_background/`. The existing PRISM/H/M smoothing
settings also control these fits. Science subtraction prefers these spectra when they match the science epoch.
A missing expected spectrum is an error.
See [dedicated IFU background measurement](../subtract_background/README.md#measure-a-dedicated-ifu-background).

For a new dataset, keep each science and dedicated sky pointing in a separate
raw target directory. Name the sky directory `<science-family>-SKY`,
`<science-family>-BACKGROUND`, or `<science-family>-BKG`. The batch launcher
preserves these directory names in the reduction output. FITS `BKGDTARG`
also separates exposures into science and background calibration roles;
directory naming identifies a dedicated sky pointing even when that keyword
is false. There is no separate classification for “sky” versus “dedicated sky”
pointings: peripheral IFU sky is measured from a science cube, not declared as
a separate pointing.

The default `auto` selection prefers a contemporaneous dedicated IFU pointing
for every target. `--dedicated-background-dir` can specify another sky directory;
its epoch must still match. Review the generated `background_selection.csv`
before applying subtraction. See the [background selection guide](../../../docs/BACKGROUND_SELECTION.md).

See [installation and notebook setup](../../../INSTALL.md) before running.
Set worker counts and scientific parameters in the workflow you use.

## Extract LEGGOS fixed-slit sources

Discrete-source extraction is enabled by default in `leggos.run_pipeline`
(`runfs_sources=True`) and the `nirspec-leggos-targets` workflow. Disable it
with `runfs_sources=False` in Python or `--no-fs-sources` in the target launcher.
The dedicated IFU background-cube launcher keeps this stage disabled.

To extract sources from all existing LEGGOS reductions without rerunning the
reduction or background diagnostics:

```tcsh
python -u -m nirspec_ninja.pipeline.leggos_extract_fs_sources
```

The default root is `~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p`. To select an
object or another reduction root:

```tcsh
python -u -m nirspec_ninja.pipeline.leggos_extract_fs_sources \
  --root /path/to/reduction-root --targets SGAS1110-IFU-POS1
```

Use `--dry-run` to list targets, or `--threshold 6` to override the default 4σ detection threshold
(corrected significance must exceed the threshold). After installing the package,
`nirspec-leggos-extract-fs-sources` is an equivalent command.

This stage reads original `FS/L2b/*_cal.fits`, groups exposures by visit, slit,
detector, grating and filter, and excludes S200B1. It uses CAL artifact detection,
separates across-slit positions, and skips generic Stage3 outlier rejection.
It extracts the strongest supported continuum source per group; additional
sources in one slit require explicit coordinates via the single-source runner.
Source extraction retains its own smoothing settings, independent of gradient-report smoothing.
When the PSF aperture cannot be supported, detected sources are retried with a
fixed, possibly partial aperture. Fallbacks can use one background row or rows
outside the aperture but inside the usual wing guard, with contamination warnings.
If no sky rows remain, background is explicitly left unsubtracted. CSV headers,
plots and terminal output flag these cases. Fallback fluxes are observed aperture
fluxes with total-flux extrapolation disabled; statistical errors do not include
background systematic uncertainty.
Spectra and plots go directly into `<target>/FS/sources/<SLIT>_<GRATING>_<FILTER>/`,
for example `S200A2_G235M_F170LP/`. Reruns update matching products, removing stale
spectra/plots when a previously extracted group is now skipped. Visit and detector
remain in filenames and metadata rather than directory names.
A single `FS/sources/source_extraction_summary.json` includes detection
details and specific skip reasons, which are also printed in the terminal.
Intermediate rectified FITS and per-position JSON reports are discarded by default.
Use `--keep-intermediates` with the source-only command,
`--keep-source-intermediates` with the full-target launcher, or
`keep_source_intermediates=True` in `leggos.run_pipeline` to retain them.
Retained intermediates go under the slit/configuration's `_intermediates/` directory.
Older timestamp directories are not migrated.
Failures are recorded and produce a nonzero exit status; other groups and
targets are still attempted by the source-only command.

## Review fixed-slit background diagnostics

LEGGOS retains pointing-specific S2Ds and source products under
`FS/pointings/<id>/L3`, `extracted_bkg/`, and `sources/`. Background fitting has
separate groups under `backgrounds/FS/<group-id>/`: pointings in the same target
reduction/configuration and observing episode contribute independent slit
measurements to one fit. A gap >2 days starts a new episode, not UTC midnight.

### Shared background choices and migration

Do not delete `FS/`. Migrate existing selections and refit from existing S2Ds:

```tcsh
python -u -m nirspec_ninja.pipeline.leggos_fs --backgrounds-only |& tee leggos_fs_backgrounds.log
```

On first migration a pointing-local `diagnostics/FS_bkg_override.txt` takes
precedence over the shared `FS/diagnostics/FS_bkg_override.txt`. These old tables
are preserved as `.migrated` backups. Thereafter the sole editable selection is
`backgrounds/FS/<group-id>/FS_bkg_override.txt`. Existing group tables are never
overwritten. A row per pointing and four slit columns select independent
measurements; two pointings offer eight candidates:

```text
pointing_id S200A2 S400A1 S1600A1 S200A1
<pointing-a-id> 1 0 0 1
<pointing-b-id> 0 1 -1 0
```

`1` excludes the fitted source out to ±3 Gaussian sigma plus two whole rows on each side, `0` excludes the
measurement, and `-1` uses the whole otherwise-valid slit. Slit medians are
combined with equal weight per pointing/slit over their union of wavelength
coverage, then smoothed. Extra dithers do not add votes. Edge extrapolation
is not added. Plots show four panels per pointing, followed by shared spatial
and spectral comparisons, in the group's `diagnostics/` directory.

After edits, regenerate the fit:

```tcsh
python -u -m nirspec_ninja.diagnostics.rerun_leggos_gradients
```

### Background smoothing options

All three options take **fractions of the measured wavelength span**, not microns:

| Option | Default | Measured span |
| --- | --- | --- |
| `--prism-smoothing` | `0.02` | 2% |
| `--Hsmoothing` | `0.4` | 40% |
| `--Msmoothing` | `0.2` | 20% |

These defaults apply to the FS launcher, full-target launcher, and diagnostic
rerunner. Explicitly selecting them is equivalent to omitting all three flags:

```tcsh
python -u -m nirspec_ninja.diagnostics.rerun_leggos_gradients --prism-smoothing 0.02 --Hsmoothing 0.4 --Msmoothing 0.2
```

Each fraction multiplies the span between the first and last finite wavelengths
of the combined raw background median, including intervening chip gaps. For
example, `--Hsmoothing 0.4` gives a 0.6 μm scale for a measured span of 1.5 μm.
Larger fractions smooth more strongly; valid values are finite and in `(0, 1]`.
Plots and fit metadata record both the fraction and resolved micron scale.
Only the combined background is smoothed; individual slit spectra are retained.

The old `--grating-smoothing` and `--grating-smoothing-fraction` options are
replaced by the independent H/M controls. `--prism-smoothing` also now takes a
fraction: its default 2% is approximately 0.094 μm over full PRISM coverage,
close to the previous fixed 0.1 μm setting. Source-extraction continuum smoothing
is independent of these shared-background settings. See the
[diagnostic details](../diagnostics/README.md) and
[LEGGOS workflow guide](../../../REDUCE_LEGGOS_NIRSPEC.md#9-refit-the-selected-fixed-slit-backgrounds).

`members.json` records each group's pointings and input exposures;
`FS/background_groups.json` maps exposures to the fit used for subtraction;
each pointing's `background_group.json` links back to its group. The authoritative
`GRATING_FILTER_smoothed_bkg.csv` lives directly in the group directory.
Signatures reject stale fits after selection, membership or S2D changes.

IFU subtraction uses this explicit mapping. One group uses direct cube
subtraction; multiple groups are applied to their detector exposures before
cube combination. Legacy per-pointing/epoch curves are not substituted.
To split widely separated fields, use optional `FS/background_group_map.json`
(pointing ID -> label); configurations and >2-day gaps remain hard boundaries.
Archive only `backgrounds/FS/` and `background_groups.json` before changing
background membership, preserving the original CALs and pointing/source products.

## Build LEGGOS background-subtracted cubes

The launcher builds separate pointing cubes and automatically adds combined
cubes wherever two or more reduced pointing directories share a canonical
target and a grating/filter configuration. It discovers every configuration
from CAL FITS headers; no pointing list or grating options are required:

```sh
python -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root /path/to/reductions --dry-run
```

Remove `--dry-run` to build separate cubes in each directory's `L3/`, followed
by combined cubes for each shared configuration. WAZ, SGAS1110, and SUNBURST
position suffixes are recognized automatically. Arbitrary targets with terminal position suffixes such as
`J1241+2219-A` through `-D`, `-P1`, or `-IFU-POS1` are also grouped by their
base name. Dedicated `-BACKGROUND`, `-BKG`, and `-SKY` directories are skipped,
including when explicitly listed with `--targets`. Targets and filters are kept
separate; configurations found in only one directory retain their separate
cubes. Optional `--targets` restricts the directories considered, and
`--grating` restricts the additional mosaics. Use `--no-combine-pointings` to
request only separate cubes. Background-preparation mode does not build cubes.
Prepare and review each directory's FS backgrounds first. Different
background assignments are subtracted from CALs before combination. The union
of all selected exposures is resampled onto an automatic sky-aligned footprint,
including SUNBURST pointings without its legacy P1/P2P3 split. Existing target
astrometric corrections are retained. Outputs live in
`<target>/L3/combined/<GRATING>-<FILTER>/`, with both NOBG and BGSUB cubes and
an `inputs.json` provenance record. Use `--cube-resolutions 0.1 0.05` for both
pixel scales and `--rebuild-nobg` when changing the selected inputs or settings.

The cube-only driver and its LEGGOS dependencies are maintained in this package;
the old `JWST_pipeline` directory is not required. In your JWST environment:

```tcsh
python -u -m nirspec_ninja.pipeline.background_subtract_IFUcubes --dry-run
python -u -m nirspec_ninja.pipeline.background_subtract_IFUcubes
```

To select one target/position and the existing reduction directory:

```tcsh
python -u -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --targets SGAS1110-IFU-POS1 --output-root /path/to/reductions
```

This skips Detector1, Spec2, cleaning, fixed-slit reductions, extraction, and
gradient diagnostics. It reuses existing `NOBG` cubes and creates additional
`BGSUB` cubes under each object's `L3/`. `BGSOURCE` in the primary header
identifies the background origin; `BGFILE` records its input path.
Use `--rebuild-nobg` after changing
CAL inputs, offsets, or cube settings; legacy cubes do not carry a complete
input/settings fingerprint. Matching product names identify reusable cubes.

Before processing, FITS headers produce `background_epochs.csv` at the reduction
root. Epochs split at observing gaps greater than two days, independently per
grating/filter; midnight does not split an epoch. The shared selector creates
one aligned, editable `background_selection.csv` at the reduction root, with a
`target` column. Existing choices are preserved when new targets are appended.
Every selected sky must belong to the science epoch. Unknown times, mixed-epoch
backgrounds, and missing expected dedicated spectra stop processing.
See [selection, overrides, and cube provenance](../../../docs/BACKGROUND_SELECTION.md).

For a single background group, its reviewed
`backgrounds/FS/<group-id>/GRATING_FILTER_smoothed_bkg.csv` is evaluated on the
saved cube wavelength grid and subtracted spatially. No second Spec3 call is
needed when NOBG exists. WCS, errors and variances are retained; uncovered
wavelengths are flagged or withheld according to `--gap-policy`.

For multiple groups, each exposure receives its explicitly assigned group's
background before Spec3 combines the corrected CALs. This works even when the
legacy epoch label is the same for two intentionally separate groups. Existing
NOBG cubes provide the reference grid and are retained. The SGAS1110 observations
on 2024-02-27 and 2024-05-07 remain separate because of the time gap.

Prepare or migrate the shared fits with `leggos_fs --backgrounds-only`; review
each group's selection and curve, then rerun the cube launcher. The legacy
`--prepare-epoch-backgrounds` option rebuilds canonical pointing products and
the shared groups; dated input links are retained only for compatibility.

The command discovers target/position directories from existing `L2b/sci/*_cal.fits`
under `--output-root`; no raw drive, UNCALs, or RATEs are required. Defaults are
all available reductions and 0.1-arcsecond cubes, using the output directory
configured in [leggos.py](leggos.py). Use `--output-root`, `--targets`, or
`--cube-resolutions 0.1 0.05` to select products. Optional `--pids 03843` filters
using the `PROGRAM` metadata in the CAL headers. Matching saved background CSVs
are required for every CAL grating/filter configuration.
`--gap-policy flag` flags uncovered wavelengths; `--gap-policy withhold` withholds
cubes with incomplete background coverage. `--dry-run` checks inputs without
starting reductions.

After reinstalling/updating the package, the equivalent console command is
`nirspec-leggos-fs-background-cubes`. The full reduction launcher is available as
`python -m nirspec_ninja.pipeline.leggos_targets` or `nirspec-leggos-targets`.
For Python callers, import `run_pipeline` from `nirspec_ninja.pipeline.leggos`.
The old scripts are compatibility launchers only.

## Notebook stage settings

Known FS PRISM limitation: the default global cutoff on inverse-read-variance
weights can leave the red Level3 outlier comparison image blank, so defects
escape rejection into FS backgrounds and source spectra. Final red science
data remain present; limited tests show no apparent material effect on median
sky backgrounds. Standard IFU rejection uses detector-neighbor differences
and does not have this weighted-reference failure. The CAL-based discrete-source
path skips generic rejection. Main FS pipeline defaults remain unchanged. See
[the known issue](../../../docs/LEVEL3_RED_REFERENCE_KNOWN_ISSUE.md) and
[restart context](../../../RESTART_RED_REFERENCE.md).

Parameter dictionaries beside the stage calls control the reduction. Explicit
settings take precedence over worker defaults.

| Stage | Settings and outputs |
| --- | --- |
| Detector1 | Requires ramp fitting and saves RATE. Cleaning is skipped here. `save_rateints` controls optional RATEINTS output. |
| Masks | Choose aperture masking, illumination refinement, and grating extrapolation in `mask_param_nested_dict`. Masks are overwritten when regenerated. |
| Spec2 | Requires cleaning and supplies each exposure's custom mask. Choose `fit_method` and cleaning-output flags in the step dictionary. Pipeline `save_results` defaults to True. |
| Spec3 | Configure the nested step dictionary, including outlier detection. Pipeline products are saved. |
| Extraction | `clip_nan` controls excluded edge rows; its default is 5. Optional `extract_sources=False` enables a separate CAL-based source pass when set to True; `source_significance_threshold=10.0` requires corrected significance strictly above the threshold. |

The notebook's extraction worker runs continuum source detection and writes
`trace_sig2` (corrected sigma) and `non-flat` (masked spatial non-flatness, %)
to each extracted CSV's comment header. These measurements identify spectra
that need inspection before use as sky; they do not alter extracted fluxes.
Unavailable scores are written as `nan` with a reason, and reported in the
worker summary. See [extraction diagnostics](../fixed_slit/README.md).

The mask worker defaults to WCS masking for MSA and fixed slits, illumination
refinement at 5 sigma, and grating extrapolation. Broad fixed-slit strips and
prism strips are off. These worker defaults differ from the standalone mask
builder; see [mask options and limits](../masks/README.md).

Spec2 installs the [combined 1/f patch](patches/README.md) with a weight cap of
4.0 in each worker. It saves `*_rate_after_cleaning.fits`, restores the original
observing-mode metadata in that product, and writes a patch record beside the
mask. `flicker_noise_rms.txt` in L2a compares the original and cleaned RATE
using the custom mask. See [noise report columns](../diagnostics/README.md).

Conflicting cleaning settings or skipped ramp fitting cause failures reported
through crash files and worker return values. Restart the notebook kernel
after updating the package so new workers use the updated code.

## Use the helpers in your own workflow

- [notebook_workers.py](notebook_workers.py) provides stage workers for Detector1,
  mask generation, Spec2, Spec3, and fixed-slit extraction.
- [multiprocessing](multiprocessing) provides `run_pipeline_tasks`,
  `preflight_crds`, and `predownload_crds` for process scheduling and reference
  preparation. Both reference helpers check input-selected reference sizes and
  checksums against CRDS and repair damaged cached files before processing.
  If repairs are needed, a second verification must pass before workers start.
  Checksums read each selected reference in full, so checks take longer on slow
  storage. Scientific settings remain in the calling workflow.
- [execution.py](execution.py) applies parameter dictionaries and checks step failures.
- [associations.py](associations.py) provides `writel3asn` for Level 3 science
  and background associations.
- [detector1_outputs.py](detector1_outputs.py) controls optional RATEINTS saving.

## Acknowledgments

The LEGGOS pipeline script was originally written by Brian Welch and later
updated by Jane Rigby. The multi-processor fixed-slit notebook was originally
written by Brian Welch and heavily edited by Jane Rigby.

The Level 3 association-making function, `writel3asn`, is adapted from 
[David Law's MIRI MRS notebook](https://github.com/STScI-MIRI/MRS-ExampleNB/blob/main/Flight_Notebook1/MRS_FlightNB1.ipynb).
# Discrete fixed-slit sources

`run_extract(..., extract_sources=True)` now prepares source-only S2Ds from the
paired original CALs. It separates transverse pointings and applies CAL detector
v2 within each eligible group before resampling. Background extraction and its
input S2Ds are unchanged. Missing CALs fail explicitly. Source CSV names,
columns, units and header syntax are retained; provenance and corrected S2Ds
are stored under the source output directory.

Generic Stage3 outlier rejection is deliberately skipped for these source-only
products; targeted CAL masks are retained and final resampling uses IVM. Valid
undersampled source ridges were otherwise clipped, biasing the tested continuum
low by about4%. Cache validation rejects products not marked `S_OUTLIR=SKIPPED`.
The main `run_jwst_spec3` default and background products are unchanged. See the
[source rejection policy](../../../docs/experimental/FS_OUTLIER_REJECTION_POLICY.md)
for evidence and the separate red-reference coverage issue.

Use `cal_artifact_detection=False` to disable the detector, or
`cal_based_sources=False` for the explicit legacy combined-S2D path. See the
[fixed-slit documentation](../fixed_slit/README.md#cal-input-for-discrete-sources)
for eligibility, cache products and validation limits.


## Analyze extracted FS sources

Run the standalone `scripts/experimental/source_analysis/analyze_extracted_fs_sources.py` after extraction:

```sh
python scripts/experimental/source_analysis/analyze_extracted_fs_sources.py /path/to/FS_sources --workers 3
```

It analyzes existing spectra, preserving extracted CSVs and sidecars. Review
PNG/CSV/JSON files are written alongside the spectra in their visit subdirectories;
`ASSESSMENT.md` and run records go at the FS_sources root. No notebook run switch
is needed. See [settings, outputs and scientific limits](../fixed_slit/experimental/README.md#standalone-analysis-of-extracted-fs-sources).

## Nod-aware background S2Ds

The fixed-slit notebook now exposes **`FIND_NOD_ARTIFACTS = True`** in its
run-switch cell. With `RUN_LEVEL3=True` and `RUN_EXTRACT=True`,
to regenerate background S2Ds and their median spectra from existing Spec2
CALs. Leave `RUN_LEVEL1`, `RUN_MASKS` and `RUN_LEVEL2` off. Source-spectrum
analysis is separate. Restart the kernel after updating the package.

The Level 3 and extraction cells route this branch to separate directories:
`L3_destripe_nodaware/` and `L3_extracted_nodaware/` (derived from the configured
folder names). Original reduction directories are preserved. Setting the option
back to `False` selects the ordinary directories and original worker behavior.
The extraction cell requires the corrected L3 directory to exist.

`run_jwst_spec3(..., background_nod_aware=True)` installs an instance-local hook
in JWST 3.0.0 Spec3, immediately before the outlier-detection call:

1. Spec3 loads the original association and saves its usual combined CAL.
2. The hook deep-copies the per-source slit container and separates transverse
   pointing groups for **detection only**. CAL detector v2 plus the tested raw-sky
   veto sets `DO_NOT_USE` on the suspect samples in those working copies.
3. The configured Spec3 outlier step runs, followed by resampling and normal
   pipeline 1D extraction. **All association exposures and transverse groups
   remain present.** No brightest-source selection is used for backgrounds.
4. The notebook's unchanged custom median extraction reads the corrected S2D.

Pixel replacement and adaptive trace oversampling are explicitly skipped in
this branch so rejected native samples cannot be replaced or moved before
resampling. Explicit parameters enabling either step raise an error. Outlier
settings, including an explicit outlier skip, are retained. Detector1, dark
subtraction, flat-fielding, Spec2 and 1/f cleaning are not repeated.

This acts on the native **CAL DQ arrays**, which exist. A new DQ extension or
external mask in the S2D is unnecessary: resampling excludes those samples and
retains clean contributors to the same output pixels. Background extraction
and its historical DQ behavior are not changed by this feature.

### Products and diagnostics

- Standard product names and FITS/CSV formats are retained inside the separate
  output directories. Input CAL files and the association membership are unchanged.
- The root combined `*_cal.fits` is saved **before** the added flags. This
  preserves the original CAL input for discrete-source extraction. **Use the
  corrected `*_s2d_extract.csv` for nod-corrected median backgrounds.** A median
  extracted from that root CAL is not corrected by this option.
- `_background_nod_inputs/` contains the flagged working CALs saved before
  outlier rejection. These are diagnostic inputs, not replacements for original
  Spec2 files. Do not feed them back through the detector.
- `*_background_nod_artifacts.json` records exposure membership, transverse
  groups, detector decisions, flags, raw-sky scores and explicit skips. Worker
  progress prints the report path and counts even when notebook warnings are muted.

Only PRISM S200A1/S200A2/S400A1/S1600A1 groups are validated. Other configurations
skip nod detection. Groups with fewer than three distinct nods also skip;
malformed geometry or previously outlier-rejected inputs cause an error rather
than an unreported fallback. A skip does not establish artifact-free data.

The raw-sky threshold (2 combined ERR after a gradient allowance) remains
provisional. It protects broad sky features in the limited tests but misses
some weaker known defects. Native rejection differs from the earlier S2D
footprint-mask experiment because it retains clean contributions. Compare sky
features, coverage and backgrounds before adopting the new products. See the
[background experiment](../../../docs/experimental/BACKGROUND_NOD_ARTIFACTS.md).

## Additional IFU programs

The target launcher accepts arbitrary program IDs and directory names. Extended
source calibration and fixed-slit subtraction are the defaults; use
`leggos_targets --skip-background-subtraction` for calibration and sky-selection review first.
Dedicated IFU sky exposures are calibrated separately into `L2b/bkg`. Preserved
LEGGOS offsets and cube geometry live in `dataset_settings.py`; new targets use
pipeline astrometry and automatic footprints. SUNBURST's historical recorded
offsets remain inactive. See [additional IFU datasets](../../../docs/ADDITIONAL_IFU_DATASETS.md)
for WAZ (02566), Sunburst (02555), and the two-stage preparation/subtraction commands.


## Automatic background-method diagnostics

Science reductions now save the **peripheral IFU** pooled CSVs and review plots
under `<target>/backgrounds/peripheral_IFU/<cube-stem>/`. After measurement,
LEGGOS compares **FS** and **peripheral IFU**, automatically adding a matching
**dedicated IFU pointing** when saved spectra are available. Comparison plots
show raw spectra, smoothed shapes and residual noise; tables use common valid
coverage. This stage does not change the chosen subtraction background.

Run only measurement/comparison across every saved-cube target, without
rerunning the reduction:

```tcsh
python -m nirspec_ninja.pipeline.background_diagnostics \
  --output-root ~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p
```

Add `--reuse-saved-ifu-spectra` to reuse saved spectra, `--measure-only` for extraction
alone, or `--dry-run` to list targets. All PIDs with NOBG cubes are included.
Selection controls are `--peripheral-pixels` (50), `--peripheral-regions` (2),
and `--peripheral-min-distance` (0 arcsec: no fixed minimum). See the
[background guide](../subtract_background/README.md#peripheral-ifu-outputs-and-standalone-batch-processing)
for output paths, defaults, limitations and smoothing controls.
