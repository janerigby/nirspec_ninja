# Pipeline processing on multiple CPUs

These tools run the JWST pipeline on many NIRSpec exposures. The fixed-slit notebook and LEGGOS
script use shared helpers while keeping their own reduction settings.

## Choose a workflow

- The [fixed-slit notebook](../../../Reduce-and-extract_fixedslit-multicores_v2.ipynb) reduces large amounts of NIRSpec fixed slit data. It   runs Detector1, mask generation, Spec2, Spec3 and extraction in separate cells. Source-spectrum analysis is a standalone script.
  It applies 1/f cleaning to RATE data during Spec2.
- The [LEGGOS pipeline](leggos.py) reduces NIRSpec IFS observations of galaxies.  It applies 1/f cleaning
  during Detector1 and has separate IFU and fixed-slit stage settings.  It can use the backgrounds measured in the fixed slits to make background-subtracted IFU data cubes.

See [installation and notebook setup](../../../INSTALL.md) before running.
Set worker counts and scientific parameters in the workflow you use.

## Extract LEGGOS fixed-slit sources

Discrete-source extraction is enabled by default in `leggos.run_pipeline`
(`runfs_sources=True`) and the `nirspec-leggos-targets` workflow. Disable it
with `runfs_sources=False` in Python or `--no-fs-sources` in the target launcher.
The dedicated IFU background-cube launcher keeps this stage disabled.

To extract sources from all existing LEGGOS reductions without rerunning the
reduction or background diagnostics:

```bash
python -u -m nirspec_ninja.pipeline.leggos_extract_fs_sources
```

The default root is `~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p`. To select an
object or another reduction root:

```bash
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

LEGGOS writes slit-median spectra for diffuse-background assessment to
`<target>/FS/extracted_bkg/`, separate from discrete-source extractions in
`FS/sources/`. These medians can retain source contamination; they are not the
reviewed, smoothed background curves used for IFU subtraction.
Combined S2D FITS remain in `FS/L3/`.

The LEGGOS fixed-slit branch creates gradient/continuum plots and a spatial
non-flatness CSV under each object's `FS/diagnostics/`. It also creates an
all-1 `FS_bkg_override.txt` starter table there and prints its path. Existing
override files are preserved, including user edits. Review the plots, then edit
the table if needed: `1` uses a slit with source masking, `0` excludes it from
the candidate background, and `-1` keeps the whole valid slit despite detections.

Rerun diagnostics using these local files, without repeating reduction:

```bash
python -m nirspec_ninja.diagnostics.rerun_leggos_gradients --use-bkg-overrides
```

The normal rerun command always uses the background override files. Add
`--targets OBJECT-DIRECTORY` for one object, or `--grating-smoothing 0.2` to
compare lighter grating-continuum smoothing (default 0.5 microns). PRISM uses
the same robust spline at a default scale of 0.1 microns; change it with
`--prism-smoothing MICRONS`. Starter values are for
review, not automatic confirmation of clean sky.

The exact black curve is saved as `GRATING_FILTER_smoothed_bkg.csv`, including
inferred gap values and interpolation flags. In the LEGGOS driver, enable
`run_bgsub=True, background_source='FS'` to subtract this saved curve; use
`runfs_gradients=False` when reusing a reviewed CSV. Missing matching curves
cause an error. Subtraction defaults to off and retains the unsubtracted cube.

### Worked example: choose the slits used for LEGGOS background subtraction

Paths are relative to each target/position reduction directory:

- `FS/pointings/<id>/diagnostics/FS_bkg_override.txt` controls one pointing and takes precedence when present.
- `FS/diagnostics/FS_bkg_override.txt` supplies shared choices when a pointing has no local override file.

Edit the applicable file, then rerun the diagnostics as shown below to apply
the choices and regenerate the fitted background. Both the FS launcher and
diagnostic rerun command select these files automatically and print the path.

1. After generating the fixed-slit diagnostics, edit
   `<reduction-root>/<object-directory>/FS/diagnostics/FS_bkg_override.txt`.
   Keep its generated target names, grating rows, and column header. For example:

   ```text
   target grating S200A2 S400A1 S1600A1 S200A1
   SGAS1110 G235H 1 0 0 1
   SGAS1110 G395H 0 1 -1 0
   ```

   The G235H fit uses S200A2 and S200A1 with detected source rows masked.
   The G395H fit uses S400A1 with source masking and S1600A1 without source
   masking. `0` excludes a slit from the background fit, while keeping its
   diagnostic plots and extracted products. Ordinary pixel, edge, and gap
   masks still apply to `-1`. Choices apply per object directory and grating,
   rather than per exposure or filter. Edit each position's table separately
   when positions have separate object directories.

2. Apply the edited table and regenerate the fitted background from existing
   L3 products (replace the root and object directory below):

   ```bash
   python -m nirspec_ninja.diagnostics.rerun_leggos_gradients \
     --root /path/to/reduction-root --targets SGAS1110 --use-bkg-overrides
   ```

   Background override files are always used; `--use-bkg-overrides` is now
   an optional compatibility flag. Review the updated plots and
   `GRATING_FILTER_smoothed_bkg.csv` in that object's `FS/diagnostics/`.
   The fit takes a spatial median within each selected slit, then an
   equal-weight median across slits, and smooths the grating spectrum.

3. In the LEGGOS `run_pipeline(...)` call for the same reduction output, set:

   ```python
   run_bgsub=True,
   background_source='FS',
   runfs_gradients=False,
   ```

   These are keyword arguments to the existing call, not a standalone call.
   Subtraction reads the saved fitted CSV, so editing the slit table alone
   does **not** update the background being subtracted: complete step 2 first.
   Keeping `runfs_gradients=False` preserves the reviewed fit during this run;
   diagnostics always use the background override files. Pointing-specific
   files take precedence over the shared object-level override.

See [diagnostic selection and fitting details](../diagnostics/README.md) and
[fixed-slit background subtraction](../subtract_background/README.md).

## Build LEGGOS background-subtracted cubes

The cube-only driver and its LEGGOS dependencies are maintained in this package;
the old `JWST_pipeline` directory is not required. In your JWST environment:

```bash
python -u -m nirspec_ninja.pipeline.leggos_fs_background_cubes --dry-run
python -u -m nirspec_ninja.pipeline.leggos_fs_background_cubes
```

To select one target/position and the existing reduction directory:

```bash
python -u -m nirspec_ninja.pipeline.leggos_fs_background_cubes \
  --targets SGAS1110-IFU-POS1 --output-root /path/to/reductions
```

This skips Detector1, Spec2, cleaning, fixed-slit reductions, extraction, and
gradient diagnostics. It reuses existing `NOBG` cubes and creates additional
`FSBGSUB` cubes under each object's `L3/`. Use `--rebuild-nobg` after changing
CAL inputs, offsets, or cube settings; legacy cubes do not carry a complete
input/settings fingerprint. Matching product names identify reusable cubes.

Before processing, FITS headers produce `background_epochs.csv` at the reduction
root. Each target/position and grating/filter is considered independently.
PROGRAM/OBSERVTN/VISIT identify observing sequences; the earliest exposure's
UTC date names the epoch, so crossing midnight does not split a sequence.
Sequences starting on the same date share an epoch. Distinct dates separated
by weeks/months have separate backgrounds. Different-date sequences less than
two days apart are flagged as ambiguous, rather than silently merged or split.
Resolve these with `--epoch-map path.json`: a JSON object mapping sequence IDs
such as `"03843/002/001"` to reviewed epoch dates such as `"2024-02-27"`.
Assign both ambiguous sequences, either to the same date or to separate dates.
Missing or inconsistent time headers stop processing.

For one epoch, the reviewed `FS/diagnostics/GRATING_FILTER_smoothed_bkg.csv`
is evaluated on the saved cube wavelength grid and subtracted spatially at
each wavelength. No second Spec3 call is needed. If `NOBG` is missing, Spec3
builds it first. WCS, errors and variances are retained; uncovered wavelengths
are flagged or withheld according to `--gap-policy`.

For multiple epochs, first prepare separate fixed-slit products:

```bash
python -u -m nirspec_ninja.pipeline.leggos_fs_background_cubes \
  --prepare-epoch-backgrounds --targets SGAS1110-IFU-POS1 SGAS1110-IFU-POS2
```

This reads existing `FS/L2b/*_cal.fits` and creates `FS/<date-obs>/L2b/`
links, combined 2D spectra in `FS/<date-obs>/L3/`, median extractions in
`FS/<date-obs>/extracted_bkg/`, and `L2_L3_spatial_gradients.png` and fitted
background curves in `FS/<date-obs>/diagnostics/`. It does not build IFU cubes
or copy the old combined background into these directories. Review each epoch's
slit selections and curves, then rerun the ordinary cube command. The diagnostic
rerunner also discovers dated FS directories; `--use-bkg-overrides` uses each
directory's own override table. Regenerate curves after editing selections.

Every multi-epoch configuration requires its own dated curves. Each exposure
receives its epoch's background before Spec3 combines the corrected CALs.
Existing multi-epoch `FSBGSUB` cubes are overwritten; existing `NOBG` cubes
can still provide the reference grid. The SGAS1110 G235H/F170LP POS1/POS2
observations on 2024-02-27 and 2024-05-07 therefore use separate backgrounds.
Other grating/filter configurations are decided from their own headers.
Full reductions that prepare multi-epoch FS diagnostics stop before background
application so the new curves can be reviewed; continue with the cube launcher.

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
  preparation. Scientific settings remain in the calling workflow.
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
