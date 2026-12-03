# Pipeline processing on multiple CPUs

These tools run the JWST pipeline on many NIRSpec exposures. The fixed-slit notebook and LEGGOS
script use shared helpers while keeping their own reduction settings.

## Choose a workflow

- The [fixed-slit notebook](../../../Reduce-and-extract_fixedslit-multicores_v2.ipynb) reduces large amounts of NIRSpec fixed slit data. It   runs Detector1, mask generation, Spec2, Spec3 and extraction in separate cells. Source-spectrum analysis is a standalone script.
  It applies 1/f cleaning to RATE data during Spec2.
- The [LEGGOS script](../../../../JWST_pipeline/run_pipeline_LEGGOS_v3.0.0patched.py) reduces NIRSpec IFS observations of galaxies.  It applies 1/f cleaning
  during Detector1 and has separate IFU and fixed-slit stage settings.

See [installation and notebook setup](../../../INSTALL.md) before running.
Set worker counts and scientific parameters in the workflow you use.

## Review fixed-slit background diagnostics

The LEGGOS fixed-slit branch creates gradient/continuum plots and a spatial
non-flatness CSV under each object's `FS/diagnostics/`. It also creates an
all-1 `FS_bkg_override.txt` starter table there and prints its path. Existing
override files are preserved, including user edits. Review the plots, then edit
the table if needed: `1` uses a slit with source masking, `0` excludes it from
the candidate background, and `-1` keeps the whole valid slit despite detections.

Rerun diagnostics using these local files, without repeating reduction:

```bash
python ~/AI_experiments/Coding/JWST_pipeline/rerun_LEGGOS_gradients.py --use-bkg-overrides
```

The normal rerun command retains the central crowding table. Add
`--targets OBJECT-DIRECTORY` for one object, or `--grating-smoothing 0.2` to
compare lighter grating-continuum smoothing (default 0.5 microns). PRISM is
unchanged. Starter values are for review, not automatic confirmation of clean sky.

The exact black curve is saved as `GRATING_FILTER_smoothed_bkg.csv`, including
inferred gap values and interpolation flags. In the LEGGOS driver, enable
`run_bgsub=True, background_source='FS'` to subtract this saved curve; use
`runfs_gradients=False` when reusing a reviewed CSV. Missing matching curves
cause an error. Subtraction defaults to off and retains the unsubtracted cube.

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

Run the standalone `scripts/analyze_extracted_fs_sources.py` after extraction:

```sh
python scripts/analyze_extracted_fs_sources.py /path/to/FS_sources --workers 3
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
