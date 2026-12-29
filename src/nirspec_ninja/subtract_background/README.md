# Sky background estimation and subtraction


JWST observations have a sky background that is often brighter than the target; it's comprised of 
Zodiacal and Galactic emission, with telescope self-emission at wavelengths >~4 micron.
The sky background should be measured and subtracted from NIRSpec IFU observations.
These tools measure backgrounds, compare background methods, smooth the measured background spectrum, and subtract
it from science data cubes.  Since it's not obvious which background method should be best,
the tools use multiple methods and let the user compare them.


## Methods of measuring backgrounds

| Method | Measurements |
| --- | --- |
| **FS** | Fixed slit backgrounds from S200A1, S200A2, S400A1, S1600A1 |
| **FS_no1600** | Fixed slit, excluding S1600A1 |
| **FS_200** | Fixed slit, only S200A[12] |
| **Peripheral IFU** | Edges of IFU in science pointings, far from bright emission |
| **Dedicated IFU** | A dedicated IFU sky pointing |

Inspect the [FS diagnostics](../diagnostics/README.md) for source contamination
and spatial gradients. For each background group, edit
`backgrounds/FS/<group>/FS_bkg_override.txt` to choose which slit measurements
to include and whether to mask sources, then regenerate the backgrounds.
The same choices apply to FS, FS_no1600 and FS_200, restricted to the slits in
the table. If your chosen variant has no usable measurements, revise the slit
selections or choose another background method; the code will not substitute FS.

Each slit background spectrum is a spatial median of the selected pixels. S200B1 is excluded
from all three FS methods.

Peripheral IFU defaults to two 50-pixel patches per disconnected footprint,
selected by distance from bright continuum and line emission. Controls are
`--peripheral-pixels`, `--peripheral-regions` and `--peripheral-min-distance`
(arcsec; default 0). At 0.1 arcsec sampling, 50 pixels cover 0.5 arcsec².
Candidates exclude the two-pixel perimeter and require at least 80% of the best
spectral coverage in their footprint. Overlapping pointings form one footprint.
These provisional choices do not guarantee uncontaminated sky: diffuse emission
and source wings can remain. Peripheral IFU supplies comparisons, not automatic
subtraction. See the
[contamination investigation](backgrounds_from_IFU_contam_investigation_report.md).

Dedicated IFU takes a spatial median at each wavelength, excluding two pixel
layers along the coverage boundary. It does not automatically mask sources.

All methods report MJy/sr. Default smoothing fractions of the measured wavelength
span are **0.02 for PRISM, 0.2 for M and 0.4 for H**, using a robust cubic spline.
Set these with
`--prism-smoothing`, `--Msmoothing` and `--Hsmoothing`.

## How background pools work

Measurements remain separate by grating/filter and observing epoch. A gap
greater than **two days** starts a new epoch. FS pools give equal weight to
each selected pointing/slit, then smooth the combined spectrum. Peripheral
pools take the median of all retained candidate pixels in each cube, then pool
the raw cube estimates with equal weight per cube, keeping epochs and spatial
samplings separate.

For science pointings A–D, peripheral IFU uses their selected regions; dedicated
IFU uses only the sky pointing. Sunburst and J1241/WAZ FS subtraction pools also
include eligible fixed slits from the dedicated sky pointing. **FS comparison
pools use science pointings only.** The methods are not combined into one sky
estimate.

Science-only FS pools are saved in `backgrounds/FS_scipointings/`,
`backgrounds/FS_no1600_scipointings/`, and `backgrounds/FS_200_scipointings/`.
The corresponding `FS/`, `FS_no1600/`, and `FS_200/` directories retain the
subtraction backgrounds, which can include eligible sky-pointing measurements.
Plots and comparison statistics remain in `backgrounds/comparisons/`.

For routine updates, the [preparation command](../../../docs/PREPARE_BACKGROUNDS.md)
shares one membership plan and slit extraction across all FS methods, reuses valid
pools, and reports readiness for every selected target. Pool replacements are
published only after validation; failed updates preserve the previous completed set.

Normal preparation reads and writes only these names. Convert older trees once
using the separate migration tool (preview by default):

```tcsh
python -m nirspec_ninja.pipeline.migrate_background_layout --output-root "$REDUCED_ROOT"
python -m nirspec_ninja.pipeline.migrate_background_layout --output-root "$REDUCED_ROOT" --apply
```

The tool backs up affected originals, preserves reviewed choices and spectral
values, and reports conflicting copies before changing files. See the
[migration guide](../../../docs/BACKGROUND_LAYOUT_MIGRATION.md). Older background
locations and archived subtrees are not searched by normal processing.

## LEGGOS workflow: prepare and subtract backgrounds

For plot adjustments, redraw the peripheral IFU diagnostic pages and
background-method comparisons without extraction, pooling, or smoothing fits:

```tcsh
tcsh ~/AI_experiments/Coding/nirspec_ninja/scripts/replot_backgrounds.tcsh ~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p
```

This calls `background_diagnostics --plots-only` and uses saved spectra, region
masks, diagnostic images, comparison fits, and summary-table values. Measurements
and their cache records remain unchanged. Older outputs need one
`redo_backgrounds.tcsh` run to save the plot inputs first. Missing plot inputs
raise an error; this mode never silently remeasures. Use `--targets NAME ...`
to limit the run. This redraws the peripheral candidate pages and method
comparisons, rather than the separate FS extraction or pool-component plots.

Use the JWST Python environment and review the FS slit selections above.

```tcsh
set REDUCED_ROOT = ~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p

# Prepare single-epoch cubes and IFU background spectra from existing CALs.
# Skip this step if those products are already current.
python -m nirspec_ninja.pipeline.epoch_cubes --output-root "$REDUCED_ROOT"

# After editing FS slit choices: update backgrounds, pools and comparisons.
# Unchanged peripheral IFU measurements and saved dedicated IFU spectra are reused.
python -m nirspec_ninja.pipeline.background_diagnostics --output-root "$REDUCED_ROOT"

# Validate subtraction choices.
python -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT" --dry-run
```

Review `background_selection.csv` before applying the backgrounds:

```tcsh
# Apply the reviewed backgrounds and build background-subtracted science cubes.
python -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT"
```

Use `--targets NAME ...` to restrict processing. Diagnostics update background
measurements and comparisons; they do not build cubes or subtract science data.

Automatic selection prefers contemporaneous dedicated IFU sky, otherwise FS.
Missing expected sky and cross-epoch assignments raise errors. Select an FS
variant with `--background-source FS_200` or `FS_no1600`.

One epoch with one background assignment permits direct cube subtraction.
Otherwise, each CAL exposure receives its contemporaneous background before
cube combination. The correction is spatially uniform and wavelength dependent.
Multi-epoch `NOBG` cubes remain available but are not used to measure backgrounds.
Existing background spectra and region selections stay in place; new epoch
measurements replace them in automatic selection. See
[selection and cube provenance](../../../docs/BACKGROUND_SELECTION.md).

## One-off commands

Use these to repeat individual measurements or comparisons. They are not
additional steps in the LEGGOS sequence above.

```tcsh
set REDUCED_ROOT = ~/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p
```

### Measure a dedicated IFU background

To measure saved single-epoch sky cubes:

```tcsh
python -m nirspec_ninja.subtract_background.ifu_background \
  "$REDUCED_ROOT/J1241+2219-BACKGROUND"
```

This writes raw and smoothed background spectra, spatial scatter/counts, and diagnostic
plots under `backgrounds/dedicated_IFU/<sky-target>/<cube-stem>/`. Inspect the
spatial residuals and background spectra before subtraction. Mixed-epoch cubes are rejected.
A sky pointing may retain `BKGDTARG=False` in its headers.

### Peripheral IFU outputs and standalone batch processing

Use one command, `background_diagnostics`, with the mode that fits your task:

| Mode | When to use it |
| --- | --- |
| Default, no mode flag | You changed FS slit selections and want updated backgrounds, pools and comparisons. |
| `--redo-all` | You suspect saved measurements are stale and want all backgrounds remeasured. |
| `--plots-only` | Redraw peripheral IFU pages and method comparisons using saved plot inputs, without extraction, pooling, or fitting. |
| `--compare-saved-backgrounds` | You want different comparison smoothing or displayed methods, using saved background spectra. |

These are alternatives, not successive steps. The default command appears in
the LEGGOS workflow above. For a complete remeasurement:

```tcsh
# Remeasure backgrounds from saved calibrated products; rebuild pools and comparisons.
python -m nirspec_ninja.pipeline.background_diagnostics \
  --output-root "$REDUCED_ROOT" --redo-all
```

For comparison changes only:

```tcsh
# Compare saved backgrounds with different M-grating smoothing and all FS methods.
# Do not extract backgrounds or rebuild pools.
python -m nirspec_ninja.pipeline.background_diagnostics \
  --output-root "$REDUCED_ROOT" --compare-saved-backgrounds \
  --Msmoothing 0.3 --include-other-fs
```

The saved-background mode refits comparison curves and writes plots and metrics.
It leaves background measurements, pools and subtraction fits unchanged. It can
run without science cubes when the saved products identify their observing epochs.
After changing slit selections, use the default mode first.

Add `--targets SGAS1050` to work on one target, or `--dry-run` to list targets.
Results and failures are recorded in `background_methods_summary.json`.
The older `redo_backgrounds.tcsh` and `regenerate_background_comparisons.tcsh`
commands remain compatibility wrappers for `--redo-all` and
`--compare-saved-backgrounds`, respectively.

Peripheral IFU background spectra and diagnostics are saved under
`backgrounds/peripheral_IFU/<cube-stem>/`; `regions/` holds candidate masks and
selections. Fields without suitable regions are reported as unavailable, not
replaced by full-field medians.

### Exploratory tools

- [source_free_background.py](source_free_background.py): brightness-masked
  science-field medians. Review the provisional masks; diffuse emission can escape.
- [distant_sky.py](distant_sky.py): candidate regions ranked by angular distance
  from bright emission. Distance alone does not establish clean sky.
- [try_combined_backgrounds.py](../../../scripts/try_combined_backgrounds.py):
  experimental equal-weight FS + dedicated IFU estimates. These are separate
  diagnostic products, not automatic subtraction backgrounds; equal weights
  do not establish a noise optimum or predict an SNR gain.

## Read the comparison plots

Default plots show **FS_200 (black), peripheral IFU (green), and dedicated IFU
(red)**. Add `--include-other-fs` to include FS and FS_no1600. All measured methods
remain in the metric CSVs. Outputs are saved under
`backgrounds/comparisons/<epoch>/` as comparison PNGs and noise-metric CSVs.

Comparison fits use the same absolute smoothing scale for each grating/filter;
the fractions above apply to the outer wavelength span of common measured
coverage. Subtraction fits are unchanged. The chart uses common measured coverage,
excluding gaps and interpolated estimates. CSV statistics use pairwise coverage
and can therefore differ from the chart.

Residuals are raw minus smoothed background spectra. Robust scatter is 1.4826 MAD; RMS is
not recentered. Adjacent-bin noise is the robust scatter of consecutive residual
differences divided by √2, without crossing gaps. Native bins have equal weight.
Chart ratios are relative to the smallest displayed scatter.
Sampling, spectral correlations,
smoothing and residual source emission affect these statistics; they are not
background uncertainties. Sky area and area × integration time sum accepted
contributions, not independent samples or unique footprints.

## Outputs and limitations

Background spectra use `GRATING_FILTER_median_bkg.csv` and
`GRATING_FILTER_smoothed_bkg.csv`. Missing-coverage estimates are marked
`interpolated=1`; extrapolation beyond measured coverage is not permitted.
Spatial scatter is not an uncertainty on the median or fitted background.
Background-fit uncertainty is not added to science ERR.

Subtraction preserves `NOBG` cubes and writes `BGSUB`, `BGSUB_FS_200` or
`BGSUB_FS_no1600`. FITS headers record the method (`BGSOURCE`), input background spectrum
(`BGFILE`), epoch (`BGEPOCH`) and subtraction stage (`BGAPPLY`).
Uncovered wavelengths are flagged by default;
`--gap-policy withhold` withholds the product instead. See the
[output layout](../../../docs/BACKGROUND_OUTPUT_LAYOUT.md) for paths.

