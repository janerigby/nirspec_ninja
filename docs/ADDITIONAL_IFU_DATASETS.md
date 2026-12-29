# Reducing additional NIRSpec IFU datasets

The LEGGOS driver now accepts arbitrary program IDs and target directories, using
extended-source calibration and fixed-slit background subtraction by default.
The next datasets are WAZ (PID **02566**) and Sunburst (PID **02555**).
These IDs were supplied by Jane; observation membership has not yet been checked
against the archive or raw FITS headers.

## Astrometry and cube footprints

[dataset_settings.py](../src/nirspec_ninja/pipeline/dataset_settings.py) retains
the active LEGGOS target/grating offsets and fixed cube footprints. Future
reductions of those targets still use them. The ASDF offset schema and existing
LEGGOS output naming are retained. G235H still uses the historical G235M shift.
An unmeasured grating receives zero correction, with a message.

New targets, including WAZ, receive no custom offset file and use automatic cube
footprints. Their cube names use SKYALIGN. Compare the first cubes with reference
imaging and check relative exposure/grating alignment before measuring any new
corrections. These shifts affect spatial registration during cube building;
they do not replace the standard wavelength or IFU distortion calibration.

Sunburst retains the legacy P1 versus P2+P3 membership based on the filename's
`02101/10101` versus `04101/12101/06101/14101` segments. An individual position
can be reduced separately. Unmatched files cause an error instead of being
silently omitted. These segments are filename exposure-group identifiers, not
the program ID. Confirm they describe PID 02555 before production reduction.
Its recorded offsets and custom footprints remain **inactive**, as they were in
the existing driver; their applicability needs scientific review before enabling.

## Prepare, review, then subtract

Use the existing raw layout, `RAW_ROOT/PID02566/<archive-target>/*_uncal.fits`,
and similarly for PID02555. Preserve separate position/background directories.
New directory names are accepted verbatim; known LEGGOS/SUNBURST position names
retain their canonical target identity. A Sunburst archive name not beginning
with SUNBURST needs an explicit mapping before using its legacy position rules.
For direct Python calls, supply `target='SUNBURST'` and `input_directories=[...]`.

Check discovery first:

```tcsh
python -m nirspec_ninja.pipeline.leggos_targets \
  --input-root "$RAW_ROOT" --output-root "$REDUCED_ROOT" \
  --pids 2566 2555 --skip-background-subtraction --dry-run
```

Remove `--dry-run` to calibrate, build unsubtracted reference cubes, and prepare
fixed-slit sky selections. Review the resulting
`FS/backgrounds/<group>/FS_bkg_override.txt` files and diagnostic curves, then:

```tcsh
python -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT" --pids 2566 2555 --dry-run
```

Remove `--dry-run` to apply the validated saved backgrounds. This reuses the
calibrations rather than rerunning early stages. Every launcher defaults to
contemporaneous dedicated IFU sky, otherwise reviewed FS pools. Epochs split at
gaps greater than two days; cross-epoch backgrounds raise an error. Review the
generated aligned selection tables before running. See
[background selection](BACKGROUND_SELECTION.md).

Program IDs accept `2566`, `02566`, or `PID02566`. Without `--pids`, the
full-target driver discovers all PID directories under the input root. The input
root can also be a single PID directory, with no PID argument needed. Use
`--targets` to select particular raw/reduced directory names. Output-directory
collisions between programs are rejected; choose separate reduction roots if
their raw directory names are identical.

## WAZ dedicated backgrounds

Detector1 already separates inputs by `BKGDTARG`. Spec2 now also calibrates
dedicated-background RATEs by default, with `EXTENDED` source type, and saves
their IFU CALs in `L2b/bkg`. Background-only raw directories are supported; they
continue with IFU L3 sky cubes and fixed-slit reductions, using `L2b/bkg` CALs
and `L2a/bkg` RATEs. Products use the usual `L3/` and `FS/` locations within
that background pointing's directory; FITS background flags are preserved.
When a directory contains science inputs, downstream processing uses only the
science exposures, without mixing in its dedicated backgrounds. Detector1 still
skips imprint/leak-calibration ramps, as before.

These background CALs are retained separately from science CALs. They are not
automatically combined with or subtracted from the science. Sky-only pointings
have their own fixed-slit measurements and selections. Fixed-slit subtraction
remains the default science method. The
dedicated backgrounds' suitability for an alternative subtraction needs review
of timing, configuration and sky emission. `--no-dedicated-backgrounds` skips
their Spec2 calibration if explicitly requested.

The new routing and configuration have offline tests. Actual WAZ/Sunburst
reduction quality, including masks for their grating/filter combinations on both
detectors, still needs inspection on real exposures.

## Dedicated sky fixed slits: initial setup when needed

FS subtraction for Sunburst and J1241+2219/WAZ includes eligible selected fixed
slits from their dedicated sky observations. Science-only FS comparison pools
exclude those sky slits. Dedicated IFU subtraction uses the sky pointing's IFU
spectrum. Peripheral subtraction uses the science pointing's own epoch-matched
peripheral measurement; comparison pools may combine science-pointing estimates.

Sunburst uses `SUNBURST1SKY`; J1241+2219/WAZ uses its unambiguous same-family
SKY/BKG/BACKGROUND sibling. Each sky pointing needs its own FS calibration,
pointing S2Ds and reviewed `backgrounds/FS/<group>/FS_bkg_override.txt` choices.
These are upstream inputs, not work to repeat after every pool update.

Set `REDUCED_ROOT` to your reduction directory. If those sky FS products
have not yet been built, use the existing sky RATEs:

```tcsh
python -u -m nirspec_ninja.pipeline.leggos_fs \
  --output-root "$REDUCED_ROOT" \
  --pids 02555 02566 --sky-only
```

Review the sky FS choices. If the CALs and pointing S2Ds already exist, add
`--backgrounds-only` to refit without repeating Spec2, Spec3 or source extraction.
Then run [background preparation](PREPARE_BACKGROUNDS.md). Missing reviewed sky FS inputs are
reported rather than replaced with a science-only subtraction curve.

Sky members must have the same grating/filter and lie within the allowed
two-day science-epoch window. Sky cannot bridge separate science epochs.
Each selected pointing/slit has equal weight, with smoothing after pooling.
Shared pools live at the family directory under `backgrounds/FS/pooled/`,
`backgrounds/FS_no1600/pooled/` or `backgrounds/FS_200/pooled/`.

## Example: both pointings in PID09359

**No PID argument is needed when the input path identifies the program.**
Point `--input-root` directly to `PID09359`. Alternatively, supply the parent
directory and use `--pids 09359` to select only that program.

After completing the environment and reference-cache setup in [steps 1–3 of the LEGGOS guide](../REDUCE_LEGGOS_NIRSPEC.md#1-install-the-stsci-jwst-pipeline-currently-v300),
use your existing raw data:

```tcsh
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

Follow [steps 7–9 of the LEGGOS guide](../REDUCE_LEGGOS_NIRSPEC.md#7-make-finder-charts-to-identify-contaminated-fixed-slits) using the same `REDUCED_ROOT` to inspect the slit selections
and refit the backgrounds. Prepare and validate the isolated reduction root,
then subtract backgrounds for this program:

```tcsh
python -u -m nirspec_ninja.pipeline.prepare_backgrounds \
  --output-root "$REDUCED_ROOT"
python -u -m nirspec_ninja.pipeline.background_subtract_IFUcubes \
  --output-root "$REDUCED_ROOT" --pids 09359
```

The cube launcher reads existing calibrated products; it does not need
`--input-root` or `--skip-background-subtraction`.

