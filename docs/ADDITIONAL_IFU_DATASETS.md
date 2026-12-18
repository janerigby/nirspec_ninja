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

```bash
python -m nirspec_ninja.pipeline.leggos_targets \
  --input-root "$RAW_ROOT" --output-root "$REDUCED_ROOT" \
  --pids 2566 2555 --skip-background-subtraction --dry-run
```

Remove `--dry-run` to calibrate, build unsubtracted reference cubes, and prepare
fixed-slit sky selections. Review the resulting
`FS/backgrounds/<group>/FS_bkg_override.txt` files and diagnostic curves, then:

```bash
python -m nirspec_ninja.pipeline.leggos_fs_background_cubes \
  --output-root "$REDUCED_ROOT" --pids 2566 2555 --dry-run
```

Remove `--dry-run` to apply the saved fixed-slit backgrounds. This reuses the
calibrations rather than rerunning early stages. The full-target driver also
defaults to FS subtraction when `--skip-background-subtraction` is omitted; multi-epoch data
can stop after preparation to request review. Explicit epoch assignments may be
needed for ambiguous adjacent-date visits, using the existing cube launcher's
`--epoch-map` option.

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
