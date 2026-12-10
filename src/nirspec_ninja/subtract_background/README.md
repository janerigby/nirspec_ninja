# Sky background estimation and subtraction

These tools estimate sky brightness from fixed-slit spectra or subtract a
supplied sky spectrum from NIRSpec IFU data.

## Estimate sky from the fixed slits

### Use the reviewed smooth background

First [inspect the fixed-slit diagnostics](../diagnostics/README.md), edit the
slit choices if needed, and rerun them. This matters because always-open slits
can contain sources, and smooth spatial gradients can trigger false detections.
As a provisional criterion, consider rejecting backgrounds with masked spatial
non-flatness above approximately 8%; this requires further testing and is not
an automatic cut. See the diagnostic guide for the initial comparison and limitations.
The black spectrum is saved as `FS/diagnostics/GRATING_FILTER_smoothed_bkg.csv`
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
Custom providers write `BGSUB` products; the saved-FS workflow writes
`FSBGSUB`. The legacy single expected-background file cannot be used for a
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
