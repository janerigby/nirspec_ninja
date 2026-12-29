# nirspec_ninja

## Overview

**`nirspec_ninja` is a set of tools for JWST NIRSpec data reduction and spectral analysis**. Its key features include [querying large datasets](src/nirspec_ninja/archive/README.md), [aggressively reducing large amounts of NIRSpec spectra](src/nirspec_ninja/pipeline/README.md) including IFU and [serendipitous FS observations](src/nirspec_ninja/fixed_slit/README.md) (since the fixed slits are always open), [artifact detection](src/nirspec_ninja/artifacts/README.md), improved 1/f correction through [custom masks](src/nirspec_ninja/masks/README.md), and extraction of  [median backgrounds](src/nirspec_ninja/subtract_background/README.md) and [discrete sources](src/nirspec_ninja/fixed_slit/README.md).

## Organization and capabilities

For a step-by-step LEGGOS reduction, including raw-data downloads and fixed-slit
background subtraction, see [Reduce the LEGGOS NIRSpec data](REDUCE_LEGGOS_NIRSPEC.md).

<pre>
nirspec_ninja/
│
├── <a href="src/nirspec_ninja/archive/README.md">archive/</a>                 Query and download large datasets
├── <a href="src/nirspec_ninja/finder/README.md">finder/</a>                  Make NIRSpec aperture finder charts│
├── <a href="src/nirspec_ninja/pipeline/README.md">pipeline/</a>                Aggressively parallelize JWST reductions
│   ├── <a href="src/nirspec_ninja/pipeline/patches/README.md">patches/</a>                fixes for pipeline bugs
│   └── <a href="src/nirspec_ninja/pipeline/cleanup/README.md">cleanup/</a>                Preview and remove selected reduction intermediates
├── <a href="src/nirspec_ninja/masks/README.md">masks/</a>                   Mask illuminated detector pixels for 1/f correction
├── <a href="src/nirspec_ninja/artifacts/README.md">artifacts/</a>               Detect MSA short glow and column artifacts
├── <a href="src/nirspec_ninja/subtract_background/README.md">subtract_background/</a>     Use FS to estimate & subtract sky background│                            Use fixed-slit measurements of the sky
├── <a href="src/nirspec_ninja/diagnostics/README.md">diagnostics/</a>             Measure gradients and impact of 1/f correction
│
├── <a href="src/nirspec_ninja/fixed_slit/README.md">fixed_slit/</a>              Reduce serendipitous fixed-slit spectra
│                            Extract spectra and assess detected sources
│
├── <a href="src/nirspec_ninja/nirspec_instrument/README.md">nirspec_instrument/</a>      PSF and LSF measurements
│   ├── psf.py               PSF versus wavelength
│   ├── lsf.py               LSFs for point-source and uniform source
│   ├── dispersion.py        spectral resolution
│   └── data/                calibrations
│
└── <a href="src/nirspec_ninja/line_fitting/README.md">line_fitting/</a>            Fit extracted spectra
    ├── model.py             Joint continuum, blends, and wavelength shifts
    ├── profiles.py          Bin-integrated emission profiles
    ├── catalog.py           Line definitions and fitting presets
    ├── fit.py               fluxes and uncertainties
    ├── io.py                Read spectra and preserve native bins
    ├── report.py            Labeled plots and line-flux tables
    ├── cli.py               
    └── data/                Line catalog and PRISM fitting preset

docs/
└── <a href="docs/nirspec_instrument/README.md">nirspec_instrument/</a>      Calibration methods and PSF, LSF notebooks
</pre>

`fixed_slit` and `line_fitting` use the shared `nirspec_instrument` calibrations.
The fitter also accepts other instruments’ response models.


## Experimental source analysis

Source classification, redshift review, wavelength assessment, and the deferred
Balmer/Paschen analysis are organized under
[docs/experimental/source_analysis](docs/experimental/source_analysis/README.md).
Start with its [current handoff](docs/experimental/source_analysis/CONTEXT.md).
The corresponding scripts live in `scripts/experimental/source_analysis/`.

## Getting started

See [INSTALL.md](INSTALL.md) for installation, package imports, and notebook setup.
The links above provide usage instructions for each tool.

## Running the JWST pipeline

`nirspec_ninja` includes tools to run the JWST pipeline:

- A [notebook that aggressively reduces large fixed-slit datasets](Reduce-and-extract_fixedslit-multicores_v2.ipynb).
- A [pipeline that reduces IFU spectra, built for LEGGOS](src/nirspec_ninja/pipeline/leggos.py), with a [cube-only background-subtraction command](src/nirspec_ninja/pipeline/README.md#build-leggos-background-subtracted-cubes).

See the [pipeline README](src/nirspec_ninja/pipeline/README.md) for workflow settings
and the [installation guide](INSTALL.md) for environment setup.

### LEGGOS background smoothing

The shared background fit has independent controls for each disperser family.
All values are **fractions of the measured wavelength span**, not microns:

| Option | Default | Measured span |
| --- | --- | --- |
| `--prism-smoothing` | `0.02` | 2% |
| `--Hsmoothing` | `0.4` | 40% |
| `--Msmoothing` | `0.2` | 20% |

For example, regenerate shared background fits and plots with these defaults:

```tcsh
python -u -m nirspec_ninja.diagnostics.rerun_leggos_gradients --prism-smoothing 0.02 --Hsmoothing 0.4 --Msmoothing 0.2
```

The same options work on `nirspec_ninja.pipeline.leggos_fs` and
`nirspec_ninja.pipeline.leggos_targets`. Omit them to use the defaults.
Larger fractions give stronger smoothing. The span runs from the first to the
last finite wavelength in the combined raw background median, including chip
gaps between them; plots and metadata record the resolved micron scale.
Individual slit spectra remain unsmoothed. The generic `--grating-smoothing`
and `--grating-smoothing-fraction` options have been replaced by the H/M controls.
See the [LEGGOS background-fitting instructions](REDUCE_LEGGOS_NIRSPEC.md#9-refit-the-selected-fixed-slit-backgrounds)
and [diagnostic smoothing details](src/nirspec_ninja/diagnostics/README.md).

## Development notes

- The fixed-slit notebook offers [optional nod-aware background S2Ds](src/nirspec_ninja/pipeline/README.md#nod-aware-background-s2ds),
  using native CAL rejection before Spec3 resampling with separate output directories.
- The standalone [source-analysis script](scripts/experimental/source_analysis/analyze_extracted_fs_sources.py)
  analyzes already extracted FS source spectra and writes review PNGs and
  `ASSESSMENT.md` under `FS_sources/`.
- Discrete-source fixed-slit extraction defaults to CAL detector v2 before
  resampling, separately within each transverse pointing group. Keep the original
  paired `*_cal.fits` beside each `*_s2d.fits`. See the [source extraction defaults](src/nirspec_ninja/fixed_slit/README.md#cal-input-for-discrete-sources)
  for cache products, explicit opt-outs, and the minimum three-nod requirement.
- Generic Spec3 outlier rejection is disabled for fixed-slit source extraction,
  so the previously reported PRISM red-reference issue no longer affects this
  extraction path. See the [source extraction defaults](src/nirspec_ninja/fixed_slit/README.md#cal-input-for-discrete-sources)
  for the current CAL-based rejection method.
- LEGGOS shared-background smoothing uses the disperser-specific fractions above.
  Discrete-source extraction has separate continuum-smoothing settings; see the
  [fixed-slit extraction documentation](src/nirspec_ninja/fixed_slit/README.md#extract-detected-sources)
  for details.

## Contributors

Individuals: Jane Rigby, Brian Welch, Rosalia O'Brien, and Taylor Hutchison  
Teams: TEMPLATES, LEGGOS



## GAI acknowledgement: 
Much of this code was written or adapted using the Codex code assistant version 6.1
