# nirspec_ninja

## Overview

**`nirspec_ninja` is a set of tools for JWST NIRSpec data reduction and spectral analysis**. Its key features include [querying large datasets](src/nirspec_ninja/archive/README.md), [aggressively reducing large amounts of NIRSpec spectra](src/nirspec_ninja/pipeline/README.md) including IFU and [serendipitous FS observations](src/nirspec_ninja/fixed_slit/README.md) (since the fixed slits are always open), [artifact detection](src/nirspec_ninja/artifacts/README.md), and improved 1/f correction through [custom masks](src/nirspec_ninja/masks/README.md), extracting [median backgrounds](src/nirspec_ninja/subtract_background/README.md) and [discrete sources](src/nirspec_ninja/fixed_slit/README.md).

## Organization and capabilities

<pre>
nirspec_ninja/
│
├── <a href="src/nirspec_ninja/archive/README.md">archive/</a>                 Find and download observations
│                            Query large data sets; retry interrupted downloads
├── <a href="src/nirspec_ninja/finder/README.md">finder/</a>                  Make aperture finder charts
│                            Use WISE or local images
│
├── <a href="src/nirspec_ninja/pipeline/README.md">pipeline/</a>                Run JWST reductions in parallel
│   └── <a href="src/nirspec_ninja/pipeline/patches/README.md">patches/</a>             Optional fixes for pipeline bugs
├── <a href="src/nirspec_ninja/masks/README.md">masks/</a>                   Define illuminated detector regions
│                            Build background-pixel masks for 1/f correction
├── <a href="src/nirspec_ninja/artifacts/README.md">artifacts/</a>               Detect instrumental artifacts
│                            Identify MSA-short glow and column artifacts
├── <a href="src/nirspec_ninja/subtract_background/README.md">subtract_background/</a>     Estimate and subtract sky backgrounds
│                            Use fixed-slit measurements of the sky
├── <a href="src/nirspec_ninja/diagnostics/README.md">diagnostics/</a>             Assess reduction quality
│                            Measure gradients and the impact of 1/f correction
│
├── <a href="src/nirspec_ninja/fixed_slit/README.md">fixed_slit/</a>              Reduce serendipitous fixed-slit spectra
│                            Extract spectra and assess detected sources
│
├── <a href="src/nirspec_ninja/nirspec_instrument/README.md">nirspec_instrument/</a>      PSF and LSF measurements
│   ├── psf.py               Spatial PSF versus wavelength
│   ├── lsf.py               Point and extended-source PRISM LSF
│   ├── dispersion.py        Wavelength dispersion
│   └── data/                Calibration tables and provenance
│
└── <a href="src/nirspec_ninja/line_fitting/README.md">line_fitting/</a>            Fit extracted spectra from any instrument
    ├── model.py             Joint continuum, blends, and wavelength shifts
    ├── profiles.py          Bin-integrated emission profiles
    ├── catalog.py           Line definitions and fitting presets
    ├── fit.py               Nonnegative fluxes and their uncertainties
    ├── io.py                Read spectra and preserve native bins
    ├── report.py            Labeled plots and line-flux tables
    ├── cli.py               Command-line interface
    └── data/                Line catalog and PRISM fitting preset

docs/
└── <a href="docs/nirspec_instrument/README.md">nirspec_instrument/</a>      Calibration methods and original notebooks
</pre>

`fixed_slit` and `line_fitting` use the shared `nirspec_instrument` calibrations.
The fitter also accepts other instruments’ response models.

## Contributors

Individuals: Jane Rigby, Brian Welch, Rosalia O'Brien, and Taylor Hutchison  
Teams: TEMPLATES, LEGGOS

## Getting started

See [INSTALL.md](INSTALL.md) for installation, package imports, and notebook setup.
The links above provide usage instructions for each tool.

## Running the JWST pipeline

`nirspec_ninja` includes tools to run the JWST pipeline:

- A [notebook that aggressively reduces large fixed-slit datasets](Reduce-and-extract_fixedslit-multicores_v2.ipynb).
- A [script that reduces IFU spectra, built for LEGGOS](../JWST_pipeline/run_pipeline_LEGGOS_v3.0.0patched.py).

See the [pipeline README](src/nirspec_ninja/pipeline/README.md) for workflow settings
and the [installation guide](INSTALL.md) for environment setup.

## Development notes

- The fixed-slit notebook offers [optional nod-aware background S2Ds](src/nirspec_ninja/pipeline/README.md#nod-aware-background-s2ds),
  using native CAL rejection before Spec3 resampling with separate output directories.
- The standalone [source-analysis script](scripts/analyze_extracted_fs_sources.py)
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
- Smoothing of the measured background spectrum (prior to background subtraction)
  has been optimized for prism mode, but not for the NIRSpec gratings. The grating
  smoothing scale of 0.5 µm is inherited from the LEGGOS background workflow and
  still needs validation for individual fixed slits. See the
  [fixed-slit extraction documentation](src/nirspec_ninja/fixed_slit/README.md#extract-detected-sources)
  for details.

## GAI acknowledgement: 
Much of this code was written or adapted using the Codex code assistant version 6.1
