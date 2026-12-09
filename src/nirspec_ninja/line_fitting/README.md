# Emission-line fitting of extracted 1D spectra

Experimental joint continuum and emission-line fitting, independent of fixed
slits and of any particular instrument. The fitter accepts native wavelength
bins, fν and its uncertainty, a line catalog, and a supplied response provider.
No extraction, source selection, redshift search or background reduction is run.

## Features

- Integrated feature fluxes are fitted directly, in 10⁻¹⁷ erg s⁻¹ cm⁻².
- Every source and foreground amplitude is nonnegative.
- Components can share a total flux with fixed branching ratios or fitted
  bounded component ratios/fractions. A doublet-total coefficient is explicitly
  a total, not the flux of its first transition.
- A common redshift and constrained wavelength offsets shared by line groups
  accommodate calibration uncertainty; an anchor group removes degeneracy.
- A smooth continuum is fitted simultaneously, with optional curvature
  regularization. Profiles are integrated over the actual native bin edges.
- The LSF scale can be narrower than nominal. Gaussian response providers work
  for other spectra; NIRSpec calibrations are provided separately by
  `nirspec_ninja.nirspec_instrument`.
- Observed-frame foreground He I and asymmetric PAH emission are opt-in,
  nonnegative nuisance components. No broad sky masks are automatically imposed.
- Conditional parametric bootstrap errors, feature covariance and optional
  approximate profile upper limits accompany one wavelength-sorted table.
- Report refresh uses saved results and updates fixed output filenames in place.

## Python API: another spectral response

```python
import numpy as np
from nirspec_ninja.line_fitting import (
    Spectrum, Line, FitConfig, LineFitter, GaussianResponse, fit_spectrum,
)
from nirspec_ninja.line_fitting.report import write_report

spectrum = Spectrum.from_csv('spectrum.csv', flux_unit='uJy')
knots = np.linspace(spectrum.wavelength_um[spectrum.usable].min(),
                    spectrum.wavelength_um[spectrum.usable].max(), 8)
lines = [Line('Halpha', (.656461,), group='optical', label='Hα')]
model = LineFitter(
    spectrum.wavelength_um, spectrum.edges_um,
    spectrum.flux_ujy, spectrum.error_ujy, spectrum.usable,
    lines=lines, response=GaussianResponse(resolving_power=150.),
    config=FitConfig(redshift=1., continuum_knots_um=knots,
                     anchor_group='optical'),
)
result = fit_spectrum(model, bootstrap=100, seed=42)
result.write('results')
write_report('results')
```

A custom response implements
`kernel(center_um, scale, illumination) -> (sigma_um, offsets_um, weights)`.
The forward model treats those values as a Gaussian convolved with a weighted
wavelength-shift distribution. The instrument package does not import the fitter.

## Command line: PRISM

For a point-source fit, run from the repository root:

```sh
python scripts/fit_prism_lines.py spectrum.csv \
    --redshift 1.734 --slit S200A2 --foreground \
    --bootstrap 160 --upper-limits --output results
python scripts/fit_prism_lines.py --refresh --output results
```

To include measured source extent, supply `--spatial-widths` and optionally
`--spatial-likelihoods`:

```sh
python scripts/fit_prism_lines.py spectrum.csv \
    --redshift 1.734 --slit S200A2 --foreground \
    --spatial-widths spatial_widths.csv \
    --spatial-likelihoods spatial_likelihoods.npz \
    --bootstrap 160 --upper-limits --output results

python scripts/fit_prism_lines.py --refresh --output results
```

An installed package also provides `nirspec-fit-lines` and
`python -m nirspec_ninja.line_fitting` with the same arguments.

Only `spectrum`, `--redshift`, `--slit` and `--output` are required for a
point-source PRISM fit. Spatial inputs and foreground components are optional.
Without spatial widths the response is explicitly point-source. Spatial widths
must be **intrinsic angular sigma**, with CSV columns `wave_um` and
`sigma_intrinsic_arcsec`; the optional NPZ contains `sigma_grid` and `delta_chi2`.
Those likelihoods are sampled independently during uncertainty refits. They are
not a new extraction or an automatic spatial-width measurement.

The input CSV uses `wave` (µm), `fnu` and `fnu_err`. Flux units come from `##BUNIT`
or `--flux-unit`. Optional `bin_lo_um`/`bin_hi_um` preserve supplied bin edges;
otherwise they are inferred before removing invalid flux samples. `--exclude`
adds only explicitly requested observed-wavelength exclusions. The NIRSpec CLI
uses 0.65–5.3 µm; out-of-coverage catalog features are recorded as exclusions.

`--resolving-power R` selects a generic Gaussian response instead of requiring
`--slit`. More flexible instruments and line lists can use the Python API.
`--line-catalog` accepts the same CSV schema as `data/lines.csv`.

## Configuration and outputs

`data/lines.csv` includes the pilot's optical, Paschen, Brackett and optional
foreground features, vacuum wavelengths, branching ratios and explicit blend
rules. `prism_config()` loads the pilot's continuum and nuisance configuration;
these are configurable assumptions, not universal defaults. In particular its
continuum bounds/regularization are in µJy and were selected for a faint source.
Use `FitConfig` to choose appropriate bounds/scales for brighter or other spectra.

`fit_spectrum()` returns the optimized parameters and bootstrap samples.
Its `response_sampler` callback can propagate independent size/calibration
likelihoods. `FitResult.write()` updates `model.csv`, `fit_parameters.npz`,
`fit_summary.json`, `line_measurements.csv` and `flux_covariance.csv`.
`write_report()` produces `REPORT.md` and `fit_overview.png` without another fit.
Output directories are selected by the caller, with no automatic version suffixes.

## Catalog batch results

`scripts/experimental/source_analysis/extend_hydrogen_limits.py LINE_RESULTS --output OUTPUT` selects a
detected Paschen anchor without requiring Balmer detections. Below S/N=3,
covered blue lines receive approximate 3-sigma-equivalent profile flux upper
limits (delta robust deviance=9) and joint-profile Av lower limits. Halpha
profiling varies the NII fraction, and Av profiling retains the uncertain
Paschen amplitude. A zero-anchor-flux check prevents false finite Av bounds.
Alternative nuisance solutions trigger baseline refinement; ambiguous numerical
boundaries are retried with nearby nuisance warm starts. No bootstrap quantile
is used as a flux upper limit, and missing coverage is not a nondetection.
The report distinguishes measurements, finite lower bounds, flux-only limits,
and unresolved profiles. `limits_by_source.pkl` preserves assessment source IDs
as dictionary keys. The original selected sample is retained, so this does not
provide a complete dust-selected catalog. Limits use the existing robust fitter
objective and remain conditional approximations, without systematic errors.

`scripts/experimental/source_analysis/compare_hydrogen_pair_attenuation.py LINE_RESULTS --output OUTPUT`
compares Av from Halpha/Hbeta with Paschen-only and Paschen/Halpha pairs.
It uses the Case B inputs saved by `plot_hydrogen_attenuation.py` and assumes
CCM89 Rv=3.1, matching the law used in Reddy Figure 6. No empirical curve or
long-wavelength normalization is fitted. Negative Av remains visible as a
line-ratio diagnostic. Joint bootstrap clouds preserve the covariance from
shared lines and Halpha deblending; segments show 16–84% estimator ranges,
which need not bracket the nominal fit. Source IDs and all pair estimates
are saved in CSVs and a source-keyed DataFrame dictionary. Stellar absorption
and slit-loss/calibration systematics are not included.

`scripts/experimental/source_analysis/plot_hydrogen_attenuation.py LINE_RESULTS --output OUTPUT` explores
attenuation using isolated/model-deblended HI features at S/N>=3. It requires
PyNeb, dust_extinction and extinction. Case B ratios use Hummer–Storey data at
15000 K and 100 cm^-3. Halpha deblending and flux covariance use the full saved
bootstrap draws. The empirical monotone fifth-order inverse-wavelength shape
and the linear/quadratic zero-at-2.8-micron normalizations follow Reddy et al.,
DOI 10.3847/1538-4357/ae38da, Sections 4.1 and 4.4. No covering model is used.
This extension needs >=5 HI lines and optical wavelength support; it records
all other input spectra without inventing a curve. The main display uses a
descriptive E(B-V)/bootstrap SD>3 stability cut; all fitted curves and line-flux
residuals are shown separately. Poor flux fits are explicitly flagged: their
illustrative mean must not be interpreted as a measured attenuation law.
`--refresh` redraws saved results without refitting. Stellar absorption is
ignored for this initial experiment, and calibration/slit-loss/model systematics
are not included in the conditional bootstrap uncertainties.

`scripts/experimental/source_analysis/fit_precise_galaxy_lines.py CATALOG --output OUTPUT` fits all catalog
Good galaxies with human-believable redshifts, then selects those with at least
three source features having bootstrap SD / flux <0.20 and >=80% modeled
profile coverage. It uses 100 conditional bootstrap refits, the pilot joint
continuum/line model, expanded continuum bounds, and existing artifact masks.
Blends and tied doublets count once. `precise_lines_by_source.pkl` contains
qualifying feature tables; `line_measurements_by_source.pkl` contains all fitted
features for the selected sources. Both are keyed by assessment source ID.
`REPORT.md`, `selected_sources.csv`, `precise_lines.csv`, and per-source reports
provide measurements and fit diagnostics. `screening_manifest.json` records
every candidate outcome, including failures; `manifest.json` lists the selected
sample. Existing completed fits can be resumed with matching spectra and
bootstrap counts. Statistical precision does not include model/calibration
systematics or establish independent detections of blended transitions.

For a continuum-only first pass, `scripts/experimental/source_analysis/fit_good_source_continua.py CATALOG
--output OUTPUT` selects Good sources with existing detected features, masks
catalog lines at the saved redshift and the previous observed detection, and
fits only the continuum. It preserves artifact exclusions and expands continuum
bounds for bright spectra. Pilot interior spline knots inside excluded bins
are removed to avoid unsupported oscillation. `REVIEW.html` shows all sources;
`all_continua.png` provides a single overview. `continua_by_source.pkl` holds a
dictionary of DataFrames keyed by assessment source ID, including exact masks
and fitted continuum. Masks depend on provisional redshifts, the bundled catalog
lacks UV lines, and continuum interpolation across broad masked gaps needs review.

`scripts/experimental/source_analysis/fit_good_source_lines.py` runs on catalog Good sources with an existing
`line_status=detected` measurement. Choose `--selection detected` or
`--selection believable-detected` to additionally require a human-accepted
redshift. These detections are preliminary; especially in stars they need not
represent real source emission. Fits use the catalog redshift with the existing
local redshift freedom, point-source PRISM response and 100 bootstrap refits.
`--widen-continuum-bounds` expands the pilot bounds to contain the measured
flux ±5 supplied errors; continuum regularization otherwise stays unchanged.

The output contains a manifest, per-source standard fit products, and
`line_measurements_by_source.pkl`, a dictionary of DataFrames:

```python
import pandas as pd
results = pd.read_pickle('OUTPUT/line_measurements_by_source.pkl')
# Keys match the Source column in ASSESSMENT.md exactly.
```

Alternatively, load the CSVs without pickle:

```python
from nirspec_ninja.line_fitting import load_line_results
results = load_line_results('OUTPUT')
```

The loader raises for failed or incomplete batches. Each table retains the
standard measurement columns and flux units (erg s⁻¹ cm⁻²), with its source ID
and fit summary in `table.attrs`. Use pickle only for trusted local outputs.

## Instrument response and provenance

[Shared instrument-response documentation](../nirspec_instrument/README.md)
describes the empirical PSF/LSF measurements, detector dispersion and illumination
convolution. The supplied [measurement notebooks and reference provenance](../../../docs/nirspec_instrument/README.md)
are retained alongside portable packaged calibration tables. Existing
`fixed_slit.psf` imports remain compatible.

## Scientific status

The numerical model was ported from the VID05015024001/S200A2 pilot and checked
against its saved spectrum, including point/extended/uniform responses and the
existing Balmer-absorption sensitivity. Generic synthetic spectra test the
instrument-independent path. This is not yet a validated survey-wide fitter.

Bootstrap distributions are conditional estimator simulations, not Bayesian
posterior samples. Their quantiles are not calibrated upper limits. Optional
profile limits use a 2.71 robust-deviance threshold and are approximate near a
nonnegative boundary or under robust fitting. Spectral correlation can be
approximated by AR1 while retaining the supplied marginal uncertainty. Full
resampling covariance, source-geometry uncertainty, stellar absorption and
calibration systematics need appropriate external information and validation.
The package applies no extinction, aperture or slit-loss corrections.
