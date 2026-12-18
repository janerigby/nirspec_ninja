# Shared NIRSpec instrument response

These calibrations support spatial and spectral modeling of NIRSpec observations.
They include Jane Rigby's fixed-slit measurements and published grating LSF fits.

`nirspec_instrument` owns the measured spatial PSF, PRISM and grating spectral
LSFs, and detector dispersion. Reduction, extraction and spectral analysis can use these
without importing a line fitter. Importing this package applies no pipeline patches.

## Choose a function

All wavelength arguments are **observed wavelengths in microns**. Resolution
curves accept scalars or arrays and return dimensionless R = wavelength/FWHM.
The two response classes provide full LSF kernels at a single line center.

| Scientific task | Function or class | Output |
|---|---|---|
| Point-source PRISM resolution, fixed slit/MSA | `prism_resolving_power` | R |
| Uniform fixed-slit resolution, PRISM or gratings | `uniform_resolving_power` | Gaussian-fit R, Rigby et al. 2026 Appendix B |
| Point-source grating resolution, IFU or S200A1 | `grating_point_resolving_power` | R, Shajib et al. 2025 |
| Instrumental grating velocity dispersion | `grating_point_sigma_kms` | Gaussian sigma in km/s |
| Uniform IFU grating resolution for a specified slice | `ifu_uniform_resolving_power` | Gaussian-fit R or actual-profile-FWHM R |
| PRISM point, extended, or uniform spectral model | `NIRSpecPrismResponse` | Gaussian sigma, wavelength shifts, weights |
| IFU grating point or uniform spectral model | `NIRSpecIFUResponse` | Gaussian sigma, wavelength shifts, weights |
| Fixed-slit spatial PSF width | `psf_fwhm_arcsec` | FWHM in arcsec |
| Gaussian intrinsic source convolved with spatial PSF | `convolved_fwhm_arcsec` | FWHM in arcsec |
| PRISM native detector dispersion | `prism_dispersion` | microns per detector pixel |

For mode coverage, the convolution method, and a worked example that evaluates
the returned LSF, see the [spectral LSF guide](../../../docs/nirspec_instrument/IFU_LSF.md).
The guide includes a [plot of IFU point-source and uniform-illumination resolution](../../../docs/nirspec_instrument/IFU_LSF.md#calculated-broadening-and-numerical-checks).

## Get spectral resolution curves

```python
import numpy as np
from nirspec_ninja.nirspec_instrument import (
    prism_resolving_power, uniform_resolving_power,
    grating_point_resolving_power, grating_point_sigma_kms,
    ifu_uniform_resolving_power,
)

wave_um = np.array([2.0, 2.3, 2.8])
R_prism_point = prism_resolving_power(wave_um)
R_prism_uniform = uniform_resolving_power(wave_um, disperser='PRISM', slit='S200A1')
R_fs_uniform = uniform_resolving_power(
    wave_um, disperser='G235H', blocking_filter='F170LP', slit='S200A1')
R_ifu_point = grating_point_resolving_power(
    wave_um, disperser='G235H', blocking_filter='F170LP', mode='IFU')
sigma_ifu_kms = grating_point_sigma_kms(
    wave_um, disperser='G235H', blocking_filter='F170LP', mode='IFU')
R_ifu_uniform = ifu_uniform_resolving_power(
    wave_um, disperser='G235H', blocking_filter='F170LP', slice_id=15)
fwhm_ifu_uniform_um = wave_um / R_ifu_uniform
```

Use `mode='FS'` for the Shajib S200A1 point-source grating curve. The IFU has
six Shajib point-source setups: G140M/H–F100LP, G235M/H–F170LP, and
G395M/H–F290LP. Five currently have uniform-illumination tables;
G140M/F100LP awaits a calibrated exposure. There is no IFU PRISM calibration.

No empirical IFU PRISM point-source calibration was identified in the sources
reviewed for this package. The available PRISM calibrations, including Zhou et
al. (2026), concern fixed slits or microshutters. We therefore provide neither
point-source nor uniform-illumination IFU PRISM LSFs. A calibrated PRISM exposure
alone supplies the wavelength mapping, not the missing empirical line width.
See the [IFU PRISM calibration gap](../../../docs/nirspec_instrument/IFU_LSF.md#ifu-prism-calibration-unavailable).

Fixed-slit uniform curves cover those six grating setups, G140M/H–F070LP,
and PRISM, for S200A1, S400A1 and S1600A1.
The S200A2 slit uses the measurements for S200A1.
These published polynomials do not mask wavelength limits or chip gaps.
The IFU uniform tables return NaN outside their detector coverage and in gaps;
unsupported configurations raise `ValueError`.

`slice_id` is a physical IFU slice index from 0 through 29, not a cube spaxel
coordinate. It is required for uniform IFU calls; no extraction weighting is
assumed. For an extraction spanning multiple slices, combine their LSF kernels
with the appropriate illumination weights rather than averaging R.

## Build an LSF for a forward model

```python
from nirspec_ninja.nirspec_instrument import NIRSpecIFUResponse, NIRSpecPrismResponse

ifu_point = NIRSpecIFUResponse('G235H', 'F170LP')
ifu_uniform = NIRSpecIFUResponse(
    'G235H', 'F170LP', illumination='uniform', slice_id=15)
sigma_um, shifts_um, weights = ifu_uniform.kernel(2.3)

prism_uniform = NIRSpecPrismResponse('S200A2', illumination='uniform')
prism_sigma_um, prism_shifts_um, prism_weights = prism_uniform.kernel(1.8)
```

The kernel represents a weighted sum of Gaussians centered at
`line_center_um + shifts_um`, each with standard deviation `sigma_um`.
Weights sum to one. A point-source kernel has one zero shift; a uniform kernel
samples the aperture top hat. Integrate the continuous LSF over your spectrum's
actual wavelength bins before comparing with data. `kernel(..., scale=0.7)`
multiplies the point-source Gaussian sigma by 0.7 and leaves aperture shifts
unchanged. It is an optional model parameter, not a default calibration correction.

For a PRISM extended source, supply **intrinsic Gaussian sigma in arcseconds**,
after PSF deconvolution, as a function of observed wavelength:

```python
prism_extended = NIRSpecPrismResponse(
    'S200A2', illumination='extended',
    size_wavelength_um=[1.0, 3.0, 5.0],
    intrinsic_sigma_arcsec=[0.04, 0.06, 0.08],  # example intrinsic sizes
    axis_ratio=1.0, center_arcsec=0.0,
)
sigma_um, shifts_um, weights = prism_extended.kernel(1.8)
```

`axis_ratio` maps the measured along-slit size to the across-slit size;
`center_arcsec` describes across-slit centering. Uniform illumination does not
require source-size nodes. IFU response models currently support point and
uniform illumination, not finite extended-source size profiles.

## Get spatial widths and detector dispersion

```python
from nirspec_ninja.nirspec_instrument import (
    psf_fwhm_arcsec, convolved_fwhm_arcsec, prism_dispersion,
)

spatial_fwhm = psf_fwhm_arcsec([1., 3., 5.])  # arcsec
observed_fwhm = convolved_fwhm_arcsec([1., 3., 5.], intrinsic_fwhm_arcsec=0.2)
g140h_spatial_fwhm = psf_fwhm_arcsec(1.5, grating='G140H', filt='F100LP')
microns_per_detector_pixel = prism_dispersion([1., 3., 5.])
```

Spatial convolution adds Gaussian **FWHMs** in quadrature; the PRISM response's
source-size input instead takes Gaussian **sigmas**. The PSF functions return
NaN outside tabulated coverage. The dispersion is detector sampling, not
necessarily the wavelength spacing in a rectified spectrum or IFU cube.

## Measurements and provenance

The [calibration notebooks and original reference files](../../../docs/nirspec_instrument/README.md)
are retained in the repository. Machine-readable source hashes are in
`data/provenance.json`. Runtime calibrations are package resources, with no
absolute user paths, live downloads or pickle loading.

- **Spatial PSF:** `Measure_NIRSpec_FS_PSF.ipynb` fits stellar traces in
  wavelength windows in S1600A1 S2Ds resampled by four. Gaussian FWHMs are
  combined by mode/wavelength and converted using `FWHM_pixels / 4 × 0.1 arcsec`.
  `nirspec_PSF_FS_measured_4xsampled.csv` contains these FWHMs, not full PSF images or
  diffraction wings. Interpolation is within each supported mode only; outside
  coverage returns NaN. G140H requires its filter. Unsupported modes raise.
- **Point-source PRISM LSF:** `Measure_NIRSpec_FS_LSF_ptsrc.ipynb` fits PN lines
  from PID 1492 and combines S200A1 measurements with Glidic et al. MSA results.
  The verified MSA+FS polynomial is stored at full pickle precision in
  `data/prism_resolution.json`. The displayed rounded coefficients are
  `R(λ) = 108.10989461 − 84.02944120 λ + 26.37992393 λ²`, with λ in µm.
  `point_calibration='slit'` selects the previous slit-specific polynomials.
  The S200A2 slit uses the measurements for S200A1; this is an assumption.
- **Extended illumination:** `NIRSpec_LSF_from_ptsrc_to_uniform_illum.ipynb`
  convolves the point LSF with an aperture kernel expressed in wavelength units.
  SIAF slit widths are 1.87, 1.88, 3.82 and 15.49 native pixels for S200A1,
  S200A2, S400A1 and S1600A1. The implementation uses the supplied DLDS reference
  to map 0.1 arcsec/native pixel into wavelength shift. A finite intrinsic source
  uses a slit-truncated Gaussian illumination kernel. The optical PSF is already
  in the point LSF and is not added again.
- **Uniform R curves:** the legacy uniform-illumination polynomials summarize
  Gaussian fits to convolved profiles. They are not second moments and must
  not be subtracted as variances. Full kernel convolution is used by the response
  provider. The Gaussian summary is particularly poor for S1600A1.
- **Dispersion:** `jwst_nirspec_prism_disp.fits` provides wavelength and DLDS in
  µm/native detector pixel. This is not automatically the sampling of a
  rectified spectrum. Models must integrate over the actual supplied bin edges.

## Scope and limitations

Spectral PRISM polynomial evaluation is restricted to 0.6–5.3 µm; the spatial
PSF and dispersion have their own tabulated coverage. Grating spectral fits are
provided separately by `spectral_resolution`; their polynomial evaluations require
callers to restrict wavelengths to the appropriate calibrated coverage. IFU point
calibrations use Shajib's IFS measurements, not fixed-slit/MSA measurements.

The real-spectrum line-fitting pilot is S200A2. The transverse size/centering
assumption and empirical PSF uncertainty remain systematic uncertainties.
Source/slit illumination is an approximation, not a full optical model or a
slit-loss correction. Check quadrature convergence for narrow source kernels
and wider apertures; `quadrature_order` is configurable. The default matches
the pilot and treats intrinsic sigma below 0.002 arcsec as unresolved.

The old `nirspec_ninja.fixed_slit.psf` functions remain compatibility imports.
Existing `fixed_slit.redshift.PRISM_R` imports retain their exact legacy values.

## References

- Shajib, A. J., Treu, T., Melo, A., Roberts-Borsani, G., Knabel, S.,
  Cappellari, M., & Frieman, J. A. (2025). “An accurate measurement of the
  spectral resolution of the JWST Near Infrared Spectrograph.”
  *Astronomy & Astrophysics*, **702**, L12.
  [doi:10.1051/0004-6361/202556281](https://doi.org/10.1051/0004-6361/202556281).
  Source of the fixed-slit and IFU grating point-source LSFs.
- Glidic, K., Keyes, T., Zeidler, P., et al. (2025). “Verifying the NIRSpec
  Wavelength Calibration and Resolving Power for Multi-Object Spectroscopy.”
  Space Telescope Science Institute, JWST Technical Report
  **JWST-STScI-009239, SM-12**, dated 17 November 2025; released 22 December 2025.
  Source of the MSA PRISM measurements used in the combined point-source fit.
- Rigby, J., et al. (2026). “Ubiquitous Interstellar Neutral Helium Detected with
  JWST.” *The Astrophysical Journal*, in press. Appendix B supplies the
  definitive fixed-slit uniform-illumination polynomials.
  [arXiv:2608.09587](https://arxiv.org/abs/2608.09587).
- Zhou, H., Wang, X., Pang, Y., et al. (2026). “An empirical calibration of the
  spectral resolution of JWST NIRSpec PRISM.”
  [arXiv:2610.13492v2](https://arxiv.org/abs/2610.13492v2).
  A microshutter calibration; not an IFU LSF calibration.
