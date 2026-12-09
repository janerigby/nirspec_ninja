# Shared NIRSpec instrument response

These are measurements of the NIRSpec fixed slit PSF and LSF made by Jane Rigby.

`nirspec_instrument` owns the measured spatial PSF, PRISM spectral LSF and
detector dispersion. Reduction, extraction and spectral analysis can use these
without importing a line fitter. Importing this package applies no pipeline patches.

```python
from nirspec_ninja.nirspec_instrument import (
    psf_fwhm_arcsec, convolved_fwhm_arcsec, prism_resolving_power,
    prism_dispersion, NIRSpecPrismResponse,
)

spatial_fwhm = psf_fwhm_arcsec([1., 3., 5.])  # arcsec
R = prism_resolving_power([1., 3., 5.])        # dimensionless, MSA+FS point fit
microns_per_detector_pixel = prism_dispersion([1., 3., 5.])
response = NIRSpecPrismResponse('S200A2', illumination='point')
sigma_um, offsets_um, weights = response.kernel(1.8, scale=.7)
```

For an extended source, supply **intrinsic Gaussian sigma in arcseconds**, after
PSF deconvolution, as a function of observed wavelength:

```python
response = NIRSpecPrismResponse(
    'S200A2', illumination='extended',
    size_wavelength_um=widths.wave_um,
    intrinsic_sigma_arcsec=widths.sigma_intrinsic_arcsec,
)
```

This assumes the along-slit source size maps across the slit with the supplied
`axis_ratio` (default 1), and uses `center_arcsec` for transverse centering.
`kernel(..., illumination='uniform')` gives a diffuse-foreground response.
The kernel contract is Gaussian sigma plus wavelength offsets and normalized
weights; it can be consumed by any spectral forward model.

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
  S200A2 borrows S200A1's slit-specific fit; this is an assumption.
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
PSF and dispersion have their own tabulated coverage. The tables contain
additional spatial-PSF modes, but the packaged spectral LSF implementation is
PRISM only. No IFU spectral calibration is inferred from these fixed-slit/MSA
measurements. The namespace is general; each calibration retains its actual scope.

The real-spectrum line-fitting pilot is S200A2. The transverse size/centering
assumption and empirical PSF uncertainty remain systematic uncertainties.
Source/slit illumination is an approximation, not a full optical model or a
slit-loss correction. Check quadrature convergence for narrow source kernels
and wider apertures; `quadrature_order` is configurable. The default matches
the pilot and treats intrinsic sigma below 0.002 arcsec as unresolved.

The old `nirspec_ninja.fixed_slit.psf` functions remain compatibility imports.
Existing `fixed_slit.redshift.PRISM_R` imports retain their exact legacy values.
