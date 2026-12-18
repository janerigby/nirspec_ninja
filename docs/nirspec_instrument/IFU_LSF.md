# NIRSpec spectral resolution

We provide line spread functions (LSFs) for modeling the instrumental broadening
of NIRSpec spectra, accounting for whether a source is unresolved or uniformly
illuminates the aperture.

For the fixed slits, we import point-source grating LSFs from Shajib et al.
(2025) and uniform-illumination resolution fits from Rigby et al. (2026).
The point-source PRISM calibration combines Rigby's fixed-slit measurements
with the microshutter measurements of Glidic et al. (2025). The packaged
uniform-illumination fits apply to the fixed slits; we do not supply a separate
uniform-illumination microshutter calibration.

For the IFU, we import point-source grating LSFs from Shajib et al. (2025)
and adapt the convolution technique of Rigby et al. (2026) to calculate LSFs
for uniform illumination. We use the calibrated IFU optical mapping to express
the slice width in wavelength units, then convolve the point-source Gaussian
LSF with a top hat of that width. These IFU uniform-illumination LSFs are
calculated approximations, rather than direct measurements; coverage and
limitations are described below.

## Fixed-slit LSF for uniform illumination

We use the polynomials published in Appendix B of Rigby et al. (2026) to
calculate resolving power R for uniformly illuminated fixed slits. Wavelength
is in microns and R is dimensionless.

```python
from nirspec_ninja.nirspec_instrument import uniform_resolving_power
R = uniform_resolving_power(
    [1., 1.5], disperser='G140H', blocking_filter='F100LP', slit='S200A1')
R_prism = uniform_resolving_power([1., 3., 5.], disperser='PRISM')
```

All eight grating/filter setups and PRISM have S200A1, S400A1 and S1600A1
coefficients. The S200A2 slit uses the measurements for S200A1.
These are Gaussian fits to the convolved LSF, not measurements of second moments.
For S1600A1 the profile can depart substantially from a Gaussian.
Polynomial evaluation alone does not enforce wavelength coverage or chip gaps.

## IFU LSF for point source

`grating_point_sigma_kms` and `grating_point_resolving_power` implement
Shajib et al. (2025), Table 1 and Eq. 2. The instrumental velocity dispersion,
corrected for the planetary nebula's intrinsic line width of 6.90 km/s, is

`sqrt((sigma_pivot / (1 + alpha * (lambda_um - pivot_um)))**2 - 6.90**2)`.

R = c / (sqrt(8 ln 2) sigma), using c = 299792.458 km/s. Six IFU setups
are available: G140M/H–F100LP, G235M/H–F170LP, G395M/H–F290LP.
FS point curves are also available using `mode='FS'` (including F070LP).
No IFU PRISM curve is inferred. Parameter covariance and intrinsic scatter
are not propagated. Users must restrict evaluation to calibrated coverage.

```python
from nirspec_ninja.nirspec_instrument import (
    grating_point_resolving_power, grating_point_sigma_kms, NIRSpecIFUResponse,
)

# All wavelengths are observed wavelengths in microns; R is dimensionless.
wave_um = [2.0, 2.3, 2.8]
R_point = grating_point_resolving_power(
    wave_um, disperser='G235H', blocking_filter='F170LP', mode='IFU')
sigma_kms = grating_point_sigma_kms(
    wave_um, disperser='G235H', blocking_filter='F170LP', mode='IFU')
# Use mode='FS' for Shajib's S200A1 fixed-slit point-source calibration.

lsf = NIRSpecIFUResponse('G235H', 'F170LP')
sigma_um, offsets_um, weights = lsf.kernel(2.3)
```

Use the R function for a resolution curve or a Gaussian FWHM estimate
(`FWHM_um = wave_um / R_point`, with NumPy arrays). Use the sigma function
when a kinematic model needs instrumental Gaussian sigma in km/s. Use the
LSF class when a forward model needs the continuous LSF itself.
Point-source calls do not need a slice number: Shajib supplies one relation
per grating/filter configuration, not separate empirical fits for each slice.

### Supported configurations

| Disperser | Filter | FS point | IFU point | IFU uniform |
|---|---|---|---|---|
| G140M | F070LP | yes | unavailable | unavailable |
| G140H | F070LP | yes | unavailable | unavailable |
| G140M | F100LP | yes | yes | pending calibrated exposure |
| G140H | F100LP | yes | yes | yes |
| G235M, G235H | F170LP | yes | yes | yes |
| G395M, G395H | F290LP | yes | yes | yes |

`uniform_resolving_power` provides fixed-slit uniform R for all eight listed
grating/filter combinations and for PRISM. `prism_resolving_power` provides
the fixed-slit/MSA point-source PRISM curve, which combines Rigby's fixed-slit
measurements with the Glidic et al. MSA measurements; see the package README
for PRISM LSF examples. Unsupported configurations raise `ValueError`.

### IFU PRISM: calibration unavailable

We have not identified an empirical IFU PRISM point-source LSF calibration in
the sources reviewed for this package. Shajib et al. (2025) calibrate the
gratings, while the PRISM measurements used here are for fixed slits and
microshutters. Zhou et al. (2026) provide a morphology-dependent PRISM calibration
from microshutter galaxy spectra, not an IFU calibration. Their point-source
limit is also less well constrained than the galaxy sample as a whole.

Consequently, the package does not provide either a point-source or a
uniform-illumination IFU PRISM LSF, and PRISM is omitted from the IFU resolution
plot. A calibrated IFU PRISM exposure supplies a wavelength mapping, but does
not by itself measure the point-source line width needed for the convolution.
Adding PRISM requires an IFU point-source calibration, or a separately justified
and explicitly identified approximation that transfers a calibration from
another observing mode.

## IFU LSF for uniform illumination

We follow the Gaussian-plus-top-hat convolution method of Rigby et al. (2026).
Calibrated IFU exposures provide the optical mapping needed to calculate the
wavelength width of each slice. Uniform-illumination results cover G140H/F100LP,
G235M/H/F170LP, and G395M/H/F290LP. G140M/F100LP remains pending a calibrated
exposure. Its point-source LSF is available, but a uniform mapping is not inferred
from another grating. PRISM is excluded because Shajib did not calibrate it.

At the center along each slice, we use the calibrated optical model to predict
where monochromatic light entering either edge of the slice falls on the
detector. We then calculate the apparent wavelength assigned to each position
by the wavelength solution, which assumes that light enters the slice center.
The difference between those apparent wavelengths sets the full top-hat width.
This accounts for the optical magnification of the slice in the dispersion
direction.

We calculate the wavelength width separately for each slice and detector,
using wavelengths for which both slice edges fall within the detector.
Interpolation treats detectors separately to preserve chip gaps;
outside the available wavelength coverage, the resolution function returns NaN.

```python
from nirspec_ninja.nirspec_instrument import (
    ifu_uniform_resolving_power, NIRSpecIFUResponse,
)
R = ifu_uniform_resolving_power(
    2.3, disperser='G235H', blocking_filter='F170LP', slice_id=15)
R_from_half_maximum = ifu_uniform_resolving_power(
    2.3, disperser='G235H', blocking_filter='F170LP', slice_id=15,
    summary='profile_fwhm')
lsf = NIRSpecIFUResponse(
    'G235H', 'F170LP', illumination='uniform', slice_id=15)
sigma_um, shifts_um, weights = lsf.kernel(2.3)
```

`slice_id` is the zero-based physical IFU slice index, 0–29; it is not a cube
spaxel coordinate. Choose the slice appropriate to the data being modeled.
For an extraction spanning multiple slices, combine their kernels using the
extraction's illumination weights; averaging their R values is not equivalent.
The R function accepts scalar or array wavelengths. `kernel` takes one line
center and returns one LSF there. Outside tabulated coverage, the R function
returns NaN and a uniform kernel request raises `ValueError`.

The default R summary is an unweighted least-squares Gaussian fit with free
amplitude, following Rigby et al. (2026). `summary='profile_fwhm'` instead returns
wavelength divided by the actual convolved-profile FWHM. Both are tabulated;
neither should be confused with a second-moment width. An explicit
`slice_width_um(wavelength_um)` callable can supply a custom wavelength width.

### Calculate the shape of an unresolved emission line

Use the resolving-power functions above when you only need an instrumental
line width. To model an emission line whose intrinsic width is negligible,
you need the LSF's shape as a function of wavelength. This matters for uniform
illumination because the LSF is not exactly Gaussian.

The example below calculates that shape for a line at 2.3 microns with unit
integrated flux, using the uniform IFU LSF defined above. Multiply the resulting
profile by the line's integrated flux to obtain a spectral flux density.

`kernel` returns a Gaussian width (`sigma_um`), wavelength offsets
(`shifts_um`), and their relative contributions (`weights`). The code sums
these shifted Gaussians to calculate the broadened line profile. For a point
source, the sum contains just one Gaussian; for uniform illumination, the
offsets represent positions across the slice.

```python
import numpy as np

line_center_um = 2.3
sigma_um, shifts_um, weights = lsf.kernel(line_center_um)
offset_um = np.linspace(-0.004, 0.004, 401)
lsf_per_um = (
    np.exp(-0.5 * ((offset_um[:, None] - shifts_um) / sigma_um)**2)
    / (np.sqrt(2 * np.pi) * sigma_um)
) @ weights
wavelength_um = line_center_um + offset_um
```

`wavelength_um` contains the wavelengths and `lsf_per_um` the corresponding
profile values, normalized to integrate to one over wavelength. To compare
with a spectrum, integrate the model over each observed wavelength bin; for
data in flux-density units, divide each integral by that bin's width. In
`kernel(center_um, scale=1.0)`, `scale` multiplies only the Gaussian point-LSF
sigma; it does not change the slice width. `quadrature_order` controls the
top-hat integration (default 41 for IFU). Increasing it provides a convergence
check when using a custom width or a smaller point-LSF scale.

For spectra extracted from cubes, models must account for the extraction and
cube reconstruction as well as wavelength binning. A slice must be specified explicitly
(slice 15 above is just an example), or a custom wavelength-width callable supplied;
no average over a user's extraction is assumed. The table samples the along-slice center;
position dependence along a slice and weighting different slices in an extraction
are not modeled. The Gaussian point-source LSF and uniform slice convolution are
approximations, not a full IFU optical/reconstruction model. Shajib's empirical
point width already includes its observational extraction/reconstruction effects;
the extra top hat follows the point-to-uniform approximation of Rigby et al. (2026) and is
not an independent empirical measurement of a uniformly illuminated IFU.

Uniform-illumination observations would be needed for an empirical validation.

### Calculated broadening and numerical checks

![IFU resolving power versus wavelength for point sources and uniform illumination.](figures/ifu_spectral_resolution.png)

**IFU spectral resolution.** Black dashed curves show the point-source
resolution from Shajib et al. (2025); colored solid curves show the calculated
uniform-illumination resolution, summarized by a Gaussian fit to the LSF.
Uniform curves use physical IFU slice 15, evaluated at its along-slice center;
they are not an average over a cube extraction. G140M/H use F100LP, G235M/H
use F170LP, and G395M/H use F290LP. Breaks preserve detector gaps. G140M has
only a point-source curve because its uniform-illumination calculation awaits
a calibrated exposure. PRISM is omitted because no IFU point-source calibration
is available here. The layout follows Figure 18 of Rigby et al. (2026).
[PDF](figures/ifu_spectral_resolution.pdf) · [SVG](figures/ifu_spectral_resolution.svg).

The calculations give the following ranges of Gaussian-fit R relative to the
Shajib point-source R. These ranges span the
sampled coverage and all slices; they are not calibration uncertainties.

| IFU setup | R_uniform / R_point |
|---|---:|
| G140H/F100LP | 0.805–0.821 |
| G235M/F170LP | 0.773–0.810 |
| G235H/F170LP | 0.777–0.801 |
| G395M/F290LP | 0.763–0.778 |
| G395H/F290LP | 0.777–0.796 |

The mapped full slice width corresponds to roughly 1.98–2.10 native
x-direction detector pixels, despite the IFU's narrower angular slice width
than S200A1. The optical mapping, not an angular-width/pixel-scale shortcut,
sets this result. Actual-profile-FWHM R values are approximately 1.3–2.3% lower
than the Gaussian-fit R values.

Numerical checks confirm agreement with the analytic Gaussian–top-hat
convolution and stable resolution curves when the wavelength sampling is changed.
For one G235H slice at 2 microns, wavelength shift is linear across the slice
to within 0.021% of the full width, supporting the top-hat approximation there.
This check does not establish its accuracy for every position and configuration.

## References

- Shajib, A. J., Treu, T., Melo, A., Roberts-Borsani, G., Knabel, S.,
  Cappellari, M., & Frieman, J. A. (2025). “An accurate measurement of the
  spectral resolution of the JWST Near Infrared Spectrograph.”
  *Astronomy & Astrophysics*, **702**, L12.
  [doi:10.1051/0004-6361/202556281](https://doi.org/10.1051/0004-6361/202556281).
  Table 1 and Eq. 2 supply the grating point-source LSFs.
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
  The microshutter calibration discussed above does not establish an IFU LSF.
