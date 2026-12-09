# Local Bobcat 2018 archive: PRISM assessment

Investigated 2026-11-26 at the user's request. This is a feasible small-library
route for brown-dwarf suggestions in human-review PNGs. No production fitting
changes or archive extraction were performed. The release name/year is supplied
by the user; it was not independently established from the archive metadata.

Archive: `/Users/jrrigby1/AI_experiments/References_and_Tools/spectra.tar`.
The archive contains 429 gzipped spectra (about 1.12 GiB of compressed member
payload), plus a parameters file. Filenames describe a complete 39-temperature
by 11-gravity grid, solar metallicity, `nc` models.

- Temperature: 200–2400 K; 25 K steps at the cool end, then 50/100 K steps.
- Gravity: 10–3160 m/s², corresponding to log(g/cgs) approximately 3–5.5.
  Filename gravity is **not log(g)**; the spectrum header explicitly says MKS.
- Metallicity: only m0.0. No cloud or metallicity diversity in this archive.
- Parameters file declares 0.4–50 microns. Five sampled spectra at 200, 400,
  800, 1400, 2400 K (g=1000 m/s²) each contain 361594 samples, descending in
  wavelength, from 50 to 0.4000056 microns. Flux is F_nu in erg/cm²/s/Hz;
  sampled flux arrays were finite and positive. Sort ascending and explicitly
  convert to F_lambda before using our spectral response.
- These five have about 303000 samples between 0.55 and 5.8 microns, with median
  sampling R about 200000. This is sampling, not instrumental resolution.

## Practical approach if implementation is requested

Read gzip members directly through Python tarfile, one at a time; do not unpack
all full-range files. Build a compact flux-conserving wavelength-bin cache over
0.5–5.8 microns, leaving support beyond the fitted 0.6–5.3 micron range for LSF
wings. Sampling R≈2000 gives 4903 samples/model; float32 flux arrays for **all
429 models are about 8 MiB**, plus shared wavelengths/metadata. There is no
need for another download or a large multidimensional atmosphere library.

Use the cached models individually at z=0, with one nonnegative amplitude,
through the existing wavelength-dependent point-source PRISM LSF/native bin
integration. Compare the best Bobcat resemblance with galaxy and stellar
suggestions in the review PNG. Keep the existing empirical M/L/T alternatives
available, particularly because the archive lacks cloudy-atmosphere diversity.
Treat the best temperature/gravity as a template identifier, not a calibrated
physical measurement or an inference of substellar mass. No photometry/QSO
fitting, new background fitting, or high-resolution generalization is needed.

## Preliminary compact-sampling trial

Used the five sampled models and the January 5 S200A2 example's native wavelength
bins and point-source LSF. Compared spectra interpolated from native samples
onto the existing response grid against flux-conserving F_lambda bins at
sampling R=2000, interpolated onto the same response grid. Median absolute
relative changes ranged from 0.14% to 0.68%; maxima were 1.5–7.1%, excluding
flux below 1e-4 of each model's peak. RMS differences were 0.06–0.32% of peak
F_lambda. This is an exploratory consistency test, not a verified accuracy
bound: the reference itself samples an extremely finely structured native
spectrum onto the response grid and can alias unresolved features. Weak flux
regions and deep bands need particular attention; no acceptance tolerance has
been chosen. Before settling on cache sampling, compare against direct native
LSF integration and verify representative cold/warm models across PRISM bins.
A modestly finer cache would still be small if needed.

The archive lacks a grid of clouds, metallicities, C/O or mixing strengths.
Consequently a poor Bobcat fit cannot rule out a brown dwarf, particularly a
cloudy L dwarf or an unusual atmosphere. This is sufficient for a first visual
screen for plausible cool-dwarf spectra, not an exhaustive BD classifier.

## Implemented (2026-11-26)

`fixed_slit/bobcat.py` reads gzip members directly from the local tar and builds
an atomic, compressed NumPy cache. No full archive extraction or download is
performed. All 429 models join the review tool's existing cool-dwarf templates.
Each model is fitted individually at z=0 with one nonnegative normalization.

Cache sampling is **R=4000**, with 9805 bins over 0.5–5.8 microns: approximately
16 MiB of uncompressed float32 F_lambda arrays, with shared wavelengths and
metadata. Bin averages integrate the native piecewise-linear spectrum,
including partial intervals at bin edges. The review fitter still applies its
wavelength-dependent PRISM spectral LSF and native measured bin integration.
R=4000 describes cache sampling, not a second instrumental convolution.

Defaults:
- Archive: `~/AI_experiments/References_and_Tools/spectra.tar`
- Cache: `~/AI_experiments/Temp/nirspec_ninja_templates/bobcat2018_prism.npz`
- Overrides: `review_source_spectra.py --bobcat-archive PATH --bobcat-cache PATH`

Archive SHA-256 and cache settings control reuse/invalidation. Missing archives
or inconsistent native data raise a clear error rather than silently dropping
Bobcat. Member filenames, actual header parameters, native coverage and the
cache metadata are saved in review JSON provenance. Gravity is converted from
m/s² to log(g/cgs). Filename gravities can differ from rounded header values;
five spectra also have header temperatures 1 K above their filename values.
Labels retain header values, and provenance retains nominal temperatures too.

### PRISM accuracy check

Compared compact spectra against direct native midpoint integration of the
Gaussian LSF/bin response (including wavelength-dependent sigma), at 200, 400,
800, 1400 and 2400 K, g=1000 m/s². Used the real January 5 example's wavelength
bins and point LSFs for S200A2, S400A1 and S1600A1 (15 cases). For R=4000,
the worst median absolute fractional difference was 0.055%, worst per-bin
fractional difference 0.693% for flux above 1e-4 of each model's peak, and worst
RMS difference 0.029% of peak F_lambda. These are representative checks, not
an all-model or real-source accuracy guarantee. R=2000 performed worse;
R=8000 was not better when interpolated onto the existing response grid.
Keep this cache specific to PRISM. Deep/very faint bands and atmosphere-model
mismatch remain limitations.

Audit script/results: `Temp/bobcat_validation/check_sampling.py` and
`Temp/bobcat_validation/sampling.json`. Unit tests check native units,
partial-bin integrals, cache reuse and replacement-archive invalidation.
