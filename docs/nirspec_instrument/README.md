# NIRSpec PSF / LSF measurement sources

The authoritative implementation and method description are in
[`nirspec_instrument`](../../src/nirspec_ninja/nirspec_instrument/README.md).

These are the user-supplied measurement notebooks, copied unchanged:

- [Spatial PSF measurements](notebooks/Measure_NIRSpec_FS_PSF.ipynb).
- [Point-source PRISM LSF measurements](notebooks/Measure_NIRSpec_FS_LSF_ptsrc.ipynb).
- [Conversion from point to uniform illumination](notebooks/NIRSpec_LSF_from_ptsrc_to_uniform_illum.ipynb).

`reference_data/` retains the original polynomial pickle files and the
human-readable all-grating polynomial export. They are provenance artifacts;
installed runtime code uses portable numeric JSON, CSV and FITS resources.
The notebooks retain historical paths to their raw observations. Reproducing
those original measurements requires those observations and the notebook's
original environment; consuming the packaged calibration does not.

Source SHA-256 hashes and the derivation of the packaged coefficients are in
[`data/provenance.json`](../../src/nirspec_ninja/nirspec_instrument/data/provenance.json).
The MSA+FS point-source polynomial was checked against the notebook output
before import. The legacy slit-specific and uniform PRISM coefficients are
preserved exactly for existing redshift callers. The original all-grating
exports are not silently substituted for those established PRISM coefficients.
