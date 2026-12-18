# NIRSpec PSF / LSF measurement sources

The authoritative implementation and method description are in
[`nirspec_instrument`](../../src/nirspec_ninja/nirspec_instrument/README.md).

The [grating and IFU LSF report](IFU_LSF.md) documents the definitive Rigby et
al. 2026 Appendix B TeX tables, their portable runtime CSV, agreement with the
original fits, and the Shajib IFU point-source implementation. The obsolete
all-grating text export has been removed and replaced by those TeX tables.

These are the user-supplied measurement notebooks, copied unchanged:

- [Spatial PSF measurements](notebooks/Measure_NIRSpec_FS_PSF.ipynb).
- [Point-source PRISM LSF measurements](notebooks/Measure_NIRSpec_FS_LSF_ptsrc.ipynb).
- [Conversion from point to uniform illumination](notebooks/NIRSpec_LSF_from_ptsrc_to_uniform_illum.ipynb).

`reference_data/` retains the original polynomial pickle files and the
definitive Rigby et al. 2026 Appendix B TeX tables. They are provenance artifacts;
installed runtime code uses portable numeric JSON, CSV and FITS resources.
The notebooks retain historical paths to their raw observations. Reproducing
those original measurements requires those observations and the notebook's
original environment; consuming the packaged calibration does not.

Source SHA-256 hashes and the derivation of the packaged coefficients are in
[`data/provenance.json`](../../src/nirspec_ninja/nirspec_instrument/data/provenance.json).
The MSA+FS point-source polynomial was checked against the notebook output
before import. The legacy slit-specific and uniform PRISM coefficients are
preserved exactly for existing redshift callers. The definitive TeX PRISM
coefficients agree exactly with those established PRISM coefficients.
