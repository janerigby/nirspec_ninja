# Archive queries and downloads

These tools find large NIRSpec data sets and download JWST files from AWS or
MAST. They support parallel queries and downloads, retries, and recovery from
filename lists.

## Choose a download tool

- `MAST_query_large_nirspec_datasets.py` selects public MSA and IFU exposures through the JWST mission search and downloads UNCAL files or prepares MAST curl scripts.
- `MAST_download_PID.py` downloads raw data for specified JWST programs, using mission-search discovery where target associations are unambiguous and retaining CAOM for authenticated data and other unsupported cases.
- `MAST_download_rawfilelist.py` recovers raw files from filename lists.  This is useful for large datasets, if you let the archive be your backup.

```tcsh
python -m nirspec_ninja.archive.MAST_download_PID 04125 AWS --instrument nirspec
python -m nirspec_ninja.archive.MAST_download_rawfilelist filenames.txt --source AUTO -o downloads/recovered
python -m nirspec_ninja.archive.MAST_query_large_nirspec_datasets AWS --query-workers 8 --workers 3
```

See [tool options and examples](TOOLS.md) for source selection, output layouts,
and restarting downloads. Retry and restart behavior differs between tools;
program-ID downloads stop after a failed transfer.

The previous CAOM implementation is preserved as
`MAST_query_large_nirspec_datasets_obsolete.py` for reference; it is obsolete.
For the current tool, `--query-workers` controls file-size lookups, while
`--workers` controls transfers. See [selection settings](TOOLS.md) for the
exposure-time definition and metadata limitations.

For proprietary program data, use MAST with `--login`:

```sh
python -m nirspec_ninja.archive.MAST_download_PID 04125 --login
```

Get an API token from [MAST token management](https://auth.mast.stsci.edu/token)
using the STScI account authorized to access your program. Paste it at the hidden
prompt. The script does not store the token on disk. Authentication failures stop
the run before any program query or download. Public downloads do not prompt
unless `--login` is supplied. `--login` automatically selects MAST, overriding
any explicit AWS source selection.

## Download MSA metadata companions

MSA exposures need the companion FITS file named by `MSAMETFL` in the UNCAL
header. This tool downloads it beside the UNCAL file, preserves existing files,
and validates newly downloaded files. Non-MSA exposures are skipped.
Missing `MSAMETFL` or a failed download emits a warning so notebook mask
generation can continue. When the companion is absent, the notebook RATE-mask
worker retains available fixed-slit geometry and DQ exclusions and applies
3σ background rejection to the uncleaned RATE. It cannot project MSA slitlets
or failed-open shutters in this fallback. This provisional mask needs inspection:
faint or diffuse illumination may survive rejection.

```sh
python -m nirspec_ninja.archive.download_msa_metadata /path/to/*_uncal.fits
```

```python
from nirspec_ninja.archive.download_msa_metadata import download_metadata
```

## Check your setup

See [live-service checks](../../../scripts/README.md) to test WISE retrieval
and downloads from both archives. Offline tests use simulated archive responses:

```sh
python -m nirspec_ninja.archive.tests.run_offline
```
