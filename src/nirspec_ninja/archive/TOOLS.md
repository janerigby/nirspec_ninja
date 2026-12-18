# JWST MAST query and download tools

Select public NIRSpec samples and retrieve their raw exposures for reduction.
The large-dataset query uses the JWST mission search to avoid repeatedly
retrieving the same UNCAL files for individual MSA sources.

| Tool | Purpose |
| --- | --- |
| `MAST_query_large_nirspec_datasets.py` | Select public JWST NIRSpec observations using filters like grating/filter and exposure time; download UNCAL files or generate MAST curl scripts. |
| `MAST_download_PID.py` | Download raw data for a JWST program, organized by PID and target; supports LEGGOS and other programs. |
| `MAST_download_rawfilelist.py` | Download raw JWST data from a list of filenames. |

## Setup and use

Use the existing JWST environment with nirspec_ninja installed; see
[installation](../../../INSTALL.md). From any working directory:

```tcsh
python -m pip install --no-deps --no-build-isolation -e /Users/jrrigby1/AI_experiments/Coding/nirspec_ninja

python -m nirspec_ninja.archive.MAST_query_large_nirspec_datasets AWS --query-workers 8 --workers 3
python -m nirspec_ninja.archive.MAST_download_PID 04125 AWS --instrument nirspec
python -m nirspec_ninja.archive.MAST_download_PID 04125 03843 AWS --instrument nirspec
python -m nirspec_ninja.archive.MAST_download_rawfilelist filenames.txt --source AUTO -o downloads/recovered
```

Configure the large-query tool's scientific settings and `RUN_MODE` near its
header. Current selection: CLEAR/PRISM, exposure time >500 seconds, release year
>2022.5, absolute Galactic latitude >20 degrees, and either fixed or moving
targets. Prism selection retains NRS1. `DOWNLOAD_ONLY` reuses the final product
manifest, including manifests saved by the obsolete tool.

Discovery uses `MastMissions(mission="jwst")` for public level-1b MSA and IFU
exposures. Pagination is checked against the reported exposure count.
`TARGET_TYPE` uses FITS `TARGTYPE` rather than CAOM `mtFlag`; positions and
release dates also come from exposure metadata.

`EXPOSURE_TIME_SCOPE="OBSERVATION"` sums `EFFEXPTM` within each program,
observation, and detector across the queried exposures, including multiple
visits when present. This approximates the previous CAOM combined exposure-time
cut; it is not guaranteed to select identical files. Use `"EXPOSURE"` for an
individual-exposure threshold. Both modes use a strict greater-than cut.

The ECSV product manifest now contains exposure metadata, `s3_uri`, and `size`
instead of the full CAOM product metadata. Optional S3 size lookups support
checks for incomplete local downloads; missing sizes are reported, and restart
checks then accept any non-empty copy. `--query-workers` controls these size
lookups (default 8), while `--workers` controls transfers (default 3).
MAST mode creates curl scripts; add `--direct-mast` to transfer files directly.
Existing output paths are retained; the former per-batch CAOM product-list
checkpoints are no longer used. The preserved
`MAST_query_large_nirspec_datasets_obsolete.py` is obsolete and retained for
reference only.

The PID tool accepts `--instrument miri`, `--instrument all`, and
`--output-root PATH`. Supply one or more PIDs; each gets its own PID/target
directory and transfer metrics. The default is `LEGGOS_PIDS = [4125, 3843]`
(confirmed interactively when no PIDs are supplied), and the default instrument
is NIRSpec. Use `--source AWS` or `--source MAST`, or a trailing source as above.
Repeated PIDs are downloaded once. A program with no matching data is skipped;
a download error stops the run, with completed files available for restart.

Public PID downloads use the same mission-search discovery and S3 size lookups
as the large-query tool, without its science cuts or NRS1 restriction. Ordinary
NIRSpec, MIRI, NIRCam, and NIRISS exposures are supported. The CAOM observation
query is retained to preserve target-directory names. When all records for an
observation agree on a target, mission exposures can be routed to that target.
For observations with multiple target names, mission `targprop` and `targname`
are compared exactly against the CAOM names for that program/observation.
Only a unique match is accepted; directory naming remains unchanged. Missing,
conflicting, or unmatched names and cross-observation associations retain the
CAOM product lookup. Each detector is queried separately to avoid losing
counterpart detector files through mission fileset grouping.
Custom instrument/mode patterns, guiding or unrecognized exposure types, and
authenticated `--login` downloads also retain the CAOM product lookup. This
preserves proprietary access and broader instrument coverage; those cases do
not gain the product-query speedup. Existing PID/target directory naming and
transfer-metrics formats are unchanged.

See [file-list recovery](docs/rawfilelist.md), [AWS/MAST metrics](docs/metrics.md),
and [moving-target metadata limitations](docs/known_archive_issues.md).
To compare sources, download the same list into fresh, separate directories:

```tcsh
python -m nirspec_ninja.archive.MAST_download_rawfilelist filenames.txt --source AWS -o downloads/aws_test
python -m nirspec_ninja.archive.MAST_download_rawfilelist filenames.txt --source MAST -o downloads/mast_test
```

Compare the `transfer_metrics/*/summary.csv` files. Keep worker counts equal;
use enough files and repeat runs before drawing conclusions about timeouts.

## Repository contents

Code, tests, docs, and small example inventories belong in Git. Local lists
live in ignored `local_inputs/`; science data, checkpoints, run metrics, and
transfer logs also remain local. Output paths are relative to the launch
directory unless explicitly supplied. Do not discard restart manifests when
resuming an existing download.

The former query and LEGGO scripts have been renamed to the first two tools
above. The recovery wrappers and missing-file shell script are consolidated
into `MAST_download_rawfilelist.py`; update old commands to use explicit inputs
and output paths. Reconstruction prompts and one-off reports have been retired.

## Offline checks

```tcsh
python -m nirspec_ninja.archive.tests.run_offline
```

The offline suite blocks outgoing network connections and uses temporary files
and mocked archive responses. The old CI workflow and requirements file remain
in Coding/MAST_queries; package CI is not yet established. See
[testing](docs/testing.md) for coverage and maintenance guidance.
