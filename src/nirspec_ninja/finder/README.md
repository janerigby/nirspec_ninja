# NIRSpec finder charts

`nirspec_finder` overlays the four MSA quadrants, IFU and fixed slits on an
image, using the pointing and orientation of a NIRSpec exposure. It helps
identify sources and sky within each aperture. The display aligns the mean
MSA edges with the plot axes and places the IFU to the left.

## Inputs

A single-file positional input must be a **NIRSpec exposure FITS file** with pointing
metadata, such as a RATE file. A NIRCam image belongs in `--image`, not in the
positional input. Required header values are either
`V2_REF/V3_REF/RA_REF/DEC_REF/ROLL_REF` or `RA_V1/DEC_V1/PA_V3`; SCI values take
precedence over primary-header values.

With `--image`, supply a 2D celestial-WCS FITS image, such as a NIRCam mosaic.
Partial image coverage is supported: uncovered areas are blank, and aperture
outlines remain visible wherever they intersect the chart. At least some
finite image data must fall within the displayed field.

Without `--image`, the tool retrieves WISE W1 (3.4 μm) imagery from IRSA.
This needs internet access on the first retrieval; downloaded cutouts are cached.

## Examples

Full NIRSpec field over a local image:

```sh
python -m nirspec_ninja.finder.nirspec_finder \
  exposure_rate.fits \
  --image nircam_mosaic.fits \
  --output finder.png --regions
```

Zoom around the fixed slits using the same files:

```sh
python -m nirspec_ninja.finder.nirspec_finder \
  exposure_rate.fits \
  --image nircam_mosaic.fits \
  --output finder_FSzoom.png --regions --FSzoom
```

Use WISE rather than a local image:

```sh
python -m nirspec_ninja.finder.nirspec_finder exposure_rate.fits \
  --output wise_finder.png --regions
```

## Grouped observations from a directory

Give a directory instead of one exposure to draw the combined sky coverage of
all pointings in each group. This uses the same chart layout as single-file
mode; with `--FSzoom`, S200B1 is omitted.

```sh
python -m nirspec_ninja.finder.nirspec_finder \
  /path/to/SGAS1110_pos1 \
  --image /path/to/nircam_mosaic.fits \
  --FSzoom --regions
```

The tool scans the directory itself (not subdirectories) for NIRSpec `*_rate.fits`
and `*_rateints.fits` science exposures. It ignores image mosaics, acquisition
exposures and combined products. Backup names such as
`*_rate_before_cleaning.fits` are excluded before opening FITS files.
When both detector files exist, NRS1 is used;
RATE is preferred over RATEINTS for the same detector/exposure. Each file
contributes its header attitude once; integration-level pointing changes are
not reconstructed.

Groups share program, observation, visit, grating, filter and exposure type.
Separate visits remain separate even on the same date; crossing UTC midnight
does not split a pointing group. A gap strictly greater than two days between
consecutive exposure intervals starts a new group, even at the same sky placement.
EXPSTART/EXPEND provide precise timing; DATE-OBS/TIME-OBS are the fallback.
Required grouping metadata must
be present. Within each group, `auto` makes a separate chart for each cluster
of nearby placements. No pair within a cluster may differ by more than 1 arcsec
in the sky centers of the IFU or any fixed slit. This includes roll-induced
shifts and prevents a chain of small dithers from combining distant placements.
The 1-arcsec threshold is a configurable plotting choice, not an observing-mode
definition. `--pointing-separation ARCSEC` changes it; `--pointing-grouping visit`
combines placements within each time block, while `--pointing-grouping exposure` makes one chart
per selected exposure. Different header target names remain separate.

For IFU observations, fixed slits show the exterior of the geometric
union of their constituent footprints, preserving concave edges and disconnected
components. For MSA observations, each exposure's fixed-slit footprints are
drawn separately, including overlapping boundaries. IFU footprints remain
merged in either mode. This rule also applies to DS9 regions. Fixed-slit
outlines can be overridden independently of observation mode using
`--fixed-slit-outlines merged` or `--fixed-slit-outlines individual`; this option
changes only fixed-slit outlines, leaving IFU footprints merged. MSA quadrant
outlines use the first exposure; individual shutters are not plotted.
Automatic chart center and size still use the first pointing; large offsets
may require `--size` to include all footprints. Positions use SIAF and the
recorded pointing, without independent astrometric registration.

Outputs default to the current working directory. In directory mode, `--output`
selects an output directory, rather than a PNG filename. Filenames identify the
target, program, observation, visit, UTC date, grating/filter, mode, pointing
group and view, for example:

```text
SGAS2111_jw04125_obs022_visit001_2024-06-20_PRISM-CLEAR_p01_03101_NRS_IFU_coverage_FSzoom.png
```

The canonical pointing ID comes from `TARGNAME` and the observing metadata;
missing names use `unknown-target`. Unsafe filename characters become hyphens.
`--prefix` adds a display prefix without changing the canonical ID or FS path.
Pointing groups are numbered deterministically in input filename order, with
the JWST exposure-set identifiers appended when available (`03101` above).
Group numbers may change if the input selection or grouping threshold changes.
Chart titles include the target, pointing group, `DATE-OBS`, observation and visit,
and the matching `<reduction-name>/FS/pointings/<id>` directory. For inputs in
`<reduction-name>/L2a/sci` or `L2a/bkg`, the title uses the reduction name above `L2a`.
The filename starts with that same directory ID (followed by mode and view).
JSON `pointing_id` and `fs_directory` provide the mapping without parsing titles.
Use the same input exposure selection and grouping settings for finders and FS.
Dates use the first UTC date of the target/visit/configuration time block, so
midnight alone does not change directory IDs. Groups crossing midnight show that date in filenames
and titles. JSON `group.date_obs` is the first date; `dates_obs` lists all
contributing UTC dates.
JSON files record grouping settings, exposure-set identifiers, and all
selected exposures, their attitudes and displayed footprint vertices in ICRS degrees.
`--regions` writes the same boundaries as ICRS DS9 polygons. Matching
filenames are overwritten on rerun. Union calculation requires `shapely>=2`.
Older combined charts or charts from different grouping settings are not
removed automatically.

## Options and products

| Option | Purpose |
| --- | --- |
| `--image PATH` | Use a local celestial-WCS FITS image instead of WISE. |
| `--output PATH` | PNG path for a file input, output directory for directory input. Defaults to the current working directory; single-file charts use `<target>_<input_stem>_finder.png`. |
| `--prefix NAME` | Override header `TARGNAME` for filename prefixes and chart titles; `--target-name` is an alias. |
| `--pointing-grouping auto\|visit\|exposure` | Nearby pointing groups (default), one combined chart per visit/mode/time block, or one per exposure. |
| `--pointing-separation ARCSEC` | Maximum pairwise placement separation within an automatic group; default 1 arcsec. |
| `--regions` | Also write DS9 aperture polygons to a `.reg` file. |
| `--fixed-slit-outlines auto\|merged\|individual` | Directory fixed-slit outlines. Default `auto`: merged for IFU observations, individual for MSA. IFU footprints remain merged. |
| `--FSzoom` | Show approximately 100 × 60 arcseconds around the IFU and S200A1, S200A2, S400A1 and S1600A1. |
| `--size VALUE` | Set field width in arcminutes. Full view is square; FS zoom retains a 5:3 width-to-height ratio. |
| `--cache PATH` | Choose the WISE cache directory; default is `finder_cache` beside the package's finder module. |

MSA outlines are cyan, IFU magenta, and fixed slits yellow. The chart includes
an N/E compass, field size and S200A1 center coordinates. A companion `.json`
file records the input, image source, pointing, SIAF version, orientation and
field dimensions. Output files sharing the same basename are overwritten;
use different `--output` names for full and zoom views.

S200B1 lies elsewhere in the field and is outside the default FS zoom.
Use the full view to see it. Region files include all ten apertures even when
some lie outside the displayed field.

The yellow arrow labeled “Rows increase” points toward higher row numbers
in standard fixed-slit S2D spectra. Its sky direction comes from S200A1's
positive SIAF ideal Y, transformed through the exposure attitude and displayed
WCS; this is not the sign of `slit_frame` Y. It is an orientation guide, not a
row-to-sky coordinate calibration, and does not describe IFU cube axes or MSA
slitlets. For grouped charts it uses the first exposure's attitude, as do the
N/E compass and chart orientation.

## Warnings and limitations

- A `pysiaf` PRD version warning means the installed aperture-reference tables
  differ from the latest release. It does not itself stop chart generation.
- Astropy `datfix` and `obsfix` warnings describe conversions of date and
  observatory-position header values; these do not themselves cause a failure.
- Single-file mode uses one exposure's pointing. Directory mode combines the
  constituent exposure pointings; neither mode reconstructs them from a combined product.
- Full-field charts from fine-scale NIRCam images can require substantial
  memory. `--FSzoom` reduces the displayed area and the corresponding image grid.
