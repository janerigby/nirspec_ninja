# Known archive issues

## Moving-target metadata

Some JWST observations have FITS `TARGTYPE` indicating a moving target while
MAST CAOM reports `mtFlag=False`. A local check on October 23, 2026 found this
for the examples in [the original report](mtFlag_bug_report.txt); the current
archive status has not been rechecked.

Using `mtFlag=True` can therefore omit moving-target observations, and
`mtFlag=False` can include them. The large-dataset tool now filters on the
JWST mission search's FITS-derived `targtype` instead; it defaults to
`TARGET_TYPE="EITHER"`. The PID tool still uses CAOM metadata.

## CAOM product pagination

Unpatched astroquery 0.4.12 keeps only the first page of each CAOM product-list
batch, potentially losing files beyond 50,000 rows. Tess's astroquery patch
retains every page. The current large-dataset tool bypasses CAOM product lists;
the obsolete implementation and other CAOM workflows still require correct
pagination.

## Exposure selection differs from combined-product selection

The mission search applies cuts to exposure metadata rather than CAOM combined
products. Its observation-level exposure-time sum is an approximation, not an
exact reproduction of CAOM `t_exptime`. The December 18, 2026 comparison found
520 original program/observation groups and 522 mission-search groups, adding
1124/4 and 1124/5. Original product requests timed out, so that test did not
establish filename completeness.

## Mission results can group detectors by fileset

The December 18 online tests found only one detector record per fileset in an unconstrained mission query. PID 3843 returned 48 NIRSpec filenames, compared with 96 in CAOM; every omitted file was an opposite-detector counterpart. A matching mission row count therefore does not establish detector completeness.

Program discovery now queries each detector separately and combines only returned records. Non-PRISM science queries also query NRS1 and NRS2 separately; PRISM retains NRS1. Offline tests cover this correction, but revised live queries still need validation.
