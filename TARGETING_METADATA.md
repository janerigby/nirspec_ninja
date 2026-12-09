# Intended versus incidental fixed-slit sources

Inspect primary-header `PPS_APER`, `APERNAME` and `FXD_SLIT`, alongside the SCI
`SLTNAME`, to identify the *programmed primary aperture*. This does not prove
whether an individual off-axis object was deliberately included as a secondary
source; that requires the observing plan/target coordinates or APT information.

Verified locally on 2026-11-26:

- JWST schema: `APERNAME` = S&OC PRD science aperture used
  (`meta.aperture.name`). `PPS_APER` = original AperName supplied by PPS
  (`meta.aperture.pps_name`). `FXD_SLIT` = name of fixed slit aperture used
  (`meta.instrument.fixed_slit`).
- Our notebook worker changes `meta.exposure.type` to `NRS_FIXEDSLIT` and
  `meta.instrument.opmode` to `FIXEDSLIT` before running Spec2. Consequently
  output EXP_TYPE/OPMODE must not be used as the original observing intent.
- The notebook config forces srctype.source_type=EXTENDED. Output SRCTYPE is
  not independent morphological evidence.
- No assignments to the aperture names or selected fixed-slit field were found
  in our workflow. Installed assign_wcs sets FXD_SLIT to NONE only when the
  incoming selected-slit metadata is absent. Original RATE/UNCAL comparison is
  still preferable for definitive provenance; those were not supplied here.
- Source IDs and positions in these forced-fixed-slit products can be pipeline
  defaults. SOURCEID=1 is not sufficient to call a source the intended target.

Audit of all 2284 copied S2Ds in Temp/Prism: 1188 have PPS_APER=APERNAME=
NRS_FULL_MSA, 1092 NRS_FULL_IFU, and 4 NRS_FIELD1_MSA4. All have FXD_SLIT=NONE
and rewritten EXP_TYPE=NRS_FIXEDSLIT. Thus none of these products identifies a
programmed *primary fixed-slit target*. The initial ten and the reranked ten
without a non-flat cut are all MSA/IFU science-aperture observations, supporting
an incidental fixed-slit interpretation but not ruling out intentional secondary
placements or targets of opportunity.

For a genuine fixed-slit observation, matching FXD_SLIT and SCI SLTNAME with a
consistent fixed-slit PPS_APER would support primary-target status in that slit.
Conflicting/missing keywords should remain uncertain rather than be inferred
from rewritten EXP_TYPE, target name, or SOURCEID alone.

No science-header keywords were edited during this audit. Review ranking JSON
records the actual aperture keyword values alongside source significance.

## Extractor flag (implemented)

The discrete source extractor compares normalized primary-header FXD_SLIT with
SCI SLTNAME. An exact match sets probably_targeted=True in the extraction report
and targeting records in morphology/aperture sidecars; extraction and review PNGs
show "Probably targeted" for a match. Review JSON records the same facts directly
from S2D. No match sets the positive flag False; missing/NONE/conflicting metadata
are preserved in the record and do not prove a serendipitous object. Existing CSV
format is unchanged. Matching is tested against same-slit, other-slit and NONE
headers using synthetic FITS files.
