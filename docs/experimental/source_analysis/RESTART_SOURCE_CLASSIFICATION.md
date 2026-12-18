# Restart prompt: fixed-slit PRISM sources

Organization update (2026-12-09): this dated record moved here from its former location. Read [CONTEXT.md](CONTEXT.md) for current state; root paths and older sample totals below may be historical.

Continue the exploratory source-assessment work in
`/Users/jrrigby1/AI_experiments/Coding/nirspec_ninja`.

Start by opening [the current ASSESSMENT.md](/Users/jrrigby1/AI_experiments/Temp/FS_source_assessment/ASSESSMENT.md).
The repository-root ASSESSMENT.md links directly to that same report.
Read USER_PREFERENCES.md, REDSHIFT_CONTEXT.md, SOURCE_CLASSIFICATION.md, and
src/nirspec_ninja/fixed_slit/experimental/README.md before changing anything.

Our goal is to explore interesting science in serendipitous PRISM sources,
including unusual objects, brown dwarfs and AGN. Human inspection drives the
work; do not build a production classifier. No photometry will be added. QSO
fitting is disabled. Use the local Bobcat templates, not huge new libraries.

The report has links to review and extraction PNGs. It groups stellar fits,
then galaxy fits by suggested redshift. Spatial labels and spectral families
are separate provisional diagnostics. Review the existing figures first; do
not repeat the batch automatically. The user will steer the next experiment.

Current products: 55 extracted spectra; 54 spectral assessments; one source
VID03215001003/S200A2 below the corrected significance cut. Pixel masks and
missing aperture bins are intentional. Pink outlines show nod-artifact masks.
A three-copy score now catches weaker patterns at known nod spacing, but its
scores are not calibrated probabilities and false matches remain possible.
See joint_score_results.md for numbers and [NOD_ARTIFACT_REPORT.md](/Users/jrrigby1/AI_experiments/Temp/FS_source_assessment/NOD_ARTIFACT_REPORT.md) for visual examples and controls.

Useful examples:
- 2025-12-28 VID08060009001/S200A2: deep spectrum, custom 0.05 µm background
  smoothing, 3σ wing exclusion; source/background interpretation remains open.
- 2026-01-12 VID06368040001/S200A1: original CAL-confirmed bad-pixel artifact
  near 4.99 µm; now masked. CAL detector pixel NRS1 (1464,1075), one-based.
- 2026-04-06 VID08018003001/S200A2: weak patterns near 4.216 and 5.109 µm.
- 2024-02-14 VID01176311001/S200A2: suspicious blended 5.005 µm feature in
  a four-point dither; current three-copy rule deliberately does not mask it.

CAL source extraction now has a first implementation: source_cal.py and
scripts/extract_cal_source_sample.py. It saves separate S2DnodN FITS per
transverse position and extracts only the brightest eligible group. All55
selected sources now have CAL inputs. Current CAL report:
Temp/FS_source_CAL/sample_calv2/REPORT.md (30 spectra,162 separate2D groups;
24 unsupported cases and one source without a saved reference). Original
55-source assessment products are unchanged. Generic Stage3 source rejection
is deliberately OFF; CAL masks and final IVM weighting remain. See
docs/experimental/FS_OUTLIER_REJECTION_POLICY.md. Superseded pilot output
directories were removed; the current source products and compact rejection
tests remain. Read the fixed-slit README and
docs/experimental/DISCRETE_SOURCE_EXTRACTION.md before rerunning more sources.

Explicitly deferred: a general feature-origin test,
morphological spectral-LSF broadening, and a calibrated redshift posterior.
Do not revive catalog crossmatching or add unsolicited comparison data.

Input S2Ds: `~/AI_experiments/Temp/Prism/`; original extracted CSVs:
`~/AI_experiments/Temp/FS_sources/`. Keep these, the copied CAL files, template
archives/caches, reject/glow lists and user selections unchanged. Obsolete
assistant-generated output versions were removed; the current products and
compact audit evidence remain. Historical context/prototype scripts are in
`docs/experimental/archive/` if needed, not required reading at restart.
