# Experimental code placement proposal

Organization update (2026-12-09): this dated record moved here from its former location. Read [CONTEXT.md](CONTEXT.md) for current state; root paths and older sample totals below may be historical.

Keep scientific helpers at their existing `nirspec_ninja.fixed_slit` import
paths, explicitly marked EXPERIMENTAL. This avoids breaking the notebooks while
we are still changing masks, extraction and interpretation. See the package
[experimental catalog](../../../src/nirspec_ninja/fixed_slit/experimental/README.md)
for the function/module map.

Reusable batch/report code previously left in Temp now lives under
`fixed_slit.experimental`: `workflow.py` reruns selected sources,
`assessment.py` writes the human-readable report, and `refresh.py` redraws
plots from saved fits. Thin CLIs live in `scripts/`. This separation keeps the
science routines importable while clearly identifying the changing workflow.

Keep one current output folder, its screening/mask provenance and compact audit
evidence in Temp. The repository-root ASSESSMENT.md and the stable
Temp/FS_source_assessment/ alias open that report. Keep data, template archives,
cache files, CAL files and user selections outside the package.

No larger package reorganization is proposed now. Historical notes and prototype
scripts are compressed/archived under `docs/experimental/archive/`; the concise
current method and restart prompt are at the repository root.
