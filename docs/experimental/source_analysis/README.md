# Experimental FS source analysis

Purpose: keep source classification, redshift review, empirical wavelength assessment, and the deferred Balmer/Paschen science together, separate from reduction instructions.

Start with [CONTEXT.md](CONTEXT.md): the complete current handoff, results, unresolved issues and plain-language proposals. Work is set aside until the user returns.

- [Wavelength assessment context](WAVELENGTH_ASSESSMENT_CONTEXT.md)
- [Deferred luminosity-analysis restart](RESTART_BALMER_PASCHEN_LUMINOSITY.md)
- [Paschen sample and endpoint-refit history](PASCHEN_SAMPLE_CONTEXT.md)
- [FS sample history](FS_SAMPLE_CONTEXT.md)
- [Classification methods](SOURCE_CLASSIFICATION.md) and [review workflow](FS_SOURCE_CLASSIFICATION.md)
- [Older redshift context](REDSHIFT_CONTEXT.md) and [classification restart](RESTART_SOURCE_CLASSIFICATION.md)
- [Current catalog assessment](ASSESSMENT.md) and [historical nod-artifact report](NOD_ARTIFACT_REPORT.md)
- [Bobcat template assessment](BOBCAT_2018_ASSESSMENT.md) and [targeting metadata](TARGETING_METADATA.md)
- [Canonical analysis scripts](../../../scripts/experimental/source_analysis/README.md)

The dated notes preserve history and may describe superseded datasets. Reusable Python implementations retain their existing `nirspec_ninja.fixed_slit`, `.line_fitting` and `.nirspec_instrument` imports. Science products remain under `/Users/jrrigby1/AI_experiments/FS_prism_sources_v1.0/`. This folder's report symlinks point to those existing outputs.

The 2026-12-09 move is recorded in [RELOCATION_20261209.json](RELOCATION_20261209.json). Old `scripts/<filename>` commands remain compatibility links to the organized script folder. No root-level context aliases were left behind.
