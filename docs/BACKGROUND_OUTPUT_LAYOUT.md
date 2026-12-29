# Background measurement products

LEGGOS stores background spectra, plots, and provenance under each reduced
target's `backgrounds/` directory. This keeps measurements from the three
methods together without changing spectral values, CSV formats, or filenames.

```
<target>/backgrounds/
    FS/<group>/                 # spectra, plots, selections, membership, provenance
    peripheral_IFU/<cube-stem>/ # pooled spectra and diagnostic; candidates in regions/
    comparisons/               # method comparison PNGs and noise metrics
<sky-target>/backgrounds/
    dedicated_IFU/<sky-target>/<cube-stem>/
```

Dedicated sky measurements belong to the sky target and may serve multiple
science pointings. Science comparisons locate those measurements automatically.
Calibrated fixed-slit data, group plans, and pointing products remain under
`<target>/FS/`. Explicit output-directory arguments still override defaults.

## Cleaning existing reductions

Use the separate [one-time migration tool](BACKGROUND_LAYOUT_MIGRATION.md).
It previews all changes, preserves reviewed selections, backs up affected files,
and stops for conflicting copies before applying changes. Normal processing
uses canonical paths only and never restores archived products.

## Shared backgrounds for combined pointings

`background_diagnostics` pools contributing science pointings at the shared
family directory. Membership comes from calibrated observations and recorded
`L3/combined_<grating-filter>_inputs.json` manifests when present. It writes:

```
<combined-target>/backgrounds/FS/pooled/<observing-episode>/
<combined-target>/backgrounds/peripheral_IFU/pooled/<observing-episode>_XY<sampling>/
```

Observing episodes use the existing FS grouping rule: each grating/filter is
grouped separately, splitting gaps greater than two days and retaining explicit
source FS group-map partitions. This is the existing operational definition,
not evidence that the background stayed constant throughout an episode.

FS pooling re-extracts each reviewed pointing/slit measurement from saved S2Ds
with its original trace-mask settings, then takes an equally weighted median
and smooths it. It does not take a median of already averaged FS group spectra.
Peripheral pooling takes an equally weighted median of the unsmoothed cube
estimates and smooths afterward. Spatial samplings remain separate; this is a
median of cube estimates, not a pooled-spaxel median. Missing peripheral inputs
are reported. Cubes spanning multiple episodes are rejected.

The new estimates retain the established spectrum CSV columns and units. Each
has an input/provenance JSON, a measurement-count CSV, and a diagnostic PNG.
`backgrounds/pooling.json` identifies the authoritative comparison inputs;
changes to recorded inputs invalidate the saved pools. Other per-cube estimates
remain available but are excluded from the combined target's method comparison.
Pooled FS products supply the FS subtraction method as well as comparisons.
Peripheral IFU pools remain comparison products. Preparing pools does not modify
existing science cubes; rerun subtraction to apply the reviewed measurements.

From `Reduced_v3.0p`, refresh Sunburst source peripheral measurements, pool both
methods, and remake comparisons using:

```tcsh
python -m nirspec_ninja.pipeline.background_diagnostics --output-root . --targets SUNBURST --peripheral-pixels 50
```

With `--reuse-saved-ifu-spectra`, saved peripheral estimates are reused, FS measurements
are re-extracted for pooling, and the comparisons are regenerated. No Detector1,
Spec2, or Spec3 processing is run. Source FS group plans, reviewed selections,
and fit settings must exist; refit source FS backgrounds first if absent.
