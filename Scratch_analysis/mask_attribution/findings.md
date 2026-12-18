# Attribution of IFU pixel masks

Measure what white-light, 16-band, and emission-line masking each contribute
to the two SGAS1050 Scratch cubes. All use the current threshold of 4 spatial
MAD scatter units and two-pixel padding. This analysis does not establish that
unmasked pixels contain only background, or that every detection is a source.

Counts refer to unique spatial pixels with valid interior coverage at any
wavelength. Each method is evaluated independently; totals overlap. Unique
additions are pixels that would become unmasked if that method were removed
while keeping the other two. The separately dilated masks reproduce the
production combined mask exactly (asserted in the analysis script).

| Method | G235M detections before padding | G235M masked after padding | G235M unique after padding | PRISM detections before padding | PRISM masked after padding | PRISM unique after padding |
|---|---:|---:|---:|---:|---:|---:|
| White light | 197 | 586 | 3 | 263 | 656 | 0 |
| 16 bands combined | 214 | 761 | 163 | 366 | 921 | 199 |
| Emission lines | 403 | 772 | 220 | 405 | 782 | 120 |

Combined masks exclude 1,002 of 2,146 eligible G235M spatial pixels and 1,042
of 2,192 PRISM spatial pixels. White light is nearly redundant in these two
cubes; this does not establish redundancy for other observations.

## Are the bands helping?

For G235M, removing the bands increases the unmasked selection from 1,144 to
1,307 pixels. The bands add only 27 initial detections beyond the other two
methods: 22 appear in just one band. Those 27 pixels form 19 small connected
components (largest four pixels), which padding expands into 163 unique
exclusions. Of these exclusions, 96 lie within two pixels of the eligible
interior boundary. Morphology suggests many additions merit artifact/edge
review; the analysis cannot classify them definitively as source or noise.

G235M residual peak heights above a local median continuum, MJy/sr:

| Wavelength (μm) | Without bands | With bands |
|---|---:|---:|
| 2.24966 | 0.04713 | 0.04793 |
| 2.29431 | 0.09289 | 0.09060 |
| 2.31663 | 0.26288 | 0.26020 |
| 3.03675 | 0.21931 | 0.21933 |

The bands do little to reduce these four target lines: changes range from
about a 1.7% increase to a 2.5% decrease. Their extra exclusions reduce the
available sky selection by 12.5% relative to white light plus lines.

For PRISM, removing the bands increases the unmasked selection from 1,150 to
1,349 pixels. There are 69 unique initial detections, with 33 seen in multiple
bands; they form 15 components (largest 15 pixels). Of the 199 added padded
pixels, 107 lie within two pixels of the eligible interior boundary. Bands
11 and 12 (4.005–4.243 and 4.253–4.476 μm) dominate additional exclusions;
their individual additions overlap and must not be summed.

PRISM residual peaks near 2.31883 and 3.04279 μm fall from 0.02287 to 0.01901
and from 0.01734 to 0.01506 MJy/sr when bands are included: reductions of 16.9%
and 13.2%. This is evidence of some benefit, but does not prove all extra
exclusions are justified. Selection uses the same cube, so this is a
sensitivity analysis, not an independent validation.

The line peak metric is the maximum in +/-3 spectral channels minus the median
of neighboring channels 7–20 away. Identical windows and native wavelength
sampling are used for both selections. These are descriptive peak residuals,
not integrated line fluxes or significance measurements. No smoothing is used
in this comparison.

## Recommendation

The emission-line method contributes coherent extensions around the arcs and
is the more useful addition for the grating example. Retain bands provisionally
for PRISM, but do not treat them as validated for G235M. Inspect the band-only
islands and boundary detections before deciding whether to require spatial or
cross-band support. Neither current selection eliminates the target lines.
The production masking settings were not changed by this analysis.

`*_attribution.png` shows each padded mask (top) and its unique additions
(bottom). `*_band_effect.png` compares raw extracted spectra with and without
bands. `*_bands.csv` lists individual wavelength bands and their additions;
`*_report.json` includes exact overlaps and residual measurements.

Reproduce from the repository root with the JWST Python environment:
`PYTHONPATH=src MPLCONFIGDIR=mplconfig python Scratch_analysis/analyze_mask_methods.py`
