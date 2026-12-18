#!/usr/bin/env python3
"""Mask lines, fit continua of Good detected-line sources, and plot for review."""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import hashlib
import html
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'src'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from nirspec_ninja.line_fitting import Spectrum, load_lines, prism_config
from nirspec_ninja.line_fitting.continuum import fit_masked_continuum
from nirspec_ninja.nirspec_instrument import NIRSpecPrismResponse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalog', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    root, out = args.catalog.resolve(), args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if (out / 'manifest.json').exists():
        raise FileExistsError('Existing continuum run; choose a new output directory')
    rows = pd.read_csv(root / 'reports/good_sources.csv')
    rows = rows.loc[rows.line_status.eq('detected')].sort_values(['galaxy_fit_z', 'source'])
    good_section = (root / 'ASSESSMENT.md').read_text().split('## Good spectra')[1].split('\n## ')[0]
    ids = {s.split('|')[1].strip() for s in good_section.splitlines() if s.startswith('| 20')}
    assert set(rows.source) <= ids and not rows.source.duplicated().any()
    decisions = json.loads((root / 'metadata/redshift_review_decisions.json').read_text())['decisions']
    tables, records = {}, []
    for row in rows.to_dict('records'):
        source = row['source']
        path = root / row['spectrum_1d']
        mask_path = root / 'metadata/fit_masks' / (row['source_product_id'] + '_fit_masks.json')
        exclusions = json.loads(mask_path.read_text())['exclusions_um'] if mask_path.exists() else []
        spectrum = Spectrum.from_csv(path, wavelength_range=(.65, 5.3),
                                     exclusions=[v[:2] for v in exclusions])
        x, edges = spectrum.wavelength_um, spectrum.edges_um
        z = float(row['galaxy_fit_z'])
        response = NIRSpecPrismResponse(source.split('_')[2])
        intervals = []
        def add(center, half, label):
            if center + half >= .65 and center - half <= 5.3:
                intervals.append([float(max(.65, center-half)), float(min(5.3, center+half)), label])
        # Mask each catalog component separately, even when others lie outside coverage.
        for line in load_lines():
            for rest in line.wavelengths_um:
                center = rest * (1 + z)
                if .65 <= center <= 5.3:
                    sigma, shifts, weights = response.kernel(center)
                    effective = np.sqrt(sigma**2 + np.sum(weights * (shifts - np.sum(weights*shifts))**2))
                    half = 3 * effective + np.interp(center, x, edges[:, 1]-edges[:, 0])
                    add(center, half, line.name)
        # Also protect the existing observed detection independently of its identification.
        center, fwhm = row['brightest_line_center_um'], row['brightest_line_fwhm_um']
        if np.isfinite(center) and np.isfinite(fwhm):
            add(center, 3 * fwhm / np.sqrt(8*np.log(2)), 'previous observed feature')
        line_mask = np.zeros(len(x), bool)
        for lo, hi, _ in intervals:
            line_mask |= (edges[:, 1] >= lo) & (edges[:, 0] <= hi)
        lo, hi = x[spectrum.usable][[0, -1]]
        default = np.asarray(prism_config(z).continuum_knots_um)
        use = spectrum.usable & ~line_mask
        # A knot in an entirely excluded region introduces unsupported curvature.
        # Keep pilot interior knots only when their containing native bin is used.
        candidates = default[(default > lo) & (default < hi)]
        supported = [k for k in candidates if use[np.argmin(np.abs(x-k))]]
        knots = np.unique(np.r_[lo, supported, hi])
        if len(knots) < 3:
            knots = np.unique(np.r_[lo, np.median(x[use]), hi])
        continuum, coefficients, bounds, use = fit_masked_continuum(spectrum, line_mask, knots)
        table = pd.DataFrame(dict(wave_um=x, fnu_ujy=spectrum.flux_ujy,
            error_ujy=spectrum.error_ujy, usable=spectrum.usable, line_mask=line_mask,
            continuum_used=use, continuum_ujy=continuum))
        belief = decisions.get(row['source_product_id'], {}).get('believable_redshift')
        record = dict(source=source, redshift=z, family=row['best_family'], believable_redshift=belief,
            input=str(path), input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            line_masks_um=intervals, artifact_exclusions_um=exclusions,
            continuum_knots_um=knots.tolist(), continuum_knot_ujy=coefficients.tolist(),
            continuum_bounds_ujy=bounds, continuum_bins=int(use.sum()),
            usable_bins=int(spectrum.usable.sum()), masked_fraction=float((line_mask & spectrum.usable).sum()/spectrum.usable.sum()))
        table.attrs.update(record)
        table.to_csv(out / f'{source}.csv', index=False)
        tables[source] = table
        records.append(record)
        print(f'{source}: {use.sum()} continuum bins', flush=True)

    def draw(ax, record):
        table = tables[record['source']]
        x, f, e = table.wave_um.to_numpy(), table.fnu_ujy.to_numpy(), table.error_ujy.to_numpy()
        valid = table.usable.to_numpy()
        f = np.where(valid, f, np.nan)
        ax.plot(x, f, color='.45', lw=.65)
        ax.fill_between(x, f-e, f+e, color='.6', alpha=.18, linewidth=0)
        mask = table.line_mask.to_numpy() & valid
        # Merge native masked bins so overlapping catalog lines do not darken shading.
        edges = np.r_[x[0]-(x[1]-x[0])/2, (x[:-1]+x[1:])/2, x[-1]+(x[-1]-x[-2])/2]
        starts = np.flatnonzero(mask & ~np.r_[False, mask[:-1]])
        ends = np.flatnonzero(mask & ~np.r_[mask[1:], False])
        for a, b in zip(starts, ends):
            ax.axvspan(edges[a], edges[b+1], color='#edb458', alpha=.22, linewidth=0)
        ax.plot(x, np.where(valid, table.continuum_ujy, np.nan), color='#c43133', lw=1.3)
        ax.set_xlim(.65, 5.3)
        y = f[valid]
        low, high = np.quantile(y, [.01, .99])
        low = min(low, float(table.continuum_ujy[valid].min()))
        high = max(high, float(table.continuum_ujy[valid].max()))
        delta = max(high-low, float(np.nanmedian(e[valid]))*2, .001)
        ax.set_ylim(low-.15*delta, high+.2*delta)
        state = '' if record['believable_redshift'] is True else ' | z unconfirmed' if record['family']=='Galaxy' else ' | star'
        ax.set_title(record['source'] + f"\nz={record['redshift']:.4f}{state}", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.set_ylabel('fν (µJy)', fontsize=8)
        ax.set_xlabel('Observed wavelength (µm)', fontsize=8)

    pages = []
    for start in range(0, len(records), 12):
        fig, axes = plt.subplots(4, 3, figsize=(17, 12), layout='constrained')
        for ax, record in zip(axes.flat, records[start:start+12]):
            draw(ax, record)
        for ax in list(axes.flat)[len(records[start:start+12]):]:
            ax.set_visible(False)
        fig.suptitle('Continuum review — grey: spectrum ±1σ; red: continuum; amber: masked lines\n'
                     'No line fitting. Catalog redshifts; independent flux scales; 1–99% display limits.', fontsize=12)
        name = f'continuum_review_{start//12+1:02d}.png'
        fig.savefig(out/name, dpi=140)
        plt.close(fig)
        pages.append(name)
    fig, axes = plt.subplots(int(np.ceil(len(records)/3)), 3,
                             figsize=(17, 2.8*np.ceil(len(records)/3)), layout='constrained')
    for ax, record in zip(axes.flat, records):
        draw(ax, record)
    for ax in list(axes.flat)[len(records):]:
        ax.set_visible(False)
    fig.savefig(out/'all_continua.png', dpi=110)
    plt.close(fig)
    pd.to_pickle(tables, out/'continua_by_source.pkl')
    manifest = dict(selection='Good and line_status=detected', sources=records,
        method='Pilot natural cubic spline with interior knots in masked/unusable bins removed; inverse-error weighting; soft_l1 scale=2; second knot differences /0.35 microJy penalty.',
        masks='Each bundled source-line component at catalog z: ±(3 nominal point-LSF sigma + one native bin); observed brightest feature ±3 measured sigma; existing artifact exclusions retained.',
        limitations='Redshifts provisional; catalog lacks UV lines. No line fit, bootstrap or redshift adjustment. Masked continua are interpolations. Plot limits omit extreme 1% tails.',
        assessment_sha256=hashlib.sha256((root/'ASSESSMENT.md').read_bytes()).hexdigest())
    (out/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    content = '<!doctype html><meta charset="utf-8"><title>Continuum review</title><style>body{font:16px sans-serif;margin:24px}img{width:100%}a{color:#1461a0}</style>'
    content += f'<h1>Continuum-only review: {len(records)} Good spectra with detected features</h1><p>Grey: spectrum ±1σ. Red: continuum. Amber: line masks. No emission-line fitting performed. Sorted by catalog redshift.</p>'
    content += '<p>Expected-line masks depend on provisional redshifts; the previously detected observed feature is also masked. The bundled catalog lacks UV lines. Independent flux scales, 1–99% display limits. Masked regions show continuum interpolation.</p>'
    for page in pages:
        content += f'<a href="{page}"><img loading="lazy" src="{page}"></a>'
    (out/'REVIEW.html').write_text(content)
    (out/'README.md').write_text('# Continuum-only review\n\nOpen REVIEW.html or all_continua.png. Per-source CSVs and continua_by_source.pkl contain the spectra, continuum, and exact bin masks, keyed by assessment source ID. No emission-line fluxes were fitted.\n\n```python\nimport pandas as pd\ncontinua = pd.read_pickle("continua_by_source.pkl")\n```\n\nSee manifest.json for masks, settings, provenance, and limitations.\n')
    print(f'Saved {len(tables)} continuum fits to {out}', flush=True)


if __name__ == '__main__':
    main()
