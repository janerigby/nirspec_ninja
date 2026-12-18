"""Explore equal FS/dedicated-IFU backgrounds before smoothing; no subtraction.

Uses reviewed, saved raw measurements only. No uncertainty model is assumed.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg

from nirspec_ninja.diagnostics import fs_gradients as diag
from .compare_backgrounds import find_spectra, read_spectrum
from .dedicated_background import find_background_directory
from .paths import dedicated_spectra_root
from .pool_backgrounds import load_pooled_roots, fingerprint


def combine_raw(fs, sky):
    """Half each where both are measured; use the sole measurement elsewhere.

    Use the existing coarsest-input union grid and gap-preserving interpolation.
    """
    spectra = [('FS', *fs), ('dedicated IFU', *sky)]
    wave, _ = diag.combined_median_spectrum(spectra)
    aligned = np.array([diag.interpolate_valid_runs(w, v, wave) for _, w, v in spectra])
    valid = np.isfinite(aligned)
    count = valid.sum(axis=0)
    weights = np.divide(valid.astype(float), count, out=np.zeros_like(aligned), where=count > 0)
    combined = np.sum(np.where(valid, aligned, 0) * weights, axis=0)
    combined[count == 0] = np.nan
    return wave, combined, aligned, weights


def dedicated_raw(directory):
    """One raw sky spectrum per configuration, with the existing 0.1″ preference."""
    pairs = find_spectra(dedicated_spectra_root(directory))
    configs = {}
    for (grating, filt, _), pair in pairs.items():
        configs.setdefault((grating, filt), []).append(pair['median'])
    selected = {}
    import re
    for config, paths in configs.items():
        if len(paths) > 1:
            paths = [p for p in paths if re.search(r'XY0p1(?:_|$)', p.parent.name, re.I)]
        if len(paths) != 1:
            raise ValueError(f'Ambiguous dedicated IFU raw spectra for {config}: {paths}')
        selected[config] = paths[0]
    return selected


def run(target, *, dedicated_dir=None, smoothing_factors=(1., .5, .25)):
    target = Path(target).expanduser().resolve()
    factors = tuple(smoothing_factors)
    if not factors or any(not np.isfinite(f) or f <= 0 or f > 1 for f in factors):
        raise ValueError('Smoothing factors must be in (0, 1]')
    roots = load_pooled_roots(target).get('FS', [])
    if not roots:
        raise FileNotFoundError(f'No reviewed FS pool for {target}; run background_diagnostics first')
    sky = dedicated_raw(Path(dedicated_dir) if dedicated_dir else find_background_directory(target))
    outputs = []
    for root in roots:
        for (grating, filt, _), pair in find_spectra(root).items():
            config = (grating, filt)
            if config not in sky:
                raise FileNotFoundError(f'No dedicated IFU measurement for {config}')
            fs_w, fs_v, fs_gap = read_spectrum(pair['median'])
            sky_w, sky_v, sky_gap = read_spectrum(sky[config])
            fs_v = np.where(fs_gap, np.nan, fs_v)
            sky_v = np.where(sky_gap, np.nan, sky_v)
            wave, raw, aligned, weights = combine_raw((fs_w, fs_v), (sky_w, sky_v))
            overlap = np.isfinite(aligned).all(axis=0)
            if overlap.sum() < 2:
                raise ValueError(f'Insufficient measured FS/IFU overlap for {config}')
            # A common absolute scale makes component/blend curves comparable.
            base = diag.background_smoothing_for_grating(grating, wave, np.where(overlap, raw, np.nan))
            for factor in factors:
                directory = target / 'backgrounds/experimental_FS_dedicated' / root.name / f'smoothing_{factor:g}x'
                directory.mkdir(parents=True, exist_ok=True)
                stem = directory / '_'.join(config)
                scale = base * factor
                smooth, gaps = diag.smooth_background_spline(wave, raw, scale)
                np.savetxt(str(stem) + '_median_bkg.csv', np.column_stack((wave, raw)),
                           delimiter=',', header='wavelength_um,median_bkg_MJy_sr', comments='')
                np.savetxt(str(stem) + '_smoothed_bkg.csv', np.column_stack((wave, smooth, gaps.astype(int))),
                           delimiter=',', header='wavelength_um,median_bkg_MJy_sr,interpolated', comments='')
                np.savetxt(str(stem) + '_components.csv', np.column_stack((wave, aligned.T, weights.T)),
                           delimiter=',', header='wavelength_um,FS_MJy_sr,dedicated_IFU_MJy_sr,FS_weight,dedicated_IFU_weight', comments='')
                metadata = dict(method='experimental_FS_dedicated', weighting='0.5 each before smoothing; sole measured component otherwise',
                                smoothing_factor=factor, smoothing_um=scale, base_smoothing_um=base,
                                base_smoothing='standard grating fraction of common measured wavelength span',
                                uncertainty='not estimated', science_pointings='shared dedicated sky for all pointings',
                                inputs=[fingerprint(pair['median']), fingerprint(sky[config])])
                Path(str(stem) + '_smoothed_bkg.json').write_text(json.dumps(metadata, indent=2) + '\n')
                figure = Figure(figsize=(12, 10), layout='constrained'); FigureCanvasAgg(figure)
                axes = figure.subplots(3, 1, sharex=True)
                for values, color, label in [(aligned[0], 'black', 'FS'), (aligned[1], 'red', 'Dedicated IFU'), (raw, 'tab:blue', '50/50 blend')]:
                    fit, _ = diag.smooth_background_spline(wave, values, scale)
                    axes[0].step(wave, values, where='mid', color=color, alpha=.6, lw=.7, label=label)
                    axes[1].step(wave, fit, where='mid', color=color, label=label)
                axes[2].step(wave, aligned[0] - aligned[1], where='mid', color='purple')
                axes[2].axhline(0, color='gray', lw=.7)
                for ax, title in zip(axes, ['Raw measurements', f'Smoothed: {scale:.4g} μm ({factor:g}× standard)', 'FS − dedicated IFU (raw)']):
                    ax.set(ylabel='MJy/sr', title=title); ax.grid(alpha=.2)
                axes[0].legend(); axes[1].legend(); axes[2].set_xlabel('Wavelength (μm)')
                figure.suptitle(f'{target.name}: {grating}/{filt} — {root.name}')
                figure.savefig(str(stem) + '_diagnostics.png', dpi=150)
                outputs.append(directory)
                print(directory, flush=True)
    return outputs


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('targets', nargs='+', type=Path)
    parser.add_argument('--dedicated-dir', type=Path)
    parser.add_argument('--smoothing-factors', nargs='+', type=float, default=[1., .5, .25])
    args = parser.parse_args(argv)
    for target in args.targets:
        run(target, dedicated_dir=args.dedicated_dir, smoothing_factors=args.smoothing_factors)


if __name__ == '__main__':
    main()
