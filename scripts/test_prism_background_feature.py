#!/usr/bin/env python3
"""Evaluate feature-preserving PRISM backgrounds from local S2D files.

Experimental comparison only: production extraction settings are unchanged.
Uses the production aperture/masks/background estimate and saves raw values,
uncertainties, candidate curves, peak/area comparisons, and diagnostic PNGs.
"""
from datetime import datetime
import argparse
import json
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from nirspec_ninja.fixed_slit.source_extraction import extract_source_s2d, smooth_source_background
from nirspec_ninja.diagnostics.fs_gradients import smooth_background_spline

EXAMPLES = [
    '2023-01-05_VID02418015001_s200a2_s000000002_s2d.fits',
    '2023-02-22_VID02418002001_s200a2_s000000002_s2d.fits',
    '2022-12-06_VID02418124001_s400a1_s000000003_s2d.fits',
    '2025-02-15_VID05940003001_s400a1_s000000003_s2d.fits',
]


def candidates(wave, raw, error):
    """0.5 µm continuum plus smoothed or unsmoothed feature residuals.

    Protect 3.15–3.45 µm from continuum fitting. Local Gaussian kernels use
    inverse variance and no outlier rejection; scales specify kernel FWHM.
    Taper the added component to zero at 3.10/3.50 µm for continuous blending.
    """
    continuum_data = raw.copy()
    continuum_data[(wave >= 3.15) & (wave <= 3.45)] = np.nan
    continuum, _ = smooth_background_spline(wave, continuum_data, .5)
    local = (wave >= 3.0) & (wave <= 3.6)
    taper = np.clip((wave - 3.10) / .05, 0, 1) * np.clip((3.50 - wave) / .05, 0, 1)
    # Smooth cosine transitions rather than discontinuous interval switches.
    taper = .5 - .5 * np.cos(np.pi * taper)
    output = {}
    for fwhm in (.03, .05, .1):
        kernel = np.exp(-.5 * ((wave[:, None] - wave[local][None, :]) / (fwhm / 2.354820045))**2)
        weights = kernel / error[local][None, :]**2
        residual = weights @ (raw[local] - continuum[local]) / weights.sum(axis=1).clip(min=1.e-300)
        output[f'feature_{fwhm:g}_um'] = continuum + taper * residual
    unsmoothed = continuum + taper * (raw - continuum)
    protected = (wave >= 3.15) & (wave <= 3.45)
    # Preserve measured samples exactly within the protected interval.
    unsmoothed[protected] = raw[protected]
    output['feature_unsmoothed'] = unsmoothed
    np.testing.assert_allclose(smooth_source_background(wave, raw, 'PRISM'), unsmoothed)
    np.testing.assert_array_equal(unsmoothed[protected], raw[protected])
    outside = (wave <= 3.10) | (wave >= 3.50)
    np.testing.assert_allclose(unsmoothed[outside], continuum[outside])
    return continuum, output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', type=Path, default=Path.home() / 'AI_experiments' / 'Temp')
    args = parser.parse_args()
    parent = Path.home() / 'AI_experiments' / 'Temp' / 'prism_feature_review'
    parent.mkdir(parents=True, exist_ok=True)
    output = Path(tempfile.mkdtemp(prefix=datetime.now().strftime('%Y%m%d_%H%M%S_'), dir=parent))
    results = []
    for name in EXAMPLES:
        source = args.input_dir.expanduser() / name
        captured = {}

        def capture(*plot_args):
            slit, good, bg_rows, frame = plot_args[1], plot_args[6], plot_args[8], plot_args[9]
            valid_bg = good & bg_rows[:, None]
            ivar = np.zeros_like(slit.error)
            np.divide(1., slit.error**2, out=ivar, where=valid_bg)
            with np.errstate(divide='ignore'):
                bg_error = 1 / np.sqrt(ivar.sum(axis=0))
            captured.update(wave=frame.wave.to_numpy(), raw=frame.attrs['raw_background'], error=bg_error)

        try:
            # Only review products are written in this newly created directory.
            with patch('nirspec_ninja.fixed_slit.source_extraction._save_extraction_plot', side_effect=capture):
                report = extract_source_s2d(source, output / 'baseline_extractions')
            if report['status'] != 'ok' or not captured:
                raise RuntimeError(str(report))
            good = np.isfinite(captured['wave']) & np.isfinite(captured['raw']) & np.isfinite(captured['error']) & (captured['error'] > 0)
            x, y, err = (captured[k][good] for k in ('wave', 'raw', 'error'))
            if np.any(np.diff(x) <= 0):
                raise ValueError('Wavelengths must increase strictly')
            core = (x >= 3.2) & (x <= 3.4)
            if core.sum() < 3:
                raise ValueError('Too few samples around 3.3 µm')
            continuum, curves = candidates(x, y, err)
            baseline, _ = smooth_background_spline(x, y, .5)
            curves = {'current_0.5_um': baseline, **curves}
            table = pd.DataFrame(dict(wave=x, raw_background=y, raw_background_err=err, continuum=continuum, **curves))
            table.to_csv(output / (source.stem + '_curves.csv'), index=False)
            metrics = []
            for label, curve in {'raw': y, **curves}.items():
                metrics.append(dict(curve=label,
                                    peak_above_continuum=float(np.max((curve - continuum)[core])),
                                    area_above_continuum=float(np.trapezoid((curve - continuum)[core], x[core]))))
            pd.DataFrame(metrics).to_csv(output / (source.stem + '_feature_metrics.csv'), index=False)
            figure = Figure(figsize=(12, 10), layout='constrained')
            FigureCanvasAgg(figure)
            axes = figure.subplots(3, 1)
            for ax, limits, title in zip(axes, [(x.min(), x.max()), (3.05, 3.55), (4.3, x.max())],
                                        ['Full background', '3.3 µm feature', 'Noisy red end']):
                ax.errorbar(x, y, yerr=err, color='.4', linewidth=.6, elinewidth=.5, label='Measured ±1σ')
                ax.plot(x, continuum, '--', color='.6', linewidth=1., label='Continuum (feature excluded)')
                for label, curve in curves.items():
                    if label == 'feature_unsmoothed':
                        ax.plot(x, curve, color='purple', linestyle='--', linewidth=1.8,
                                label='Unsmoothed feature (blended edges)')
                    else:
                        ax.plot(x, curve, linewidth=1.3, label=label.replace('_', ' '))
                ax.set(xlim=limits, title=title, xlabel='Wavelength (µm)', ylabel='Background (native SCI units)')
                visible = (x >= limits[0]) & (x <= limits[1])
                lower, upper = np.min(y[visible] - err[visible]), np.max(y[visible] + err[visible])
                margin = .05 * max(upper - lower, 1.e-8)
                ax.set_ylim(lower - margin, upper + margin)
                ax.legend(fontsize=8)
            figure.suptitle(source.stem, fontsize=10)
            figure.savefig(output / (source.stem + '_comparison.png'), dpi=150)
            figure.clear()
            results.append(dict(input=str(source), status='ok', metrics=metrics))
        except Exception as error:
            results.append(dict(input=str(source), status='failed', reason=f'{type(error).__name__}: {error}'))
        print(f"{name}: {results[-1]['status']}", flush=True)
    (output / 'summary.json').write_text(json.dumps(dict(results=results,
        caution='Experimental feature windows and kernel FWHMs. Unsmoothed candidate equals the measured background at 3.15–3.45 µm; its 100% peak/area retention is by construction, not independent validation. Raw peak is noise-biased; area excludes continuum-fit uncertainty. Inspect noise and boundary transitions before selecting a method.'), indent=2) + '\n')
    print(f'Review output: {output}')
    return int(any(r['status'] != 'ok' for r in results))


if __name__ == '__main__':
    raise SystemExit(main())
