#!/usr/bin/env python3
"""Compare provisional PRISM smoothing scales using an unsmoothed source CSV.

Run in the JWST environment. This evaluates background noise suppression and
alternating-column holdout prediction, not source detection or extraction.
"""
import argparse
from datetime import datetime
import json
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from nirspec_ninja.diagnostics.fs_gradients import smooth_background_spline


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv', type=Path)
    parser.add_argument('--scales', type=float, nargs='+', default=[.1, .2, .3, .5, .8, 1.])
    args = parser.parse_args()
    source = args.csv.expanduser().resolve()
    if any(not np.isfinite(s) or s <= 0 for s in args.scales):
        parser.error('scales must be positive and finite')
    # Old source CSVs contain the raw background. New CSVs contain the curve
    # already smoothed; do not mistake those for independent raw measurements.
    text = source.read_text()
    if '##background_smoothing  ' in text:
        parser.error('Use the pre-smoothing CSV: this file already contains a smoothed background')
    frame = pd.read_csv(source, comment='#')
    valid = np.isfinite(frame.wave) & np.isfinite(frame.background)
    x = frame.wave.to_numpy()[valid]
    y = frame.background.to_numpy()[valid]
    if len(x) < 20 or np.any(np.diff(x) <= 0):
        parser.error('Need at least 20 strictly increasing finite wavelength/background samples')
    parent = Path.home() / 'AI_experiments' / 'Temp' / 'source_background_smoothing_review'
    parent.mkdir(parents=True, exist_ok=True)
    output = Path(tempfile.mkdtemp(prefix=datetime.now().strftime('%Y%m%d_%H%M%S_'), dir=parent))
    figure = Figure(figsize=(13, 3.2 * int(np.ceil(len(args.scales) / 2))), layout='constrained')
    FigureCanvasAgg(figure)
    axes = figure.subplots(int(np.ceil(len(args.scales) / 2)), 2, squeeze=False).ravel()
    records = []
    curves = pd.DataFrame(dict(wave=x, raw_background=y))
    for ax, scale in zip(axes, args.scales):
        fitted, _ = smooth_background_spline(x, y, scale)
        # Two interleaved holdouts avoid selecting the smallest length merely
        # because it fits the noise in the same samples used to construct it.
        errors = []
        for fold in (0, 1):
            held = np.arange(len(x)) % 2 == fold
            training = y.copy()
            training[held] = np.nan
            prediction, _ = smooth_background_spline(x, training, scale)
            usable = held & np.isfinite(prediction)
            errors.extend((y[usable] - prediction[usable]).tolist())
        losses = np.square(errors)
        records.append(dict(scale_um=scale, holdout_mse=float(np.mean(losses)),
                            holdout_mse_se=float(np.std(losses, ddof=1) / np.sqrt(len(losses))),
                            raw_minus_fit_rms=float(np.sqrt(np.mean((y - fitted)**2))),
                            holdout_samples=len(losses)))
        curves[f'smoothed_{scale:g}_um'] = fitted
        ax.plot(x, y, color='.7', linewidth=.7, label='Measured background')
        ax.plot(x, fitted, color='black', linewidth=1.5, label=f'{scale:g} µm spline')
        ax.set(xlabel='Wavelength (µm)', ylabel='Background (native SCI units)',
               title=f"{scale:g} µm; holdout MSE {records[-1]['holdout_mse']:.4g}")
        ax.legend(fontsize=8)
    for ax in axes[len(args.scales):]:
        ax.set_visible(False)
    pd.DataFrame(records).to_csv(output / 'scores.csv', index=False)
    curves.to_csv(output / 'curves.csv', index=False)
    best = min(records, key=lambda r: r['holdout_mse'])
    summary = dict(input=str(source), results=records, lowest_holdout_mse_scale_um=best['scale_um'],
                   caution='Exploratory scores: adjacent spectral noise may be correlated. Review curves for lost broad structure; repeat on other slits before choosing a default.')
    (output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    figure.suptitle(source.name, fontsize=10)
    figure.savefig(output / 'smoothing_comparison.png', dpi=150)
    print(f'Review output: {output}')
    print(f"Lowest holdout MSE: {best['scale_um']:g} µm (provisional; review curves)")


if __name__ == '__main__':
    main()
