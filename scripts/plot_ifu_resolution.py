"""Plot IFU point-source and uniform-illumination R, following Rigby Fig. 18.

Run from the repository root with the project's Python environment:
    python scripts/plot_ifu_resolution.py
Uniform curves show one physical slice, not an average over an extraction.
"""
import argparse
from importlib.resources import files
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from nirspec_ninja.nirspec_instrument import (
    grating_point_resolving_power, ifu_uniform_resolving_power,
)


def plot(slice_id, output):
    resource = files('nirspec_ninja.nirspec_instrument').joinpath('data/ifu_uniform_lsf.csv')
    with resource.open() as handle:
        table = np.genfromtxt(handle, delimiter=',', names=True, dtype=None, encoding='utf8')
    table = table[table['slice_id'] == slice_id]
    configurations = [
        ('G140H', 'F100LP', '#0072B2'),
        ('G235H', 'F170LP', '#D55E00'),
        ('G395H', 'F290LP', '#009E73'),
        ('G140M', 'F100LP', '#777777'),
        ('G235M', 'F170LP', '#CC79A7'),
        ('G395M', 'F290LP', '#8C6D00'),
    ]
    plt.rcParams.update({'font.size': 14, 'axes.labelsize': 16,
                         'axes.titlesize': 17, 'pdf.fonttype': 42})
    fig, ax = plt.subplots(figsize=(10, 6.8), layout='constrained')
    missing = []
    for grating, filt, color in configurations:
        selected = table[(table['disperser'] == grating) & (table['filter'] == filt)]
        segments = []
        for detector in np.unique(selected['detector']):
            part = selected[selected['detector'] == detector]
            segments.append(np.linspace(part['wavelength_um'].min(),
                                        part['wavelength_um'].max(), 500))
        if not segments:
            # Nominal G140M/F100LP coverage; no uniform curve is inferred.
            if grating != 'G140M':
                raise ValueError(f'No plotting coverage for {grating}')
            segments = [np.linspace(.97, 1.84, 500)]
            missing.append(grating)
        for wave in segments:
            point = grating_point_resolving_power(wave, disperser=grating, blocking_filter=filt)
            ax.plot(wave, point, color='black', ls='--', lw=1.6)
            if len(selected):
                uniform = ifu_uniform_resolving_power(
                    wave, disperser=grating, blocking_filter=filt, slice_id=slice_id)
                assert np.all(np.isfinite(uniform)) and np.all(uniform < point)
                ax.plot(wave, uniform, color=color, lw=2.3)
        last = segments[-1]
        label_wave = last[int(.8*len(last))]
        if len(selected):
            label_r = float(ifu_uniform_resolving_power(
                label_wave, disperser=grating, blocking_filter=filt, slice_id=slice_id))
            ax.annotate(grating, (label_wave, label_r), xytext=(8, -12),
                        textcoords='offset points', ha='left', color=color, fontsize=13)
        else:
            ax.text(1.03, 700, f'{grating}\n(point source only)',
                    ha='left', va='top', color=color, fontsize=11)
    ax.set(xlabel='Wavelength (µm)', ylabel='Resolving power R = λ / FWHM',
           title=f'NIRSpec IFU spectral resolution · slice {slice_id}',
           xlim=(.8, 5.4), ylim=(0, 4600))
    ax.set_xticks(np.arange(1, 6))
    ax.set_yticks(np.arange(0, 4501, 500))
    ax.grid(alpha=.15)
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(handles=[Line2D([], [], color='black', ls='--', lw=1.6, label='Point source'),
                       Line2D([], [], color='#0072B2', lw=2.3, label='Uniform illumination')],
              loc='upper left', frameon=False)
    output.parent.mkdir(parents=True, exist_ok=True)
    for extension in ('png', 'pdf', 'svg'):
        fig.savefig(output.with_suffix('.'+extension), dpi=180)
    plt.close(fig)
    print(f'Saved {output} (.png, .pdf, .svg); uniform curves unavailable: {missing}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--slice-id', type=int, choices=range(30), default=15)
    parser.add_argument('--output', type=Path,
                        default=Path('docs/nirspec_instrument/figures/ifu_spectral_resolution'))
    args = parser.parse_args()
    plot(args.slice_id, args.output)
