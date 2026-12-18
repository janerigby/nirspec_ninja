#!/usr/bin/env python3
"""Fit catalog Good sources with detected lines; save source-ID-keyed tables.

Selection uses the saved line-detection measurements, not the new fits.
Redshifts remain conditional on the catalog interpretation. Input spectra
and human review choices are never modified.
"""

# Allow direct execution and import-based tests from the organized script folder.
import sys as _sys
from pathlib import Path as _Path
_SOURCE_ANALYSIS_ROOT = _Path(__file__).resolve().parents[3]
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'src'))
_sys.path.insert(0, str(_SOURCE_ANALYSIS_ROOT / 'scripts'))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / 'src'))
import numpy as np
import pandas as pd
from nirspec_ninja.line_fitting import (
    Spectrum, LineFitter, load_lines, prism_config, covered_lines, fit_spectrum,
    load_line_results,
)
from nirspec_ninja.nirspec_instrument import NIRSpecPrismResponse
from nirspec_ninja.line_fitting.report import write_report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('catalog', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--selection', choices=['detected', 'believable-detected'], required=True)
    parser.add_argument('--widen-continuum-bounds', action='store_true')
    parser.add_argument('--bootstrap', type=int, default=100)
    args = parser.parse_args()
    root = args.catalog.resolve()
    assessment = root / 'ASSESSMENT.md'
    good_section = assessment.read_text().split('## Good spectra')[1].split('\n## ')[0]
    assessment_ids = {line.split('|')[1].strip() for line in good_section.splitlines()
                      if line.startswith('| 20')}
    catalog = pd.read_csv(root / 'reports/good_sources.csv')
    selected = catalog.loc[catalog.line_status.eq('detected')].copy()
    decisions = json.loads((root / 'metadata/redshift_review_decisions.json').read_text())['decisions']
    if args.selection == 'believable-detected':
        selected = selected.loc[selected.source_product_id.map(
            lambda source: decisions.get(source, {}).get('believable_redshift') is True)]
    if selected.empty or selected.source.duplicated().any():
        raise ValueError('Need a nonempty selection with unique source IDs')
    if not set(selected.source) <= assessment_ids:
        raise ValueError('Catalog IDs do not match the Good assessment section')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    manifest_path = output / 'manifest.json'
    if manifest_path.exists():
        raise FileExistsError(f'Refusing to overwrite an existing batch: {manifest_path}')
    manifest = dict(selection=args.selection, bootstrap=args.bootstrap,
                    widen_continuum_bounds=args.widen_continuum_bounds,
                    assessment=str(assessment), assessment_sha256=hashlib.sha256(assessment.read_bytes()).hexdigest(),
                    response='point-source PRISM; msa_and_fs calibration', sources=[])
    for row in selected.to_dict('records'):
        source = row['source']
        spectrum_path = root / row['spectrum_1d']
        manifest['sources'].append(dict(source=source, status='pending', input=str(spectrum_path),
            input_sha256=hashlib.sha256(spectrum_path.read_bytes()).hexdigest(),
            catalog_redshift=row['galaxy_fit_z'], family=row['best_family'],
            believable_redshift=decisions.get(row['source_product_id'], {}).get('believable_redshift'),
            line_measurements=f'{source}/line_measurements.csv'))

    def save_manifest():
        temp = manifest_path.with_suffix('.tmp')
        temp.write_text(json.dumps(manifest, indent=2) + '\n')
        os.replace(temp, manifest_path)

    save_manifest()
    for i, record in enumerate(manifest['sources'], 1):
        print(f"[{i}/{len(selected)}] {record['source']}", flush=True)
        try:
            spectrum = Spectrum.from_csv(record['input'], wavelength_range=(.65, 5.3))
            z = record['catalog_redshift']
            lines, excluded = covered_lines(load_lines(), spectrum.wavelength_um[spectrum.usable], z)
            lo, hi = spectrum.wavelength_um[spectrum.usable][[0, -1]]
            default = np.asarray(prism_config(z).continuum_knots_um)
            knots = np.unique(np.r_[lo, default[(default > lo) & (default < hi)], hi])
            if len(knots) < 3:
                knots = np.linspace(lo, hi, 5)
            config = prism_config(z, knots=knots, lines=lines)
            if args.widen_continuum_bounds:
                flux = spectrum.flux_ujy[spectrum.usable]
                error = spectrum.error_ujy[spectrum.usable]
                config.continuum_bounds_ujy = (
                    min(-2., float(np.min(flux - 5 * error))),
                    max(3., float(np.max(flux + 5 * error))))
            slit = record['source'].split('_')[2]
            model = LineFitter(spectrum.wavelength_um, spectrum.edges_um, spectrum.flux_ujy,
                spectrum.error_ujy, spectrum.usable, lines=lines,
                response=NIRSpecPrismResponse(slit), config=config)
            result = fit_spectrum(model, bootstrap=args.bootstrap, seed=501524,
                progress=lambda done, total: print(f'  bootstrap {done}/{total}', flush=True)
                if done % 20 == 0 or done == total else None)
            result.metadata.update(title=record['source'], input_metadata=spectrum.metadata,
                input_sha256={record['input']: record['input_sha256']}, excluded_features=excluded,
                continuum_bounds_ujy=config.continuum_bounds_ujy, foreground=False,
                slit=slit, spatial_extent_supplied=False, batch_selection=args.selection)
            result.write(output / record['source'])
            write_report(output / record['source'])
            record['status'] = 'ok'
        except Exception as exc:
            record.update(status='failed', error=f'{type(exc).__name__}: {exc}')
            print(record['error'], flush=True)
        save_manifest()
    if any(r['status'] != 'ok' for r in manifest['sources']):
        raise RuntimeError('Some fits failed; inspect manifest.json')
    tables = load_line_results(output)
    pd.to_pickle(tables, output / 'line_measurements_by_source.pkl')
    print(f'Saved {len(tables)} DataFrames in {output}', flush=True)


if __name__ == '__main__':
    main()
