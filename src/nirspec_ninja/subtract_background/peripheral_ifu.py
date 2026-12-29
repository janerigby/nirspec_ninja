"""Save pooled peripheral IFU background spectra in a reduced target tree.

Candidates maximize separation from bright emission; retained pixels may still
contain diffuse target light. This measures spectra without applying subtraction.
"""
import argparse
import json
from pathlib import Path
import shutil

from .distant_sky import analyze_cube


class NoPeripheralSkyError(ValueError):
    """The field cannot provide the requested candidate regions."""


def measure_cube(cube, directory, *, pixels=50, per_pointing=2, threshold=4., padding=2,
                 coverage_fraction=.8, prism_smoothing_fraction=.02,
                 high_smoothing_fraction=.4, medium_smoothing_fraction=.2, min_distance_arcsec=0., force=False):
    """Publish only the pooled estimate; keep region products in regions/."""
    cube, directory = Path(cube).resolve(), Path(directory)
    from nirspec_ninja.pipeline.epoch_cubes import require_single_epoch
    require_single_epoch(cube)
    settings = dict(pixels=pixels, per_pointing=per_pointing, threshold=threshold,
        padding=padding, coverage_fraction=coverage_fraction,
        prism_smoothing_fraction=prism_smoothing_fraction,
        high_smoothing_fraction=high_smoothing_fraction,
        medium_smoothing_fraction=medium_smoothing_fraction, min_distance_arcsec=min_distance_arcsec)
    stamp = dict(input_cube=str(cube), size=cube.stat().st_size,
                 mtime_ns=cube.stat().st_mtime_ns, settings=settings, algorithm_version=3)
    state = directory / 'measurement.json'
    if state.exists() and not force:
        saved = json.loads(state.read_text())
        if saved.get('inputs') == stamp and saved.get('status') == 'ok':
            products = [directory / name for name in saved['products']]
            if all(path.is_file() for path in products):
                return directory / saved['smoothed_csv']
    directory.mkdir(parents=True, exist_ok=True)
    # Retire derived canonical CSVs before a changed-input run so failures
    # cannot leave a previous estimate available to automatic comparisons.
    for path in directory.glob('*_bkg.csv'):
        path.unlink()
    try:
        report, diagnostic = analyze_cube(cube, directory / 'regions', **settings)
    except ValueError as error:
        if 'No candidate regions:' not in str(error):
            raise
        state.write_text(json.dumps(dict(inputs=stamp, status='unavailable', reason=str(error)), indent=2) + '\n')
        raise NoPeripheralSkyError(str(error)) from error
    pooled = Path(report['combined']['spectrum_path'])
    stem = str(pooled).removesuffix('_smoothed_bkg.csv')
    products = []
    for suffix in ('_median_bkg.csv', '_smoothed_bkg.csv', '_spatial_stats.csv', '_smoothed_bkg.json'):
        source = Path(stem + suffix)
        destination = directory / source.name
        shutil.copy2(source, destination)
        products.append(destination.name)
    diagnostic_path = directory / (pooled.name.removesuffix('_smoothed_bkg.csv') + '_peripheral_IFU_diagnostics.png')
    shutil.copy2(diagnostic, diagnostic_path)
    products.append(diagnostic_path.name)
    spectrum = directory / pooled.name
    metadata_path = spectrum.with_suffix('.json')
    metadata = json.loads(metadata_path.read_text())
    metadata.update(source='peripheral_IFU', method='peripheral IFU',
                    candidate_selection=str(directory / 'regions' / 'selection.json'),
                    diagnostic=str(diagnostic_path), estimator='median of pooled valid candidate spaxels per wavelength')
    metadata_path.write_text(json.dumps(metadata, indent=2) + '\n')
    state.write_text(json.dumps(dict(inputs=stamp, status='ok', method='peripheral IFU',
        smoothed_csv=spectrum.name, products=products), indent=2) + '\n')
    return spectrum


def measure_target(target, *, cube_dir=None, preserve_settings=False, **settings):
    """Measure existing unsubtracted L3 cubes, retaining every configuration/scale."""
    target = Path(target).expanduser().resolve()
    cube_dir = Path(cube_dir) if cube_dir else target / 'L3'
    measured = []
    from nirspec_ninja.pipeline.epoch_cubes import measurement_cubes
    for cube in measurement_cubes(cube_dir):
        if 'BGSUB' in cube.name.upper():
            continue
        try:
            directory = target / 'backgrounds' / 'peripheral_IFU' / cube.stem
            state = directory / 'measurement.json'
            saved_settings = (json.loads(state.read_text()).get('inputs', {}).get('settings', {})
                              if preserve_settings and state.is_file() else {})
            overrides = settings
            if preserve_settings:
                from astropy.io import fits
                grating = str(fits.getheader(cube)['GRATING']).upper()
                relevant = ('prism_smoothing_fraction' if grating == 'PRISM' else
                            'high_smoothing_fraction' if grating.endswith('H') else 'medium_smoothing_fraction')
                overrides = {k: v for k, v in settings.items() if not k.endswith('_smoothing_fraction') or k == relevant}
            spectrum = measure_cube(cube, directory, **dict(saved_settings, **overrides))
        except NoPeripheralSkyError as error:
            print(f'peripheral IFU unavailable for {cube.name}: {error}', flush=True)
            continue
        measured.append(spectrum)
        print(f'peripheral IFU: {spectrum}', flush=True)
    return measured


def add_peripheral_arguments(parser):
    parser.add_argument('--peripheral-pixels', type=int, default=50,
                        help='Spatial pixels per peripheral IFU patch (default: 50)')
    parser.add_argument('--peripheral-regions', type=int, default=2,
                        help='Candidate patches per disconnected pointing (default: 2)')
    parser.add_argument('--peripheral-min-distance', type=float, default=0., metavar='ARCSEC',
                        help='Minimum separation from bright emission (default: no fixed minimum)')


def peripheral_settings(args):
    return dict(pixels=getattr(args, 'peripheral_pixels', 50),
                per_pointing=getattr(args, 'peripheral_regions', 2),
                min_distance_arcsec=getattr(args, 'peripheral_min_distance', 0.))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('target', type=Path, help='Reduced target directory containing L3/')
    parser.add_argument('--pixels', type=int, default=50)
    parser.add_argument('--per-pointing', type=int, default=2)
    parser.add_argument('--min-distance', type=float, default=0., metavar='ARCSEC')
    args = parser.parse_args(argv)
    measure_target(args.target, pixels=args.pixels, per_pointing=args.per_pointing, min_distance_arcsec=args.min_distance)


if __name__ == '__main__':
    main()
