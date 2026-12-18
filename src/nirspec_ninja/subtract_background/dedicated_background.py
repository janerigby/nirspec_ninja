"""Apply saved dedicated-IFU smooth spectra to existing science cubes.

This command only subtracts backgrounds; no JWST reduction stages are run.
"""
import argparse
from pathlib import Path
import re

import numpy as np
from astropy.io import fits

from .fs_background import cube_wavelengths, load_diagnostic_background, subtract_cube_background


def default_background_source(target):
    """Waz and Sunburst arc pointings use dedicated sky by default."""
    return 'IFU' if (re.match(r'^(?:WAZ|J1241\+2219)(?:$|[-_.])', str(target), re.I)
                     or re.match(r'^SUNBURST(?:\d|$|[-_.])', str(target), re.I)) else 'FS'


def _family(name):
    if re.match(r'^SUNBURST(?:\d|$|[-_.])', str(name), re.I):
        return 'SUNBURST'
    if re.match(r'^(?:WAZ|J1241\+2219)(?:$|[-_.])', str(name), re.I):
        return 'WAZ'
    from .compare_backgrounds import _target_name
    return _target_name(name).upper()


def find_background_directory(pointing):
    """Find exactly one sibling dedicated sky pointing, including WAZ aliases."""
    from .compare_backgrounds import SKY_SUFFIX
    pointing = Path(pointing).expanduser().resolve()
    if _family(pointing.name) == 'SUNBURST':
        # Reviewed PID02555 default: all science pointings share this spectrum.
        sky = pointing.parent / 'SUNBURST1SKY' / 'L3'
        if not sky.is_dir():
            raise FileNotFoundError(f'Sunburst dedicated background directory not found: {sky}')
        return sky
    candidates = [p for p in pointing.parent.iterdir() if p.is_dir()
                  and SKY_SUFFIX.search(p.name) and _family(p.name) == _family(pointing.name)]
    if len(candidates) != 1:
        raise ValueError(f'Expected one dedicated IFU background for {pointing}; found '
                         f'{len(candidates)}. Supply dedicated_background_dir / --background-dir.')
    return candidates[0] / 'L3'


def dedicated_background_provider(directory):
    """Select one saved smooth CSV per configuration, preferring 0.1 arcsec.

    The selected dedicated spectrum is shared across the science epochs supplied
    by the caller. No temporal scaling or extra smoothing is applied.
    """
    directory = Path(directory).expanduser().resolve()
    if (directory / 'L3').is_dir():
        directory = directory / 'L3'
    if not directory.is_dir():
        raise FileNotFoundError(f'Dedicated IFU background directory not found: {directory}')
    from .paths import dedicated_spectra_root
    directory = dedicated_spectra_root(directory)
    from .compare_backgrounds import PATTERN
    candidates = {}
    for path in sorted(directory.rglob('*_smoothed_bkg.csv')):
        match = PATTERN.fullmatch(path.name)
        if match:
            candidates.setdefault(tuple(s.upper() for s in match.groups()[:2]), []).append(path)
    if not candidates:
        raise FileNotFoundError(f'No dedicated IFU smoothed CSVs in {directory}; run ifu_background first')
    selected = {}
    for config, paths in candidates.items():
        if len(paths) > 1:
            paths = [p for p in paths if re.search(r'XY0p1(?:_|$)', str(p.parent), re.I)]
        if len(paths) != 1:
            raise ValueError(f'Ambiguous dedicated IFU CSVs for {config}; select a single cube-background directory')
        selected[config] = paths[0]

    def provider(grating, filt, wavelength_um, epoch=None):
        key = (str(grating).upper(), str(filt).upper())
        if key not in selected:
            raise FileNotFoundError(f'No dedicated IFU background for {key} in {directory}')
        estimate = load_diagnostic_background(selected[key].parent, *key, wavelength_um)
        for item in estimate['used']:
            item.update(source='dedicated_IFU_smoothed', slit='dedicated_IFU', science_epoch=epoch)
        estimate['n_slits'] = np.zeros(len(wavelength_um), dtype=int)
        return estimate

    return provider


def apply_to_pointing(pointing, background_dir=None, gap_policy='flag'):
    """Subtract from all existing NOBG L3 cubes, retaining their geometry/ERR."""
    pointing = Path(pointing).expanduser().resolve()
    provider = dedicated_background_provider(background_dir or find_background_directory(pointing))
    cubes = sorted((pointing / 'L3').rglob('*NOBG*_s3d.fits'))
    if not cubes:
        raise FileNotFoundError(f'No NOBG science cubes under {pointing / "L3"}')
    # Validate every configuration before writing corrected cubes.
    estimates = []
    for cube in cubes:
        header = fits.getheader(cube)
        estimates.append(provider(header['GRATING'], header['FILTER'], cube_wavelengths(cube)))
    for cube, estimate in zip(cubes, estimates):
        output = cube.with_name(cube.name.replace('NOBG', 'BGSUB'))
        result = subtract_cube_background(cube, estimate, output, gap_policy)
        print(result or f'Withheld {output}; see its background JSON report')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pointings', nargs='+', type=Path)
    parser.add_argument('--background-dir', type=Path,
                        help='Dedicated background pointing, L3 tree, or single cube-background directory')
    parser.add_argument('--gap-policy', choices=['flag', 'withhold'], default='flag')
    args = parser.parse_args(argv)
    for pointing in args.pointings:
        apply_to_pointing(pointing, args.background_dir, args.gap_policy)


if __name__ == '__main__':
    main()
