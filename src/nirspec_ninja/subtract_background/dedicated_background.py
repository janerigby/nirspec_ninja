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
    """Resolve the same validated selection used by launchers (including tables)."""
    from nirspec_ninja.pipeline.background_selection import select_backgrounds
    target = Path(target).expanduser().resolve()
    if not target.is_dir():
        raise ValueError("Background defaults require an existing reduced target directory")
    files = sorted((target / 'L2b/sci').glob('*_cal.fits'))
    if not files:
        raise ValueError(f'Background defaults require calibrated science membership: {target}')
    rows, _ = select_backgrounds(target, files)
    methods = {r['selected_method'] for r in rows}
    if len(methods) != 1:
        raise ValueError('Background methods differ across epochs/configurations; use select_backgrounds')
    return methods.pop()


def _family(name):
    if re.match(r'^SUNBURST(?:\d|$|[-_.])', str(name), re.I):
        return 'SUNBURST'
    if re.match(r'^(?:WAZ|J1241\+2219)(?:$|[-_.])', str(name), re.I):
        return 'WAZ'
    from .compare_backgrounds import _target_name
    return re.sub(r'[-_.]IFU$', '', _target_name(name), flags=re.I).upper()


def find_background_directory(pointing):
    """Find exactly one sibling dedicated sky pointing, including WAZ aliases."""
    from .compare_backgrounds import SKY_SUFFIX
    pointing = Path(pointing).expanduser().resolve()
    candidates = [p for p in pointing.parent.iterdir() if p.is_dir()
                  and SKY_SUFFIX.search(p.name) and _family(p.name) == _family(pointing.name)]
    if len(candidates) != 1:
        raise ValueError(f'Expected one dedicated IFU background for {pointing}; found '
                         f'{len(candidates)}. Supply dedicated_background_dir / --background-dir.')
    return candidates[0] / 'L3'


def dedicated_background_provider(directory, *, science_files=None):
    """Resolve dedicated spectra against science membership; never share epochs."""
    if not science_files:
        raise ValueError("science_files are required to verify dedicated-background epochs")
    from nirspec_ninja.pipeline.background_selection import select_backgrounds
    target = Path(science_files[0]).resolve().parents[2]
    rows, provider = select_backgrounds(target, science_files, source="IFU", dedicated_dir=directory)
    def checked(grating, filt, wavelength_um, epoch=None):
        matches = {r["epoch"] for r in rows if (r["grating"], r["filter"]) == (grating, filt)
                   and epoch in (r["epoch"], r["observing_epoch"])}
        if len(matches) != 1:
            raise ValueError("Dedicated background requires one explicit matching science epoch")
        return provider(grating, filt, wavelength_um, matches.pop())
    return checked


def apply_to_pointing(pointing, background_dir=None, gap_policy='flag'):
    """Subtract from all existing NOBG L3 cubes, retaining their geometry/ERR."""
    pointing = Path(pointing).expanduser().resolve()
    from nirspec_ninja.pipeline.background_selection import select_backgrounds, cube_intervals, episodes
    science_files = sorted((pointing / "L2b/sci").glob("*_cal.fits"))
    if not science_files:
        raise FileNotFoundError(f"No science CAL membership to verify epochs in {pointing}")
    rows, provider = select_backgrounds(pointing, science_files, source="IFU", dedicated_dir=background_dir)
    cubes = sorted((pointing / 'L3').rglob('*NOBG*_s3d.fits'))
    if not cubes:
        raise FileNotFoundError(f'No NOBG science cubes under {pointing / "L3"}')
    # Validate every configuration before writing corrected cubes.
    estimates = []
    for cube in cubes:
        header = fits.getheader(cube)
        ranges = episodes(cube_intervals(cube))
        if len(ranges) != 1:
            raise ValueError(f"Mixed-epoch cube requires exposure-level subtraction and rebuilding: {cube}")
        from astropy.time import Time
        epoch = Time(ranges[0][0], format="mjd").isot[:10]
        matches = {r["epoch"] for r in rows if r["observing_epoch"] == epoch
                   and (r["grating"], r["filter"]) == (header["GRATING"], header["FILTER"])}
        if len(matches) != 1:
            raise ValueError(f"Ambiguous background assignment for {cube}")
        estimates.append(provider(header["GRATING"], header["FILTER"], cube_wavelengths(cube), matches.pop()))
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
