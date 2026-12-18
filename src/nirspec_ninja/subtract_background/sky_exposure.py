"""Accepted sky area and area × integration time for comparison plot summaries.

Sum contributions before taking a wavelength median. These are geometric
exposures, not independent-sample counts or optimal-median noise predictions.
Existing spectra, selections, and on-disk schemas are unchanged.
"""
import json
from pathlib import Path

import numpy as np
from astropy.io import fits


SLIT_WIDTH_ARCSEC = dict(S200A1=.2, S200A2=.2, S200B1=.2, S400A1=.4, S1600A1=1.6)


def _metadata(path):
    metadata = path.with_name(path.name.replace('_median_bkg.csv', '_smoothed_bkg.json'))
    return json.loads(metadata.read_text()) if metadata.is_file() else {}


def _positive(value):
    return value is not None and np.isfinite(value) and value > 0


def _slit_geometry(path):
    """Use the actual rectified WCS row scale, not nominal detector sampling."""
    from stdatamodels.jwst import datamodels
    result = {}
    with datamodels.open(path) as model:
        for slit in model.slits if hasattr(model, 'slits') else [model]:
            ny, nx = slit.data.shape
            ra, dec, _ = slit.meta.wcs(np.array([(nx-1)/2]*2), np.array([(ny-1)/2, (ny-1)/2+1]))
            dra = (ra[1] - ra[0] + 180) % 360 - 180
            scale = np.hypot(dra * np.cos(np.deg2rad(np.mean(dec))), dec[1]-dec[0]) * 3600
            width = SLIT_WIDTH_ARCSEC.get(str(slit.name).upper())
            if width is not None and _positive(scale):
                result[str(slit.name).upper()] = scale * width
    return result


def sky_exposure_arrays(method, path, wave):
    """Return summed accepted area and area-time on wave, or None if unrecorded."""
    from nirspec_ninja.diagnostics import fs_gradients as diag
    path = Path(path)
    metadata = _metadata(path)
    if method in ('FS', 'FS_no1600', 'FS_200'):
        from .pool_backgrounds import fs_measurements
        from .paths import fs_root_for_group
        members = path.parent / 'members.json'
        # Pooled products record the reviewed source overrides in their inputs.
        groups = ([members] if members.is_file() else list(dict.fromkeys(
            Path(item['path']).parent / 'members.json'
            for item in metadata.get('inputs', [])
            if Path(item['path']).name == 'FS_bkg_override.txt')))
        if not groups or any(not group.is_file() for group in groups):
            return None
        wanted = set(metadata.get('measurements', [])) if metadata.get('pooled') else None
        area, area_time = np.zeros(len(wave)), np.zeros(len(wave))
        used = set()
        for group_path in groups:
            group = json.loads(group_path.read_text())
            if (group['grating'], group['filter']) != tuple(path.name.split('_')[:2]):
                continue
            sources = {}
            _, inputs, _ = fs_measurements(fs_root_for_group(group_path.parent), group, pixel_sources=sources)
            files = [Path(item['path']) for item in inputs if item['path'].endswith('_s2d.fits')]
            slit_names = {}
            for source in files:
                with fits.open(source) as hdus:
                    slit_names[source] = {hdu.header.get('SLTNAME', '').upper() for hdu in hdus}
            geometry = {}
            for label, (slit, mask) in sources.items():
                if label in used or wanted is not None and label not in wanted:
                    continue
                pointing = label.split('/')[-2]
                candidates = [p for p in files if p.parent.parent.name == pointing
                              and slit.name in slit_names[p]]
                if len(candidates) != 1:
                    return None
                source = candidates[0]
                if source not in geometry:
                    geometry[source] = _slit_geometry(source)
                row_area = geometry[source].get(slit.name)
                exposure = fits.getheader(source).get('EFFEXPTM')
                if row_area is None or not _positive(exposure):
                    return None
                counts = diag.spatial_pixel_counts(slit, wave, extra_excluded_rows=mask)
                area += counts * row_area
                area_time += counts * row_area * exposure
                used.add(label)
        if not used or wanted is not None and used != wanted:
            return None
        return area, area_time

    if metadata.get('pooled'):
        inputs = list(dict.fromkeys(Path(item['path']) for item in metadata.get('inputs', [])
                                   if item['path'].endswith('_median_bkg.csv')))
        if not inputs:
            return None
        total = np.zeros((2, len(wave)))
        for source in inputs:
            if not source.is_file():
                return None
            table = np.atleast_1d(np.genfromtxt(source, delimiter=',', names=True))
            native = sky_exposure_arrays(method, source, table['wavelength_um'])
            if native is None:
                return None
            grid, values = table['wavelength_um'], table['median_bkg_MJy_sr']
            right = np.clip(np.searchsorted(grid, wave), 0, len(grid)-1)
            left = np.maximum(right-1, 0)
            nearest = np.where(abs(grid[left]-wave) <= abs(grid[right]-wave), left, right)
            valid = np.isfinite(diag.interpolate_valid_runs(grid, values, wave))
            total += np.where(valid, np.asarray(native)[:, nearest], 0)
        return tuple(total)

    cube = Path(metadata['input_cube']) if metadata.get('input_cube') else None
    stats = path.with_name(path.name.replace('_median_bkg.csv', '_spatial_stats.csv'))
    if cube is None or not cube.is_file() or not stats.is_file():
        return None
    table = np.atleast_1d(np.genfromtxt(stats, delimiter=',', names=True))
    if not np.array_equal(table['wavelength_um'], wave):
        raise ValueError(f'Spatial statistics wavelength grid differs from {path}')
    exposure = fits.getheader(cube).get('EFFEXPTM')
    pixel_area = fits.getheader(cube, 'SCI').get('PIXAR_A2')
    if not _positive(exposure) or not _positive(pixel_area):
        return None
    area = table['n_spaxels'] * pixel_area
    return area, area * exposure


def sky_exposure_summary(method, pair, spectrum, intervals):
    """Wavelength medians on exactly the support used for the noise statistics."""
    wave, _, valid = spectrum
    selected = valid & np.array([any(lo <= w <= hi for lo, hi in intervals) for w in wave])
    if not selected.any():
        return ['—', '—']
    arrays = sky_exposure_arrays(method, pair['median'], wave)
    if arrays is None:
        return ['not recorded', 'not recorded']
    return [f'{np.median(values[selected]):.3g}' for values in arrays]
