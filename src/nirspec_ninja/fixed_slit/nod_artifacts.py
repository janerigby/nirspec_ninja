"""EXPERIMENTAL: Find compact detector residuals repeated at S2D nod separations.

Masks are applied in memory; original FITS files are never changed. This is
an exploratory pattern screen, not a calibrated detector-defect classifier.
"""
import itertools
import warnings
import numpy as np
from scipy.ndimage import median_filter, maximum_filter, label, find_objects


def three_copy_matches(residual, error, good, offsets, wavelength):
    """Signed matched-footprint scores; three-copy geometry guards weak matches.

    Scores ignore covariance and template/position trials, so they are ranking
    statistics. Only three distinct well-separated nod offsets are supported.
    """
    if len(offsets) != 3 or np.min(np.diff(offsets)) / .105 < 3:
        return []
    shifts = (offsets - offsets[0]) / .105
    height, width = residual.shape
    best_score = np.full(residual.shape, -np.inf)
    amplitude = np.zeros(residual.shape)
    # Small bank allows the resampled bright pixel's fractional position to
    # fall on either side of the peak. Keep the signed fitted amplitudes.
    ivar = np.divide(1., error**2, out=np.zeros_like(error), where=good)
    numerator = np.where(good, residual, 0.) * ivar
    for dy, dx in itertools.product((-1, 1), repeat=2):
        terms = [(0, 0, 1.), (dy, 0, .4), (0, dx, .4), (dy, dx, .16)]
        num = np.zeros_like(residual); den = np.zeros_like(residual); complete = good.copy()
        for yy, xx, weight in terms:
            num += weight * np.roll(numerator, (-yy, -xx), axis=(0, 1))
            den += weight**2 * np.roll(ivar, (-yy, -xx), axis=(0, 1))
            complete &= np.roll(good, (-yy, -xx), axis=(0, 1))
        complete[:2] = complete[-2:] = False
        complete[:, :2] = complete[:, -2:] = False
        score = np.divide(num, np.sqrt(den), out=np.full_like(num, -np.inf), where=complete & (den > 0))
        take = score > best_score
        best_score[take] = score[take]
        amplitude[take] = np.divide(num, den, out=np.zeros_like(num), where=den > 0)[take]
    peaks = (best_score >= 2.) & (best_score == maximum_filter(best_score, size=3, mode='constant', cval=-np.inf))
    results = []; seen = set()
    for row, column in np.argwhere(peaks):
        row, column = int(row), int(column)
        # Anchor at the low-row copy; search only one pixel around predicted
        # nod positions. All copies must share one native spectral column.
        if row + shifts[-1] >= height - 2:
            continue
        positions = [(int(row), int(column))]
        for shift in shifts[1:]:
            expected = int(round(row + shift))
            y0, y1 = max(2, expected-1), min(height-2, expected+2)
            x0, x1 = max(2, column-1), min(width-2, column+2)
            local = np.where(peaks[y0:y1, x0:x1], best_score[y0:y1, x0:x1], -np.inf)
            if not local.size or not np.isfinite(local.max()):
                break
            yy, xx = np.unravel_index(np.argmax(local), local.shape)
            positions.append((y0+int(yy), x0+int(xx)))
        if len(positions) != 3 or len({x for y,x in positions}) != 1:
            continue
        if any(abs((y-row)-shift) > .6 for (y,x),shift in zip(positions,shifts)):
            continue
        if any(good[y-2:y+3,x-2:x+3].mean() < .8 for y,x in positions):
            continue
        key = tuple(positions)
        if key in seen:
            continue
        seen.add(key)
        scores = np.array([best_score[y,x] for y,x in positions])
        amps = np.array([amplitude[y,x] for y,x in positions])
        joint = float(scores.sum()/np.sqrt(3.))
        if joint < 7 or (scores >= 3).sum() < 2 or amps.min() <= 0 or amps.max()/amps.min() > 4:
            continue
        # A broad real emission line must not be excised as three knots:
        # require valleys between the compact replicas, using spectral excess.
        valleys = []
        for (y0,x0),(y1,x1) in zip(positions[:-1], positions[1:]):
            middle = residual[y0+2:y1-1, min(x0,x1):max(x0,x1)+1]
            vals = middle[np.isfinite(middle)]
            valleys.append(float(np.median(vals)) if len(vals) else np.inf)
        if max(valleys) > .6 * amps.min():
            continue
        spots = [dict(row=y,column=x,wavelength_um=float(wavelength[y,x]),
                      matched_score=float(best_score[y,x]),peak_excess=float(amplitude[y,x]),
                      bounds=[y,y+2,x,x+2]) for y,x in positions]
        results.append(dict(method='three_copy_joint',joint_score=joint,copy_scores=scores.tolist(),
                            valley_excess=valleys,spots=spots,copies=3))
    return results


def find_nod_artifacts(data, error, wavelength, offsets_arcsec, valid=None):
    data, error, wavelength = map(lambda a: np.asarray(a, float), (data, error, wavelength))
    if data.ndim != 2 or data.shape != error.shape or data.shape != wavelength.shape:
        raise ValueError('Incompatible SCI/ERR/WAVELENGTH shapes')
    good = np.isfinite(data) & np.isfinite(error) & (error > 0) & np.isfinite(wavelength)
    good &= (wavelength >= .6) & (wavelength <= 5.3)
    if valid is not None:
        good &= valid
    offsets = np.unique(np.round(np.asarray(offsets_arcsec, float), 3))
    offsets = offsets[np.isfinite(offsets)]
    separations = sorted({abs(a - b) / .105 for a, b in itertools.combinations(offsets, 2)
                          if .2 < abs(a - b) < 10})
    mask = np.zeros(data.shape, bool)
    report = dict(status='ok' if separations else 'unassessed',
                  reason=None if separations else 'No usable multiple-nod offsets',
                  settings=dict(peak_sigma=20., footprint_sigma=12., max_height=3,
                                max_width=4, column_tolerance=1, spacing_tolerance_rows=1.2,
                                approximate_pixel_scale_arcsec=.105, mask_padding_pixels=1,
                                minimum_copies=2, maximum_peak_ratio=4., joint_threshold=7., joint_copy_minimum=2.,
                                joint_two_copies_minimum=3., joint_maximum_valley_fraction=.6,
                                joint_column_tolerance=0, joint_spacing_tolerance_rows=.6),
                  offsets_arcsec=offsets.tolist(), expected_separations_rows=separations,
                  groups=[], masked_pixels=0, masked_columns=[])
    if not separations:
        return mask, report
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        baseline = np.nanmedian(np.where(good, data, np.nan), axis=1)
    filled = np.where(good, data, np.nan_to_num(baseline)[:, None])
    excess = np.minimum(filled - median_filter(filled, size=(1, 9), mode='nearest'),
                        filled - median_filter(filled, size=(7, 1), mode='nearest'))
    significance = np.divide(excess, error, out=np.zeros_like(data), where=good)
    blobs, _ = label(good & (significance >= 12.))
    spots = []
    for index, bounds in enumerate(find_objects(blobs), 1):
        if bounds is None:
            continue
        ys, xs = bounds
        if ys.stop - ys.start > 3 or xs.stop - xs.start > 4:
            continue
        local = np.where(blobs[bounds] == index, significance[bounds], -np.inf)
        iy, ix = np.unravel_index(np.argmax(local), local.shape)
        y, x = ys.start + iy, xs.start + ix
        if significance[y, x] < 20 or y < 3 or y >= data.shape[0] - 3 or x < 2 or x >= data.shape[1] - 2:
            continue
        if good[y-2:y+3, x-2:x+3].mean() < .8:
            continue
        spots.append(dict(row=int(y), column=int(x), wavelength_um=float(wavelength[y, x]),
                          peak_sigma=float(significance[y, x]), peak_excess=float(excess[y, x]),
                          bounds=[ys.start, ys.stop, xs.start, xs.stop]))
    # Connected matches permit two copies when another nod copy is absent or
    # weak, but require a similar compact shape and peak excess.
    adjacency = {i: set() for i in range(len(spots))}
    for i, j in itertools.combinations(range(len(spots)), 2):
        a, b = spots[i], spots[j]
        if abs(a['column'] - b['column']) > 1 or abs(a['row'] - b['row']) < 3:
            continue
        if min(abs(abs(a['row'] - b['row']) - v) for v in separations) > 1.2:
            continue
        if max(a['peak_excess'], b['peak_excess']) / min(a['peak_excess'], b['peak_excess']) > 4:
            continue
        adjacency[i].add(j); adjacency[j].add(i)
    unseen = set(adjacency)
    while unseen:
        stack = [unseen.pop()]; component = set(stack)
        while stack:
            for j in adjacency[stack.pop()] & unseen:
                unseen.remove(j); component.add(j); stack.append(j)
        if len(component) < 2:
            continue
        group = [spots[i] for i in sorted(component)]
        for spot in group:
            y0, y1, x0, x1 = spot['bounds']
            mask[max(0,y0-1):min(data.shape[0],y1+1), max(0,x0-1):min(data.shape[1],x1+1)] = True
        report['groups'].append(dict(method='strong_repeated',spots=group, copies=len(group)))
    spectral_residual = filled - median_filter(filled, size=(1, 9), mode='nearest')
    for group in three_copy_matches(spectral_residual, error, good, offsets, wavelength):
        # Do not list a strong-rule match twice.
        if all(mask[s['row'], s['column']] for s in group['spots']):
            continue
        for spot in group['spots']:
            y, x = spot['row'], spot['column']
            mask[max(0,y-2):min(data.shape[0],y+3), max(0,x-2):min(data.shape[1],x+3)] = True
        report['groups'].append(group)
    report.update(masked_pixels=int(mask.sum()), masked_columns=np.flatnonzero(mask.any(axis=0)).tolist())
    return mask, report


def mask_from_hdus(hdus, version=1):
    """Read validity/nod metadata from a single-slit S2D HDU list."""
    data = hdus['SCI', version].data
    valid = np.ones(data.shape, bool)
    if ('WHT', version) in hdus:
        w = hdus['WHT', version].data
        valid &= np.isfinite(w) & (w > 0)
    if ('DQ', version) in hdus:
        valid &= (hdus['DQ', version].data & 1) == 0
    offsets = []
    if 'HDRTAB' in hdus and 'YOFFSET' in hdus['HDRTAB'].data.names:
        offsets = hdus['HDRTAB'].data['YOFFSET']
    return find_nod_artifacts(data, hdus['ERR', version].data,
                              hdus['WAVELENGTH', version].data, offsets, valid)
