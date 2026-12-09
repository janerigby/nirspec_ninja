"""CAL detector v2 for fixed-slit discrete-source extraction; no percentile quotas.
Detector persistence proposes candidates. Leave-other-nod sky comparisons veto sky signal.
All returned flags are exposure-specific. No files are modified.
"""
import warnings
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.ndimage import map_coordinates
PARAMETERS = dict(spectral_window=15, persistent_median_z=2.5, persistent_nod_z=2.0, persistent_min_nods=2, sky_z=3.0, gradient_allowance=0.5, flag_native_z=2.0, sample_sky_z=1.5, max_effective_repeats=4.0, opposite_native_z=4.0, opposite_sky_z=3.5, retain_v1_strong_checks=True, median_standard_error_correction=True, flat_variance_fully_shared=True, transient_native_z=8.0, transient_sky_z=6.0, transient_min_reference_nods=2)

def highpass(data):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        continuum = np.nanmedian(sliding_window_view(np.pad(data, ((0, 0), (7, 7)), constant_values=np.nan), 15, axis=1), axis=-1)
    return data - continuum

def interpolate(image, x, y, good):
    """Finite bilinear interpolation with variance handled separately by caller."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    finite = np.isfinite(x) & np.isfinite(y)
    x = np.where(finite, x, -100)
    y = np.where(finite, y, -100)
    denom = map_coordinates(good.astype(float), [y, x], order=1, mode='constant', cval=0, prefilter=False)
    num = map_coordinates(np.where(good, image, 0.0), [y, x], order=1, mode='constant', cval=0, prefilter=False)
    value = np.divide(num, denom, out=np.full(x.shape, np.nan), where=(denom >= 0.8) & finite)
    return value

def flat_variance(model):
    v = getattr(model, 'var_flat', None)
    if v is None or np.shape(v) != model.data.shape:
        return model.err ** 2
    return np.where(np.isfinite(v) & (v >= 0), np.minimum(v, model.err ** 2), model.err ** 2)

def detect_cal_artifacts(models):
    p = PARAMETERS
    n = len(models)
    names = [m.meta.filename for m in models]
    if any((not name for name in names)) or len(set(names)) != n:
        raise ValueError('Distinct exposure filenames are required; duplicated inputs are not independent evidence')
    nod = np.asarray([m.meta.dither.position_number for m in models])
    nods = np.unique(nod)
    if len(nods) < 3:
        raise ValueError('v2 requires at least three independent nod positions')
    x0 = max((m.xstart for m in models))
    y0 = max((m.ystart for m in models))
    x1 = min((m.xstart + m.data.shape[1] for m in models))
    y1 = min((m.ystart + m.data.shape[0] for m in models))
    if x1 <= x0 or y1 <= y0:
        raise ValueError('CAL cutouts do not share a detector footprint')
    residual = []
    good = []
    gradient = []
    zstack = []
    flat = []
    for m in models:
        g = np.isfinite(m.data) & np.isfinite(m.err) & (m.err > 0) & (m.dq & 1 == 0)
        d = np.where(g, m.data, np.nan)
        r = highpass(d)
        grad = np.zeros(d.shape, float)
        for axis in [0, 1]:
            delta = np.abs(np.diff(r, axis=axis))
            sl1 = [slice(None), slice(None)]
            sl2 = sl1.copy()
            sl1[axis] = slice(1, None)
            sl2[axis] = slice(None, -1)
            grad[tuple(sl1)] = np.fmax(grad[tuple(sl1)], delta)
            grad[tuple(sl2)] = np.fmax(grad[tuple(sl2)], delta)
        residual.append(r)
        good.append(g & np.isfinite(r))
        gradient.append(grad)
        flat.append(flat_variance(m))
        ys = slice(y0 - m.ystart, y1 - m.ystart)
        xs = slice(x0 - m.xstart, x1 - m.xstart)
        zstack.append(np.where(g[ys, xs], r[ys, xs] / m.err[ys, xs], np.nan))
    zstack = np.asarray(zstack)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        by_nod = np.asarray([np.nanmedian(zstack[nod == k], axis=0) for k in nods])
        median_z = np.nanmedian(by_nod, axis=0)
    sign = np.where(median_z >= 0, 1.0, -1.0)
    support = np.sum(by_nod * sign >= p['persistent_nod_z'], axis=0)
    persistent = (abs(median_z) >= p['persistent_median_z']) & (support >= p['persistent_min_nods'])
    transient = np.any(abs(zstack) >= p['transient_native_z'], axis=0)
    yy, xx = np.where(persistent | transient)
    xd = xx + x0
    yd = yy + y0
    nc = len(xd)
    flags = [np.zeros(m.data.shape, bool) for m in models]
    if not nc:
        return (flags, dict(candidate_pixels=0, flagged_samples=0, parameters=p, candidates=[]))
    native = np.full((n, nc), np.nan)
    ownerr = np.full_like(native, np.nan)
    ownflat = np.full_like(native, np.nan)
    sky = np.full_like(native, np.nan)
    skyerr = np.full_like(native, np.nan)
    skyerr_legacy = np.full_like(native, np.nan)
    gr = np.full_like(native, np.nan)
    refcount = np.zeros((n, nc), int)
    for i, m in enumerate(models):
        x = xd - m.xstart
        y = yd - m.ystart
        native[i] = residual[i][y, x]
        ownerr[i] = np.where(good[i][y, x], m.err[y, x], np.nan)
        ownflat[i] = flat[i][y, x]
        world = m.meta.wcs(x, y)
        nod_values = []
        nod_errors = []
        nod_errors_legacy = []
        nod_flats = []
        nod_grads = []
        for k in nods:
            if k == nod[i]:
                continue
            values = []
            errors = []
            flats = []
            grads = []
            for j in np.flatnonzero(nod == k):
                other = models[j]
                qx, qy = other.meta.wcs.invert(*world)
                independent = np.hypot(qx + other.xstart - xd, qy + other.ystart - yd) > 2.0
                fv = interpolate(np.sqrt(flat[j]), qx, qy, good[j])
                fv[~independent] = np.nan
                flats.append(fv)
                value = interpolate(residual[j], qx, qy, good[j])
                error = interpolate(other.err, qx, qy, good[j])
                gg = interpolate(gradient[j], qx, qy, good[j])
                value[~independent] = np.nan
                error[~independent] = np.nan
                gg[~independent] = np.nan
                values.append(value)
                errors.append(error)
                grads.append(gg)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                nod_values.append(np.nanmedian(values, axis=0))
                nod_errors_legacy.append(np.nanmedian(errors, axis=0))
                counts = np.sum(np.isfinite(errors), axis=0)
                neff = np.minimum(counts, p['max_effective_repeats'])
                factor = np.minimum(1.0, np.sqrt(np.pi / (2 * np.maximum(neff, 1))))
                flat_error = np.nanmedian(flats, axis=0)
                nod_flats.append(flat_error)
                total_error = np.nanmedian(errors, axis=0)
                nod_errors.append(np.sqrt(np.maximum(total_error ** 2 - flat_error ** 2, 0.0) * factor ** 2 + flat_error ** 2))
                nod_grads.append(np.nanmedian(grads, axis=0))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            sky[i] = np.nanmedian(nod_values, axis=0)
            skyerr_legacy[i] = np.nanmedian(nod_errors_legacy, axis=0)
            reference_flat = np.nanmedian(nod_flats, axis=0)
            reference_total = np.nanmedian(nod_errors, axis=0)
            reference_factor = np.minimum(1.0, np.sqrt(np.pi / (2 * np.maximum(np.sum(np.isfinite(nod_values), axis=0), 1))))
            skyerr[i] = np.sqrt(np.maximum(reference_total ** 2 - reference_flat ** 2, 0.0) * reference_factor ** 2 + reference_flat ** 2)
            gr[i] = np.nanmedian(nod_grads, axis=0)
        refcount[i] = np.sum(np.isfinite(nod_values), axis=0)
    sigma = np.sqrt(ownerr ** 2 + skyerr ** 2)
    difference = native - sky
    excess = np.abs(difference) - p['gradient_allowance'] * gr
    skyz = np.divide(excess, sigma, out=np.full_like(excess, np.nan), where=sigma > 0)
    nativez = native / ownerr
    # Pool only independent target noise. Shared sky/flat variance stays a floor;
    # gradient allowances never average down. Repeat gains are capped.
    group_scores = []
    group_uncertainties = []
    group_shared_floors = []
    group_counts = []
    for k in nods:
        ix = nod == k
        valid = (refcount[ix] >= 1) & np.isfinite(difference[ix]) & np.isfinite(ownerr[ix])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            signed = np.where(valid, difference[ix] * sign[yy, xx], np.nan)
            location = np.nanmedian(signed, axis=0)
            scatter = 1.4826 * np.nanmedian(abs(signed - location), axis=0)
            target_shared_variance = np.nanmedian(np.where(valid, ownflat[ix], np.nan), axis=0)
            target_variance = np.nanmedian(np.where(valid, np.maximum(ownerr[ix] ** 2 - ownflat[ix], 0.0), np.nan), axis=0)
            reference_variance = np.nanmedian(np.where(valid, skyerr[ix] ** 2, np.nan), axis=0)
            neff = np.minimum(valid.sum(axis=0), p['max_effective_repeats'])
            uncertainty = np.sqrt(np.fmax(target_variance, scatter ** 2) * np.minimum(1.0, np.pi / (2 * np.maximum(neff, 1))) + target_shared_variance + reference_variance)
            allowance = p['gradient_allowance'] * np.nanmedian(np.where(valid, gr[ix], np.nan), axis=0)
            group_uncertainties.append(uncertainty)
            group_shared_floors.append(np.sqrt(target_shared_variance + reference_variance))
            group_counts.append(neff)
            group_scores.append(np.divide(location - allowance, uncertainty, out=np.full(nc, np.nan), where=(uncertainty > 0) & (neff > 0)))
    group_scores = np.asarray(group_scores)
    pooled_confirmed = persistent[yy, xx] & (np.sum(group_scores >= p['sky_z'], axis=0) >= 2)
    # Retain the frozen strong checks: pooling can dilute variable defects.
    legacy_seed = (abs(median_z[yy, xx]) >= 4.0) & (np.sum(by_nod[:, yy, xx] * sign[yy, xx] >= 3.0, axis=0) >= 2)
    legacy_skyscore = excess / np.sqrt(ownerr ** 2 + skyerr_legacy ** 2)
    legacy_consistent = (legacy_skyscore >= 3.5) & (difference * sign[yy, xx] > 0) & (nativez * sign[yy, xx] >= 3.0) & (refcount >= 1)
    legacy_confirmed = legacy_seed & (np.sum(np.asarray([np.any(legacy_consistent[nod == k], axis=0) for k in nods]), axis=0) >= 2)
    confirmed = pooled_confirmed | legacy_confirmed
    # Confirm coordinates jointly, but keep decisions exposure-specific and sky-vetoed.
    signed_sample = (difference * sign[yy, xx] - p['gradient_allowance'] * gr) / sigma
    rows = []
    for k, (dx, dy) in enumerate(zip(xd, yd)):
        reasons = []
        sample_flags = []
        for i, m in enumerate(models):
            stable = bool(confirmed[k] and nativez[i, k] * sign[yy[k], xx[k]] >= p['flag_native_z'])
            if stable and refcount[i, k] > 0:
                stable = bool(signed_sample[i, k] >= p['sample_sky_z'])
            opposite = bool(confirmed[k] and abs(nativez[i, k]) >= p['opposite_native_z'] and (nativez[i, k] * sign[yy[k], xx[k]] < 0) and (skyz[i, k] >= p['opposite_sky_z']) and (difference[i, k] * nativez[i, k] > 0) and (refcount[i, k] >= 1))
            strong = bool(abs(nativez[i, k]) >= p['transient_native_z'] and skyz[i, k] >= p['transient_sky_z'] and (refcount[i, k] >= p['transient_min_reference_nods']))
            flag = stable or opposite or strong
            if flag:
                flags[i][dy - m.ystart, dx - m.xstart] = True
            sample_flags.append(flag)
            reasons.append('persistent_edge_inference' if stable and refcount[i, k] == 0 else 'persistent_sky_disagreement' if stable else 'opposite_excursion_at_confirmed_pixel' if opposite else 'strong_single_exposure' if strong else 'retained')
        rows.append(dict(detector=[int(dx), int(dy)], median_nod_z=float(median_z[yy[k], xx[k]]), persistent_seed=bool(persistent[yy[k], xx[k]]), confirmed_persistent=bool(confirmed[k]), pooled_confirmation=bool(pooled_confirmed[k]), legacy_confirmation=bool(legacy_confirmed[k]), nod_group_scores=group_scores[:, k].tolist(), nod_group_uncertainty=[float(v[k]) for v in group_uncertainties], nod_group_shared_floor=[float(v[k]) for v in group_shared_floors], nod_group_effective_repeats=[float(v[k]) for v in group_counts], native_z=nativez[:, k].tolist(), sky_disagreement_z_after_gradient=skyz[:, k].tolist(), reference_nods=refcount[:, k].tolist(), flags=sample_flags, reasons=reasons))
    return (flags, dict(parameters=p, candidate_pixels=nc, confirmed_detector_pixels=int(confirmed.sum()), flagged_detector_pixels=int(sum((any(a['flags']) for a in rows))), flagged_samples=int(sum((a.sum() for a in flags))), candidates=rows))
ALGORITHM_VERSION = 'cal-detector-v2'

def apply_cal_artifacts(models, enabled=True):
    """Apply exposure-specific DO_NOT_USE flags in memory, within one sky strip.

    Fewer than three nod positions cannot support the sky comparison: retain
    original flags and report the skip explicitly. Callers own the models.
    """
    if not enabled:
        return dict(status='disabled', algorithm=ALGORITHM_VERSION, flagged_samples=0)
    if not models:
        raise ValueError('No CAL exposures supplied')
    keys = {(m.name, m.meta.instrument.detector, m.meta.instrument.grating, m.meta.instrument.filter, m.meta.bunit_data) for m in models}
    if len(keys) != 1:
        raise ValueError('CAL detector requires one slit/detector/configuration/unit')
    nods = [m.meta.dither.position_number for m in models]
    if any((n is None or n <= 0 for n in nods)) or len(set(nods)) < 3:
        reason = 'At least three distinct nod positions within the same transverse group are required'
        # Expected for unsupported nod patterns; retain the reason in reports
        # without emitting a warning for every transverse group.
        return dict(status='skipped', algorithm=ALGORITHM_VERSION, reason=reason, flagged_samples=0)
    flags, report = detect_cal_artifacts(models)
    added = 0
    for model, mask in zip(models, flags, strict=True):
        added += int(np.count_nonzero(mask & (model.dq & 1 == 0)))
        model.dq[mask] |= np.uint32(1)
    return dict(report, status='complete', algorithm=ALGORITHM_VERSION, newly_flagged_samples=added, exposures=[m.meta.filename for m in models])

def json_safe(value):
    """Convert diagnostic nonfinite scores to JSON null, never invented zeros."""
    if isinstance(value, dict):
        return {k: json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [json_safe(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.generic):
        return value.item()
    return value
