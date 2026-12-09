"""Experimental background adaptation: v2 proposals plus a raw-sky veto.

Only retain flags with direct other-nod raw-surface-brightness disagreement.
A shared real sky spectrum can acquire different high-pass residuals at cutout
edges; compare unfiltered data as an extra veto. Nothing is applied in place.
The veto threshold 2 is provisional, not optimized or a false-discovery rate.
"""
import warnings
import numpy as np
from nirspec_ninja.fixed_slit.cal_artifacts import detect_cal_artifacts, interpolate

def detect_background_artifacts(models, raw_threshold=2.0):
    proposed, report = detect_cal_artifacts(models)
    nod = np.array([m.meta.dither.position_number for m in models])
    nods = np.unique(nod)
    good = [np.isfinite(m.data) & np.isfinite(m.err) & (m.err > 0) & (m.dq & 1 == 0) for m in models]
    gradients = []
    for m, g in zip(models, good):
        d = np.where(g, m.data, np.nan)
        grad = np.zeros(d.shape, float)
        for axis in (0, 1):
            delta = abs(np.diff(d, axis=axis))
            a = [slice(None)] * 2
            b = a.copy()
            a[axis] = slice(1, None)
            b[axis] = slice(None, -1)
            grad[tuple(a)] = np.fmax(grad[tuple(a)], delta)
            grad[tuple(b)] = np.fmax(grad[tuple(b)], delta)
        gradients.append(grad)
    retained = [np.zeros_like(f) for f in proposed]
    decisions = []
    for i, (m, f) in enumerate(zip(models, proposed)):
        y, x = np.where(f)
        if not len(x):
            continue
        world = m.meta.wcs(x, y)
        xd = x + m.xstart
        yd = y + m.ystart
        values = []
        errors = []
        grads = []
        for k in nods:
            if k == nod[i]:
                continue
            nv = []
            ne = []
            ng = []
            for j in np.flatnonzero(nod == k):
                other = models[j]
                qx, qy = other.meta.wcs.invert(*world)
                independent = np.hypot(qx + other.xstart - xd, qy + other.ystart - yd) > 2.0
                v = interpolate(other.data, qx, qy, good[j])
                e = interpolate(other.err, qx, qy, good[j])
                g = interpolate(gradients[j], qx, qy, good[j])
                v[~independent] = np.nan
                e[~independent] = np.nan
                g[~independent] = np.nan
                nv.append(v)
                ne.append(e)
                ng.append(g)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                values.append(np.nanmedian(nv, axis=0))
                errors.append(np.nanmedian(ne, axis=0))
                grads.append(np.nanmedian(ng, axis=0))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            sky = np.nanmedian(values, axis=0)
            skyerr = np.nanmedian(errors, axis=0)
            gradient = np.nanmedian(grads, axis=0)
        refs = np.isfinite(values).sum(axis=0)
        difference = m.data[y, x] - sky
        sigma = np.hypot(m.err[y, x], skyerr)
        score = (abs(difference) - 0.5 * gradient) / sigma
        candidate_sign = {tuple(c['detector']): np.sign(c['native_z'][i]) for c in report['candidates']}
        signs = np.array([candidate_sign[int(dx), int(dy)] for dx, dy in zip(xd, yd)])
        keep = (refs >= 1) & np.isfinite(score) & (score >= raw_threshold) & (difference * signs > 0)
        retained[i][y[keep], x[keep]] = True
        for dx, dy, s, r, k in zip(xd, yd, score, refs, keep):
            decisions.append(dict(exposure=i, detector=[int(dx), int(dy)], raw_score=float(s), reference_nods=int(r), retained=bool(k)))
    report = dict(report, source_flagged_samples=report['flagged_samples'], flagged_samples=int(sum((f.sum() for f in retained))), raw_veto_threshold=raw_threshold, raw_veto_decisions=decisions)
    return (retained, report)


ALGORITHM_VERSION = 'background-cal-v2-raw-sky-veto'


def prepare_background_container(container, position_tolerance=.03):
    """Deep-copy a Spec3 slit container and flag eligible sky strips in memory.

    Keep every exposure/group. Only PRISM fixed slits are validated. SourceModel-
    Container's original pre-outlier CAL has already been saved by Spec3.
    The caller owns/closes the returned copy. Original arrays are not modified.
    """
    from copy import deepcopy
    from .source_cal import footprint_geometry, group_transverse_positions
    from .cal_artifacts import PARAMETERS
    from stdatamodels.jwst.datamodels.dqflags import pixel

    # Validate even when the observation has no eligible group.
    group_transverse_positions([0.], position_tolerance)
    working = container.copy()
    try:
        # SourceModelContainer.copy preserves models but not association fields.
        for key in ('asn_table', 'asn_table_name', 'asn_exptypes', 'asn_n_members'):
            if hasattr(container, key):
                setattr(working, key, deepcopy(getattr(container, key)))
        parents = getattr(working, 'multiexposure', None)
        parent_meta = parents.meta.instance if parents is not None else {}

        def inherit_missing(destination, source):
            for key, value in source.items():
                if key not in destination or destination[key] is None:
                    destination[key] = deepcopy(value)
                elif isinstance(value, dict) and isinstance(destination[key], dict):
                    inherit_missing(destination[key], value)

        groups = {}
        for index, model in enumerate(working):
            inherit_missing(model.meta.instance, parent_meta)
            if model.meta.cal_step.outlier_detection == 'COMPLETE' or np.any(model.dq & pixel['OUTLIER']):
                raise ValueError('Background nod detection requires CAL data before Stage3 outlier rejection')
            key = (model.name, model.meta.instrument.detector, model.meta.instrument.grating,
                   model.meta.instrument.filter, model.meta.observation.visit_id, model.meta.bunit_data)
            groups.setdefault(key, []).append(index)
        reports = []
        for key, indices in groups.items():
            slit, detector, grating, filt, visit, unit = key
            record = dict(slit=slit, detector=detector, grating=grating, filter=filt, visit=visit,
                          member_indices=indices)
            if slit not in ('S200A1', 'S200A2', 'S400A1', 'S1600A1') or grating != 'PRISM':
                reports.append(dict(record, status='skipped', reason='Validated PRISM fixed slits only', flagged_samples=0))
                continue
            members = [working[i] for i in indices]
            geometry = footprint_geometry([m.meta.wcsinfo.s_region for m in members])
            transverse = group_transverse_positions(geometry['centers'], position_tolerance)
            for number, local in enumerate(transverse, 1):
                ix = [indices[i] for i in local]
                models = [working[i] for i in ix]
                nods = [m.meta.dither.position_number for m in models]
                group = dict(record, member_indices=ix, transverse_group=number,
                             exposures=[m.meta.filename for m in models], nods=nods)
                if any(n is None or n <= 0 for n in nods) or len(set(nods)) < 3:
                    reports.append(dict(group, status='skipped', reason='Fewer than three distinct nods within this transverse group', flagged_samples=0))
                    continue
                flags, diagnostic = detect_background_artifacts(models)
                added = 0
                for model, flag in zip(models, flags, strict=True):
                    added += int(np.count_nonzero(flag & ((model.dq & pixel['DO_NOT_USE']) == 0)))
                    model.dq[flag] |= np.uint32(pixel['DO_NOT_USE'])
                reports.append(dict(group, status='complete', newly_flagged_samples=added, **diagnostic))
        report = dict(algorithm=ALGORITHM_VERSION, source_parameters=dict(PARAMETERS),
                      raw_veto_threshold=2., position_tolerance=position_tolerance,
                      input_exposures=len(working), retained_exposures=len(working), groups=reports,
                      newly_flagged_samples=sum(r.get('newly_flagged_samples', 0) for r in reports))
        return working, report
    except Exception:
        working.close()
        raise
