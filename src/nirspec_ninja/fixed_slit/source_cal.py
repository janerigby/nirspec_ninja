"""Extract discrete sources from CALs grouped by transverse coverage.

Different across-slit sky strips never enter the same rectified product. Start
before Stage3 rejection; do not pass CRF products. FITS groups are retained even
when source coverage/brightness makes them unsuitable for 1D interpretation.
"""
from contextlib import ExitStack
from pathlib import Path
import hashlib
import json
import re
import warnings

import numpy as np
from astropy.io import fits

from .source_extraction import extract_source_s2d
from .spatial_diagnostics import diagnostic_trace
from nirspec_ninja.subtract_background.fs_background import SlitPixels


def footprint_geometry(regions):
    """Return transverse centers, widths and tangent-plane basis in arcsec."""
    polygons = []
    for region in regions:
        if not region or not region.startswith('POLYGON ICRS'):
            raise ValueError('A valid ICRS slit polygon is required for every exposure')
        values = [float(x) for x in re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', region)]
        polygon = np.asarray(values).reshape(-1, 2)
        if polygon.shape != (4, 2):
            raise ValueError('Expected a four-corner slit footprint')
        polygons.append(polygon)
    polygons = np.asarray(polygons)
    origin = polygons[0].mean(axis=0)
    origin[0] = np.rad2deg(np.angle(np.mean(np.exp(1j*np.deg2rad(polygons[0, :, 0]))))) % 360.
    # Unwrap RA around the first footprint, including the 0/360-degree boundary.
    delta = polygons - origin
    delta[..., 0] = (delta[..., 0] + 180.) % 360. - 180.
    scale = np.array([3600. * np.cos(np.deg2rad(origin[1])), 3600.])
    xy = delta * scale
    edges = np.roll(xy[0], -1, axis=0) - xy[0]
    along = edges[np.argmax(np.linalg.norm(edges, axis=1))]
    along /= np.linalg.norm(along)
    across = np.array([-along[1], along[0]])
    # Mixed rolls require a different projection/association, not silent grouping.
    for poly in xy:
        e = np.roll(poly, -1, axis=0) - poly
        direction = e[np.argmax(np.linalg.norm(e, axis=1))]
        if abs(direction @ along) / np.linalg.norm(direction) < np.cos(np.deg2rad(.1)):
            raise ValueError('Slit orientations differ by >0.1 degree; split the inputs by roll')
    return dict(centers=xy.mean(axis=1) @ across, widths=np.ptp(xy @ across, axis=1),
                origin=origin, scale=scale, across=across)


def group_transverse_positions(centers, tolerance=.03):
    """Complete-span clusters: a chain of small steps cannot bridge a slit move."""
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError('Position tolerance must be positive and finite')
    centers = np.asarray(centers, float)
    if not len(centers) or not np.all(np.isfinite(centers)):
        raise ValueError('Finite pointing centers are required')
    groups = []
    for index in np.argsort(centers):
        if not groups or centers[index] - centers[groups[-1][0]] > tolerance:
            groups.append([])
        groups[-1].append(int(index))
    return groups


def choose_bright_groups(records, minimum_fraction=.25, best_only=True):
    """Skip clearly faint groups; uncertain brightness comparisons remain separate.

    Five propagated ERR is a conservative heuristic, not a calibrated test in
    resampled data. No wavelength-dependent renormalization is fitted.
    """
    if not np.isfinite(minimum_fraction) or not 0 < minimum_fraction <= 1:
        raise ValueError('Minimum brightness fraction must be in (0, 1]')
    eligible = [r for r in records if r['coverage'] == 'inside'
                and r.get('brightness') is not None and r['brightness'] > 0]
    if not eligible:
        return None
    best = max(eligible, key=lambda r: r['brightness'])
    for r in records:
        r['selected'] = False
        if r['coverage'] != 'inside':
            r['selection_reason'] = 'source outside slit or near transverse edge'
        elif r.get('brightness') is None or r['brightness'] <= 0:
            r['selection_reason'] = 'no positive supported continuum measurement'
        else:
            noise = np.hypot(best['brightness_error'], r['brightness_error'])
            faint = (r['brightness'] < minimum_fraction * best['brightness']
                     and best['brightness'] - r['brightness'] > 5 * noise)
            r['selected'] = not faint and (not best_only or r is best)
            r['selection_reason'] = ('clearly faint relative to best position' if faint else
                                     'only brightest requested' if not r['selected'] else
                                     'retained as a separate source spectrum')
    return best['group']


def _brightness(model, center, width=7., band=(.6, 5.3)):
    """Matched fixed-width source-minus-local-background continuum diagnostic."""
    data, err, wave = model.data, model.err, model.wavelength
    rows = np.arange(data.shape[0])[:, None]
    good = np.isfinite(data) & np.isfinite(err) & (err > 0) & (model.wht > 0)
    source = (np.abs(rows-center) <= width/2) & good
    background = (np.abs(rows-center) >= width) & good
    n, nb = source.sum(axis=0), background.sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        w = np.nanmedian(wave, axis=0)
    bg = np.divide(np.where(background, data, 0).sum(axis=0), nb,
                   out=np.full(data.shape[1], np.nan), where=nb > 0)
    excess = np.where(source, data, 0).sum(axis=0) - n*bg
    variance = np.where(source, err**2, 0).sum(axis=0) + np.divide(
        n**2*np.where(background, err**2, 0).sum(axis=0), nb**2,
        out=np.full(data.shape[1], np.nan), where=nb > 0)
    from .fit_masks import fit_wavelength_mask
    valid = ((n >= np.floor(width)) & (nb >= 2) & (w >= band[0]) & (w <= band[1])
             & fit_wavelength_mask(w) & np.isfinite(excess))
    if valid.sum() < 10:
        return None, None
    return float(np.median(excess[valid])), float(1.2533*np.sqrt(variance[valid].sum())/valid.sum())


def _load_cal_models(paths, stack, slit):
    from stdatamodels.jwst import datamodels as dm
    from jwst.datamodels import SourceModelContainer
    models, origins = [], []
    for path in paths:
        if not str(path).lower().endswith('_cal.fits'):
            raise ValueError('Input must be a pre-Stage3 *_cal.fits, not CRF/S2D')
        parent = stack.enter_context(dm.open(path))
        if isinstance(parent, dm.MultiExposureModel):
            candidates = list(SourceModelContainer(parent))
        elif isinstance(parent, dm.MultiSlitModel):
            candidates = [dm.SlitModel(child.instance) for child in parent.slits]
        elif isinstance(parent, dm.SlitModel):
            candidates = [parent]
        else:
            raise ValueError(f'Unsupported CAL model: {type(parent).__name__}')
        for candidate in candidates:
            if slit and candidate.name.upper() != slit.upper():
                continue
            model = candidate.copy()
            # MultiSlit children often omit primary metadata. Fill missing leaves
            # without overwriting exposure-specific metadata in MultiExposure.
            def inherit_missing(destination, source):
                for key, value in source.items():
                    if key not in destination or destination[key] is None:
                        import copy
                        destination[key] = copy.deepcopy(value)
                    elif isinstance(value, dict) and isinstance(destination[key], dict):
                        inherit_missing(destination[key], value)
            inherit_missing(model.meta.instance, parent.meta.instance)
            if model.meta.cal_step.outlier_detection == 'COMPLETE' or np.any(model.dq & 16):
                raise ValueError('CAL already carries Stage3 OUTLIER rejection; original CAL required')
            models.append(model)
            stack.callback(model.close)
            origins.append(dict(input=str(Path(path).resolve()), exposure=model.meta.filename,
                                slit=model.name))
    if not models:
        raise ValueError('No matching slit exposures')
    keys = {(m.name, m.meta.instrument.detector, m.meta.instrument.grating,
             m.meta.instrument.filter, m.meta.observation.visit_id) for m in models}
    if len(keys) != 1:
        raise ValueError('Supply a single visit/slit/detector/grating/filter, or select --slit')
    identities = [(r['exposure'], r['slit']) for r in origins]
    if len(set(identities)) != len(identities):
        raise ValueError('Duplicate exposure/slit inputs')
    return models, origins


def extract_source_cal(infiles, outdir, *, slit=None, source_id='source001', reference=None,
                       position_tolerance=.03, minimum_fraction=.25, best_only=True,
                       threshold=10., clip_nan=5, prism_smoothing_um=.5,
                       cal_artifact_detection=True, extract_1d=True,
                       mask_nod_artifacts=False):
    """Save source-position 2D groups and extract supported bright groups only.

    reference is (RA deg, Dec deg), or None to locate the strongest continuum
    trace. One candidate source per call; repeat with explicit positions/IDs for
    multiple sources in a slit. All transverse groups get their own FITS.
    Detected sources blocked by aperture/background support are retried with a
    warned fixed partial aperture; weak detections still remain skipped.

    Source policy: retain detector/CAL masks, but never run generic Stage3
    outlier rejection. It can clip valid undersampled trace ridges even with
    correct transverse grouping. Final combination still uses IVM weights.
    See docs/experimental/FS_OUTLIER_REJECTION_POLICY.md for the measured bias.
    """
    from jwst.datamodels import ModelContainer
    from jwst.resample.resample_spec import ResampleSpec
    from jwst.lib.wcs_utils import get_wavelengths
    from .cal_artifacts import apply_cal_artifacts, json_safe
    infiles = [Path(p) for p in ([infiles] if isinstance(infiles, (str, Path)) else infiles)]
    if not re.fullmatch(r'[A-Za-z0-9_-]+', source_id):
        raise ValueError('source_id must contain only letters, digits, underscore or hyphen')
    group_transverse_positions([0.], position_tolerance)
    if not 0 < minimum_fraction <= 1:
        raise ValueError('Minimum brightness fraction must be in (0, 1]')
    if reference is not None:
        reference = np.asarray(reference, float)
        if reference.shape != (2,) or not np.all(np.isfinite(reference)) or not -90 <= reference[1] <= 90:
            raise ValueError('reference must be finite (RA, Dec) in degrees, with -90 <= Dec <= 90')
    if not np.isfinite(threshold) or threshold < 0 or not isinstance(clip_nan, int) or clip_nan < 0:
        raise ValueError('Require nonnegative finite threshold and integer clip_nan')
    outdir = Path(outdir)
    manifest = outdir / f'{source_id}_cal_extraction.json'
    if manifest.exists():
        raise FileExistsError(f'Output already exists: {manifest}; choose a new directory/source ID')
    outdir.mkdir(parents=True, exist_ok=True)
    records, products = [], []
    with ExitStack() as stack:
        models, origins = _load_cal_models(infiles, stack, slit)
        geometry = footprint_geometry([m.meta.wcsinfo.s_region for m in models])
        groups = group_transverse_positions(geometry['centers'], position_tolerance)
        for number, indices in enumerate(groups, 1):
            filename = outdir / f'{infiles[0].stem.removesuffix("_cal")}_{source_id}_S2Dnod{number}.fits'
            if filename.exists():
                raise FileExistsError(filename)
            container = ModelContainer([models[i] for i in indices])
            # Off-source transverse positions must never supply rejection evidence.
            artifacts = apply_cal_artifacts(list(container), enabled=cal_artifact_detection)
            artifact_path = filename.with_name(filename.stem + '_cal_artifacts.json')
            artifact_path.write_text(json.dumps(json_safe(artifacts), indent=2,
                                               allow_nan=False) + '\n')
            # Deliberately go straight from CAL masks to resampling. Generic
            # reference-image rejection biases valid source ridges low.
            result = ResampleSpec(container, good_bits='~DO_NOT_USE+NON_SCIENCE+UNRELIABLE_FLAT+SATURATED+DEAD+HOT',
                                  blendheaders=True, weight_type='ivm', pixfrac=1., kernel='square',
                                  fillval='NAN', enable_ctx=True, enable_var=True,
                                  compute_err='from_var').resample_many_to_one()
            result.wavelength = get_wavelengths(result)
            result.meta.cal_step.outlier_detection = 'SKIPPED'
            result.save(filename)
            with fits.open(filename, mode='update') as h:
                h[0].header['NODGRP'] = (number, 'Across-slit group, not along-slit nod')
                h[0].header['SRCID'] = source_id
                h[0].header['XSLITOL'] = (position_tolerance, 'Across-slit grouping tolerance [arcsec]')
                h[0].header['SRCREJ'] = ('CALV2' if artifacts['status'] == 'complete' else 'NONE',
                                       'CAL rejection; generic outliers skipped')
            pixels = SlitPixels(models[0].name, result.data, result.wavelength, result.err, None)
            trace = diagnostic_trace(pixels, clip_nan=clip_nan)
            r = dict(group=number, fits=str(filename.resolve()), members=[origins[i] for i in indices],
                     along_slit_nods=[models[i].meta.dither.position_number for i in indices],
                     transverse_center_arcsec=float(np.mean(geometry['centers'][indices])),
                     slit_width_arcsec=float(np.min(geometry['widths'][indices])), trace=trace,
                     coverage='uncertain', brightness=None, brightness_error=None, selected=False,
                     cal_artifacts=dict(status=artifacts['status'],
                         flagged_samples=artifacts['flagged_samples'],
                         reason=artifacts.get('reason'),
                         report=str(artifact_path.resolve())))
            if trace['status'] == 'ok' and trace.get('center') is not None:
                r['brightness'], r['brightness_error'] = _brightness(result, trace['center'])
            records.append(r);products.append(result)
        # Anchor the same source, never substitute another group's strongest trace.
        automatic_reference = reference is None
        if automatic_reference:
            supported = [r for r in records if r['trace'].get('significance') is not None
                         and r['trace']['significance'] > threshold and r['brightness'] is not None
                         and r['brightness'] > 0]
            if not supported:
                for r, product in zip(records, products):
                    r['selection_reason'] = 'no supported source anchor; inspect 2D or supply coordinates'
                    r['extraction'] = dict(status='skipped', reason=r['selection_reason'])
                    with fits.open(r['fits'], mode='update') as h:
                        h[0].header['SRCUSE'] = False
                        h[0].header['SRCOVR'] = 'uncertain'
                    product.close()
                report = dict(source_id=source_id, reference_radec_deg=None, best_group=None,
                              status='no_source_anchor', groups=records)
                manifest.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
                return report
            anchor = max(supported, key=lambda r:r['brightness'])
            model = products[anchor['group']-1]
            x = model.data.shape[1]//2
            ra, dec, _ = model.meta.wcs(x, anchor['trace']['center'])
            reference = (float(ra), float(dec))
        delta = np.asarray(reference, float)-geometry['origin']
        delta[0] = (delta[0]+180.) % 360.-180.
        source_cross = float((delta*geometry['scale']) @ geometry['across'])
        for r, model in zip(records, products):
            half = r['slit_width_arcsec']/2
            offset = abs(source_cross-r['transverse_center_arcsec'])
            r['source_cross_offset_arcsec'] = offset
            r['coverage'] = 'inside' if offset <= half-position_tolerance else 'outside' if offset > half+position_tolerance else 'edge'
            x = model.data.shape[1]//2
            _, _, wavelength = model.meta.wcs(x, model.data.shape[0]/2)
            _, center = model.meta.wcs.invert(*reference, wavelength)
            r['source_center_row'] = float(center) if np.isfinite(center) else None
            if r['source_center_row'] is not None:
                r['brightness'], r['brightness_error'] = _brightness(model, center)
            else:
                r['brightness'] = r['brightness_error'] = None
        best = choose_bright_groups(records, minimum_fraction, best_only)
        for r in records:
            if r['selected'] and extract_1d:
                r['extraction'] = extract_source_s2d(r['fits'], outdir/'extractions', threshold=threshold,
                    clip_nan=clip_nan, aperture_mode='psf', prism_smoothing_um=prism_smoothing_um,
                    center_hint=r['source_center_row'], mask_nod_artifacts=mask_nod_artifacts)
                initial = r['extraction']
                fallback_reasons = (
                    'PSF aperture requires a usable, non-boundary spatial-width fit',
                    'insufficient source or background rows',
                    'insufficient PSF coverage or background rows',
                    'no complete aperture columns with usable background')
                if initial['status'] == 'skipped' and initial.get('reason') in fallback_reasons:
                    warning = 'Fallback to fixed, possibly clipped aperture: ' + initial['reason']
                    morphology_reason = initial.get('source_morphology', {}).get('reason')
                    if morphology_reason:
                        warning += ': ' + morphology_reason
                    r['extraction'] = extract_source_s2d(r['fits'], outdir/'extractions',
                        threshold=threshold, clip_nan=clip_nan, aperture_mode='fixed',
                        prism_smoothing_um=prism_smoothing_um, center_hint=r['source_center_row'],
                        mask_nod_artifacts=mask_nod_artifacts, allow_partial_aperture=True,
                        allow_suboptimal_background=True, quality_warnings=[warning])
            elif r['selected']:
                r['extraction'] = dict(status='not_requested', reason='2D source preparation only')
            else:
                r['extraction'] = dict(status='skipped', reason=r.get('selection_reason', 'source not supported'))
            with fits.open(r['fits'], mode='update') as h:
                h[0].header['SRCUSE'] = r['selected']
                h[0].header['SRCOVR'] = r['coverage']
                h[0].header['SRCRA'] = float(reference[0]);h[0].header['SRCDEC'] = float(reference[1])
            products[r['group']-1].close()
        report = dict(source_id=source_id, reference_radec_deg=list(reference), best_group=best,
                      reference_origin='brightest trace, transverse slit center assumed' if automatic_reference else 'supplied source position',
                      settings=dict(position_tolerance_arcsec=position_tolerance,
                                    minimum_brightness_fraction=minimum_fraction, best_only=best_only,
                                    threshold=threshold, clip_nan=clip_nan, prism_smoothing_um=prism_smoothing_um,
                                    cal_artifact_detection=cal_artifact_detection,
                                    mask_nod_artifacts=mask_nod_artifacts,
                                    inter_exposure_rejection='targeted CAL v2; generic outlier step skipped'
                                        if cal_artifact_detection else 'none; original detector masks retained'),
                      input_sha256={str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in infiles}, groups=records)
        manifest.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    return report


def reference_from_review(path):
    """Use an existing human-selected source; the old spectral shape is not used."""
    from stdatamodels.jwst import datamodels
    d = json.loads(Path(path).read_text())
    center = (d.get('morphology') or {}).get('center_row')
    if center is None:
        center = float(d['metadata']['trace_center'])
    with datamodels.open(d['s2d']) as model:
        ra, dec, _ = model.meta.wcs(model.data.shape[1]//2, center)
    return float(ra), float(dec)


def extract_cal_assessment(assessment_dir, cal_dir, outdir, ranks=None, **settings):
    """Process existing selected sources where CALs are available; do not refit z.

    Original assessment selections, spectra and reviews are never rewritten.
    Missing CALs and failures are recorded in a separate batch summary.
    """
    assessment_dir, cal_dir, outdir = map(Path, (assessment_dir, cal_dir, outdir))
    summary = outdir/'cal_run_summary.json'
    if summary.exists():
        raise FileExistsError(summary)
    rows = json.loads((assessment_dir/'run_summary.json').read_text())
    inputs = {r['rank']: r for r in json.loads((assessment_dir/'assessment_inputs.json').read_text())}
    outdir.mkdir(parents=True, exist_ok=True)
    results = []
    for row in rows:
        rank = row['rank']
        if ranks is not None and rank not in ranks:
            continue
        entry = inputs[rank]
        stem = Path(entry['s2d']).stem.removesuffix('_s2d')
        cal = cal_dir/(stem+'_cal.fits')
        result = dict(rank=rank, cal=str(cal))
        if entry.get('visit_screening', {}).get('rejected'):
            result.update(status='skipped', reason='visit rejected by existing screening')
        elif not cal.exists():
            result.update(status='skipped', reason='CAL input unavailable')
        elif not row.get('png'):
            result.update(status='skipped', reason='no saved source reference; locate separately')
        else:
            try:
                options = dict(settings)
                options.setdefault('prism_smoothing_um', entry.get('prism_smoothing_um', .5))
                report = extract_source_cal(cal, outdir/stem, source_id=f'source_rank{rank}',
                    reference=reference_from_review(Path(row['png']).with_suffix('.json')), **options)
                successful = any(r['extraction']['status'] == 'ok' for r in report['groups'])
                result.update(status='ok' if successful else 'no_supported_extraction',
                              manifest=str(outdir/stem/f'source_rank{rank}_cal_extraction.json'))
            except Exception as exc:
                result.update(status='failed', reason=f'{type(exc).__name__}: {exc}')
        results.append(result)
        summary.write_text(json.dumps(results, indent=2)+'\n')
    return results
