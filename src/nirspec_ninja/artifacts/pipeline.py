"""Score cleaned detector images and carry input-exposure statistics to spectra."""
import json
import warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
from .features import features_arrays
from .masked_glow import measure

SCORES = ('glow_score', 'column_score')
SUMMARY = tuple(f'{key}_{stat}' for key in SCORES for stat in ('med', 'max'))
FITS_SUMMARY = {
    'column_score_max': ('colamax', 'Max column artifact score'),
    'glow_score_max': ('gloamax', 'Max glow artifact score'),
    'column_score_med': ('colamed', 'Median column artifact score'),
    'glow_score_med': ('gloamed', 'Median glow artifact score'),
}


def read_score_metadata(header, combined=False):
    combined = combined or any(short in header or key in header
                              for key, (short, _) in FITS_SUMMARY.items())
    if combined:
        return {key: header.get(short, header.get(key, np.nan))
                for key, (short, _) in FITS_SUMMARY.items()}
    return {key: header.get(key, np.nan) for key in SCORES}


def annotate(path, record, keys=SCORES):
    """Write standard Stage 3 keywords with definitions in FITS comments."""
    with fits.open(path, mode='update', memmap=False) as hdus:
        for key in keys:
            short, comment = FITS_SUMMARY.get(key, (key, key.replace('_', ' ')))
            for old in {key, short}:
                if old in hdus[0].header:
                    del hdus[0].header[old]
            value = record.get(key)
            if value is not None and np.isfinite(value):
                keyword = short if key in FITS_SUMMARY else 'HIERARCH ' + key
                hdus[0].header[keyword] = (float(value), comment)
        hdus.flush()


def score_cleaned(data, dq, header, path, mask_path, save_png=True):
    """Score arrays without rereading RATE; unavailable scores remain null."""
    path = Path(path)
    record = dict(version='0.3', file=str(path.resolve()), status='unsupported',
                  glow_score=None, column_score=None)
    template = header.get('TEMPLATE', '')
    mode = 'IFU' if 'IFU' in template else 'MSA' if 'MultiObject' in template else None
    if mode and header.get('GRATING') == 'PRISM' and header.get('DETECTOR') == 'NRS1' and data.shape == (2048, 2048):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                _, noise, columns, _ = features_arrays(data, dq, mode)
            if not np.isfinite(noise) or noise <= 0 or not np.all(np.isfinite(columns)):
                raise ValueError('Cannot estimate finite artifact scores')
            record.update(mode=mode, noise_scale=noise, column_score=float(columns.max()),
                          clean_flicker_noise='COMPLETE', status='ok', glow_status='missing_mask')
            glow = np.zeros((256, 256)); illumination = None
            try:
                glow, info, illumination = measure(path, Path(mask_path).parent, noise,
                                                    image=(data, dq, header))
                record.update(info, glow_score=float(glow.max()))
            except FileNotFoundError as error:
                record['error'] = str(error)
            if save_png:
                from .detect import diagnostic
                png = path.with_name(path.stem + '_artifacts.png')
                # Plotting failure must not discard valid measurements.
                try:
                    diagnostic(path, png, columns, glow, noise, record, 5,
                               illumination=illumination, data=data)
                    record['diagnostic'] = str(png)
                except Exception as error:
                    record['plot_error'] = str(error)
                    warnings.warn(f'Artifact PNG failed for {path}: {error}')
        except Exception as error:
            record.update(status='error', error=str(error), glow_score=None)
            warnings.warn(f'Artifact scoring failed for {path}: {error}')
    sidecar = path.with_suffix('.artifacts.json')
    temporary = sidecar.with_suffix('.tmp')
    temporary.write_text(json.dumps(record, indent=2, allow_nan=False))
    temporary.replace(sidecar)
    return record


def summarize(records):
    """Median/max of available input scores; track missing coverage separately."""
    result = {}
    for key in SCORES:
        values = [r[key] for r in records if r.get(key) is not None and np.isfinite(r[key])]
        result[key + '_med'] = float(np.median(values)) if values else None
        result[key + '_max'] = float(np.max(values)) if values else None
        result[key + '_count'] = len(values)
    result['input_count'] = len(records)
    return result


def propagate_stage3(asn_file, output_dir):
    """Summarize actual association science members by output detector/filter/grating.

    Scores describe full detector exposures, so all slits on a contributing
    detector share the same exposure statistics.
    """
    asn_file = Path(asn_file)
    association = json.loads(asn_file.read_text())
    for product in association['products']:
        inputs = []
        for member in product['members']:
            if member['exptype'].lower() != 'science':
                continue
            path = Path(member['expname'])
            if not path.is_absolute():
                path = asn_file.parent / path
            header = fits.getheader(path)
            inputs.append((header, {key: header.get(key) for key in SCORES}))
        for suffix in ('cal', 's2d'):
            for path in Path(output_dir).glob(product['name'] + '*_' + suffix + '.fits'):
                header = fits.getheader(path)
                records = [record for source, record in inputs
                           if all(source.get(k) == header.get(k) for k in ('DETECTOR', 'FILTER', 'GRATING'))]
                if not records:
                    raise ValueError(f'No matching association inputs for {path}')
                summary = summarize(records)
                annotate(path, summary, SUMMARY)
                path.with_suffix('.artifacts.json').write_text(json.dumps(summary, indent=2))


def backfill_cleaned(path, save_png=True):
    """Score an existing cleaned RATE without running calibration again."""
    path = Path(path)
    if not path.name.endswith('_rate_after_cleaning.fits'):
        raise ValueError('Backfill requires *_rate_after_cleaning.fits')
    with fits.open(path, memmap=False) as hdus:
        header = hdus[0].header
        if header.get('S_CLNFNS') != 'COMPLETE' and header.get('S_NSCLEN') != 'COMPLETE':
            raise ValueError('Backfill requires completed 1/f cleaning')
        stem = path.name.removesuffix('_rate_after_cleaning.fits')
        record = score_cleaned(hdus['SCI'].data, hdus['DQ'].data, header, path,
                               path.parent / 'custom_masks' / (stem + '_mask.fits'), save_png)
    annotate(path, record)
    return record
