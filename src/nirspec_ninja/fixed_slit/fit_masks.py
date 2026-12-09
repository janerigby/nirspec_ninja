"""EXPERIMENTAL: Observed-frame sky-contaminated intervals excluded from PRISM fits."""
import numpy as np

FIT_EXCLUSIONS_UM = ((1.03, 1.14, 'sky He I 1.0833'), (3.15, 3.45, 'sky PAH 3.3'))


def fit_wavelength_mask(wavelength_um, edges=None, exclusions=FIT_EXCLUSIONS_UM):
    """Keep finite wavelengths outside closed intervals; exclude overlapping bins."""
    wave = np.asarray(wavelength_um, dtype=float)
    keep = np.isfinite(wave)
    for lo, hi, _ in exclusions:
        if edges is None:
            keep &= (wave < lo) | (wave > hi)
        else:
            bounds = np.asarray(edges)
            keep &= (bounds[:, 1] < lo) | (bounds[:, 0] > hi)
    return keep


def load_source_fit_masks(path):
    """Load optional observed-frame exclusions saved beside a source review."""
    import json
    from pathlib import Path
    path = Path(path)
    if not path.exists():
        return ()
    intervals = json.loads(path.read_text())['exclusions_um']
    for interval in intervals:
        if (len(interval) != 3 or not isinstance(interval[2], str)
                or not np.isfinite(interval[0]) or not np.isfinite(interval[1])
                or not 0 < interval[0] < interval[1]):
            raise ValueError(f'Invalid source fit interval in {path}: {interval}')
    return tuple(tuple(interval) for interval in intervals)
