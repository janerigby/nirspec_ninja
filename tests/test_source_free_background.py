"""Science IFU masking: continuum, localized emission, coverage and products."""
import json
from pathlib import Path
import tempfile
from unittest.mock import patch

import numpy as np
import pytest
from astropy.io import fits

from nirspec_ninja.subtract_background.source_free_background import (
    source_mask, extract_source_free_background,
)


def test_continuum_and_band_source_with_padding():
    rng = np.random.default_rng(42)
    data = rng.normal(0, .1, (128, 30, 30))
    data += np.linspace(1, 10, 128)[:, None, None]
    data[:, 10, 10] += 5
    data[:8, 20, 20] += 10
    mask, _, _, coverage = source_mask(data, np.zeros(data.shape, np.uint32))
    assert mask[8:13, 8:13].all()
    assert mask[18:23, 18:23].all()
    assert not coverage[:2].any()
    assert mask[coverage > 0].mean() < .4


def test_coverage_does_not_create_sources():
    data = np.broadcast_to(np.arange(32.)[:, None, None], (32, 20, 20)).copy()
    weight = np.ones(data.shape)
    weight[:16, :, :7] = 0
    mask, white, _, _ = source_mask(data, np.zeros(data.shape, np.uint32), weight)
    assert not mask.any()
    np.testing.assert_allclose(white[np.isfinite(white)], 0)


def test_invalid_configuration():
    data = np.ones((10, 10, 10))
    for kwargs in ({'threshold': 0}, {'bands': 0}, {'padding': -1}):
        with pytest.raises(ValueError):
            source_mask(data, np.zeros(data.shape, np.uint32), **kwargs)


def test_products_preserve_input_and_record_science_method():
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        cube = root / 'science_NOBG_s3d.fits'
        wave = np.linspace(2, 3, 101)
        data = np.broadcast_to((1 + wave)[:, None, None], (101, 20, 20)).copy()
        data[:, 10, 10] += 100
        primary = fits.PrimaryHDU()
        primary.header['GRATING'] = 'G235M'
        primary.header['FILTER'] = 'F170LP'
        primary.header['EXPSTART'] = 60000.
        primary.header['EXPEND'] = 60000.01
        sci = fits.ImageHDU(data, name='SCI')
        sci.header['BUNIT'] = 'MJy/sr'
        fits.HDUList([primary, sci, fits.ImageHDU(np.zeros(data.shape, np.uint32), name='DQ')]).writeto(cube)
        original = cube.read_bytes()
        with patch('nirspec_ninja.subtract_background.ifu_background.cube_wavelengths', return_value=wave):
            result = extract_source_free_background(cube)
        np.testing.assert_allclose(result['median'], 1 + wave)
        assert result['source_mask'][10, 10]
        assert Path(result['diagnostic_path']).exists()
        meta = json.loads(Path(result['spectrum_path']).with_suffix('.json').read_text())
        assert meta['source'] == 'source_free_IFU'
        assert meta['source_masking']['review_required']
        assert cube.read_bytes() == original
        with patch('nirspec_ninja.subtract_background.ifu_background.cube_wavelengths', return_value=wave):
            with pytest.raises(ValueError, match='Insufficient sky'):
                extract_source_free_background(cube, spatial_mask=np.zeros((20, 20), bool))


def test_two_strongest_lines_mask_emission_invisible_in_white_light():
    from nirspec_ninja.subtract_background.source_free_background import emission_line_image
    rng = np.random.default_rng(23)
    data = rng.normal(0, .03, (256, 30, 30))
    channels = np.arange(256)
    for center, amplitude in [(50, 10), (130, 7), (205, 2)]:
        profile = amplitude * np.exp(-.5 * ((channels - center) / 1.2)**2)
        data[:, 8:16, 8:16] += profile[:, None, None]
    dq = np.zeros(data.shape, np.uint32)
    mask, white, _, _, lines = source_mask(data, dq, padding=0, return_details=True)
    np.testing.assert_allclose(sorted(lines['peaks']), [50, 130], atol=1)
    assert np.median(lines['image'][8:16, 8:16]) > 1
    assert np.median(np.abs(white[8:16, 8:16])) < .02
    assert mask[8:16, 8:16].all()
    assert mask[2:6, 20:26].mean() < .2


def test_line_finder_no_lines_or_spectral_gap():
    from nirspec_ninja.subtract_background.source_free_background import emission_line_image
    data = np.zeros((100, 12, 12))
    assert not emission_line_image(data)['peaks']
    data[40] = np.nan
    data[39, 2:10, 2:10] = 100
    assert not emission_line_image(data)['peaks']
