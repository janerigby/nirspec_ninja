"""Equal method weights, gaps, and output products for the experimental blend."""
import json
from unittest.mock import patch

import numpy as np

from nirspec_ninja.subtract_background.experimental_combined import combine_raw, run


def test_equal_method_weights_and_missing_coverage():
    wave = np.arange(6.)
    _, raw, _, weights = combine_raw((wave, np.array([2., 2., np.nan, np.nan, 2., 2.])),
                                     (wave, np.array([np.nan, 6., 6., np.nan, 6., 6.])))
    np.testing.assert_allclose(raw, [2., 4., 6., np.nan, 4., 4.], equal_nan=True)
    np.testing.assert_allclose(weights[:, 1], [.5, .5])
    np.testing.assert_allclose(weights[:, 2], [0., 1.])
    np.testing.assert_allclose(weights[:, 3], [0., 0.])


def test_saved_raw_inputs_used_and_products_written(tmp_path):
    target = tmp_path / 'SUNBURST'
    fs = target / 'backgrounds/FS/pool'
    sky = tmp_path / 'sky'
    wave = np.linspace(1., 5., 100)
    for root, value in [(fs, 2.), (sky, 6.)]:
        root.mkdir(parents=True)
        for kind, level in [('median', value), ('smoothed', 100.)]:
            np.savetxt(root / f'PRISM_CLEAR_{kind}_bkg.csv',
                       np.column_stack((wave, np.full_like(wave, level))), delimiter=',',
                       header='wavelength_um,median_bkg_MJy_sr', comments='')
    with patch('nirspec_ninja.subtract_background.experimental_combined.load_pooled_roots', return_value={'FS': [fs]}):
        outputs = run(target, dedicated_dir=sky, smoothing_factors=[1., .5])
    assert len(outputs) == 2
    for directory in outputs:
        data = np.genfromtxt(directory / 'PRISM_CLEAR_median_bkg.csv', delimiter=',', names=True)
        np.testing.assert_allclose(data['median_bkg_MJy_sr'], 4.)
        assert (directory / 'PRISM_CLEAR_diagnostics.png').is_file()
        metadata = json.loads((directory / 'PRISM_CLEAR_smoothed_bkg.json').read_text())
        assert len(metadata['inputs']) == 2
    first, second = [json.loads((d / 'PRISM_CLEAR_smoothed_bkg.json').read_text()) for d in outputs]
    assert second['smoothing_um'] == first['smoothing_um'] / 2
