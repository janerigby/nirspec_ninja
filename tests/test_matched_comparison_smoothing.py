"""Comparisons share a physical smoothing scale despite differing raw coverage."""
import numpy as np
import pytest
from nirspec_ninja.subtract_background.compare_backgrounds import matched_comparison_fits
from nirspec_ninja.diagnostics import fs_gradients as diag


@pytest.mark.parametrize('grating,fraction', [('G235M', .2), ('G140H', .4), ('PRISM', .02)])
def test_common_span_shared_scale_native_grids_and_raw_gaps(tmp_path, grating, fraction):
    available, loaded = {}, {}
    for method, lo, hi, bins in [('FS', 1., 5., 501), ('dedicated IFU pointing', 2., 4., 401)]:
        path = tmp_path / method / f'{grating}_F170LP_median_bkg.csv'
        wave = np.linspace(lo, hi, bins)
        values = 1 + .01*wave + .02*np.sin(50*wave)
        gaps = (wave > 2.8) & (wave < 3.2)
        values[gaps] = 1e10  # Finite flagged gaps must not constrain a fit.
        loaded[path] = wave, values, gaps
        available[method] = [((grating, 'F170LP', path.parent), dict(median=path))]
    scale, intervals, fits, residuals = matched_comparison_fits(available, loaded, grating)
    assert scale == pytest.approx(2*fraction)
    assert len(intervals) == 2  # The interior gap does not shorten the outer span.
    for path, raw in loaded.items():
        wave, values, gaps = raw
        expected, flags = diag.smooth_background_spline(wave, np.where(gaps, np.nan, values), scale)
        np.testing.assert_array_equal(fits[path][0], wave)
        np.testing.assert_allclose(fits[path][1], expected, equal_nan=True)
        assert not residuals[path][2][gaps].any()
        assert np.all(values[gaps] == 1e10)  # Raw inputs were not modified.


def test_custom_fraction_and_disjoint_support(tmp_path):
    available, loaded = {}, {}
    for method, lo in [('FS', 1.), ('peripheral IFU', 2.)]:
        path = tmp_path / method
        wave = np.linspace(lo, lo+2, 100)
        loaded[path] = wave, np.ones(100), np.zeros(100, bool)
        available[method] = [(('G235M', 'F170LP', path), dict(median=path))]
    assert matched_comparison_fits(available, loaded, 'G235M', medium_smoothing_fraction=.3)[0] == pytest.approx(.3)
    path = tmp_path / 'peripheral IFU'
    wave, values, gaps = loaded[path]
    loaded[path] = wave+10, values, gaps
    assert matched_comparison_fits(available, loaded, 'G235M') is None
