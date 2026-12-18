"""Three-method chart summaries use common coverage and geometric exposure."""
from pathlib import Path
import numpy as np

from nirspec_ninja.subtract_background.compare_backgrounds import (
    METHODS, TABLE_METHODS, method_table, shared_noise_intervals, spatial_pixel_summary,
)
from nirspec_ninja.diagnostics import fs_gradients as diag
from nirspec_ninja.subtract_background.fs_background import SlitPixels


def test_table_three_method_columns_common_support_and_spatial_counts(tmp_path):
    available, residuals = {}, {}
    for i, method in enumerate(('FS', 'peripheral IFU', 'dedicated IFU pointing')):
        directory = tmp_path / str(i)
        directory.mkdir()
        path = directory / 'PRISM_CLEAR_median_bkg.csv'
        wave = np.arange(i+1., i+5.)
        values = np.where(wave == 3., .1, np.where(wave == 4., -.1, 999.))
        pair = dict(median=path)
        residuals[path] = (wave, values, np.ones(len(wave), bool))
        available[method] = [(('PRISM', 'CLEAR', directory), pair)]
        # Spectral bins = 4, deliberately different from spatial contributors.
        counts = np.full(len(wave), [400, 100, 900][i])
        np.savetxt(directory / 'PRISM_CLEAR_spatial_pixel_counts.csv',
                   np.column_stack((wave, counts)), delimiter=',',
                   header='wavelength_um,n_spatial_pixels', comments='')
    cells, intervals = method_table(available, residuals)
    assert intervals == [(3., 4.)]
    assert cells[0] == ['Accepted sky area (arcsec²)'] + ['not recorded', '—', '—', 'not recorded', 'not recorded']
    assert cells[1] == ['Sky area × integration time (arcsec² s)'] + ['not recorded', '—', '—', 'not recorded', 'not recorded']
    assert cells[2][1:] == ['0.148', '—', '—', '0.148', '0.148']  # Scatter excludes outside-common 999 values
    assert cells[3] == ['Robust residual scatter ratio', '1', '—', '—', '1', '1']
    assert not any('RMS' in row[0] or 'Adjacent' in row[0] for row in cells)
    assert all(len(row) == 6 for row in cells)


def test_common_support_excludes_gaps_in_third_method():
    wave = np.arange(6.)
    all_valid = np.ones(6, bool)
    third = all_valid.copy(); third[2:4] = False
    intervals = shared_noise_intervals([(wave, wave, all_valid), (wave, wave, all_valid),
                                       (wave, wave, third)])
    assert intervals == [(0., 1.5), (3.5, 5.)]


def test_scatter_ratios_use_smallest_method_and_handle_zero_reference(tmp_path):
    available, residuals = {}, {}
    wave = np.arange(5.)
    for method, factor in zip(('FS', 'peripheral IFU', 'dedicated IFU pointing'), [2., 1., 1.2]):
        path = tmp_path / method / 'PRISM_CLEAR_median_bkg.csv'
        available[method] = [(('PRISM', 'CLEAR', path.parent), dict(median=path))]
        residuals[path] = (wave, factor * np.array([-2., -1., 0., 1., 2.]), np.ones(5, bool))
    cells, _ = method_table(available, residuals)
    assert cells[3][1:] == ['2', '—', '—', '1.2', '1']
    path = available[METHODS[1]][0][1]['median']
    residuals[path] = (wave, np.zeros(5), np.ones(5, bool))
    cells, _ = method_table(available, residuals)
    assert cells[3][1:] == ['—', '—', '—', '—', '—']


def test_spatial_pixel_summary_reports_median_over_common_coverage_and_unknowns(tmp_path):
    path = tmp_path / 'PRISM_CLEAR_median_bkg.csv'
    wave = np.arange(4.)
    spectrum = (wave, wave, np.ones(4, bool))
    assert spatial_pixel_summary('FS', dict(median=path), spectrum, [(0., 3.)]) == 'not recorded'
    np.savetxt(tmp_path / 'PRISM_CLEAR_spatial_stats.csv',
               np.column_stack((wave, [80, 90, 100, 100])), delimiter=',',
               header='wavelength_um,n_spaxels', comments='')
    assert spatial_pixel_summary('peripheral IFU', dict(median=path), spectrum, [(1., 3.)]) == '100'
    assert spatial_pixel_summary('peripheral IFU', dict(median=path), spectrum, [(0., 1.)]) == '85'
    # An invalid wavelength bin must not influence the spatial-count summary.
    masked = (wave, wave, np.array([True, False, True, True]))
    assert spatial_pixel_summary('peripheral IFU', dict(median=path), masked, [(0., 3.)]) == '100'
    np.savetxt(tmp_path / 'PRISM_CLEAR_spatial_stats.csv',
               np.column_stack((wave, [44, 45, 298, 298])), delimiter=',',
               header='wavelength_um,n_spaxels', comments='')
    assert spatial_pixel_summary('peripheral IFU', dict(median=path), spectrum, [(0., 1.)]) == '45'


def test_fs_spatial_counts_exclude_masked_source_rows():
    wave = np.broadcast_to(np.linspace(.7, 5.3, 100), (40, 100)).copy()
    slit = SlitPixels('S200A2', np.ones_like(wave), wave, np.full_like(wave, .01), None)
    _, excluded = diag.bg.spatial_pixel_mask(slit)
    usable = np.flatnonzero(~excluded)
    mask = np.zeros(40, bool); mask[usable[:3]] = True
    before = diag.spatial_pixel_counts(slit, wave[0])
    after = diag.spatial_pixel_counts(slit, wave[0], mask)
    np.testing.assert_array_equal(before - after, 3)
