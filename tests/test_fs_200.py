"""FS_200 pools only reviewed S200A1/S200A2 measurements."""
import json
from unittest.mock import patch

import numpy as np
import pytest
from astropy.io import fits

from test_fs_no1600 import fixture_inputs, values
from nirspec_ninja.subtract_background import pool_backgrounds as pools
from nirspec_ninja.subtract_background.fs_variants import prepare_fs_variants, subtraction_directory
from nirspec_ninja.subtract_background.fs_background import load_diagnostic_background, write_background_header
from nirspec_ninja.pipeline.epoch_background import background_directory, validate_backgrounds
from nirspec_ninja.pipeline.leggos import resolve_background_selection


def test_fs_200_filters_before_pooling_and_preserves_provenance(tmp_path):
    target, sky, wave, _ = fixture_inputs(tmp_path)
    plan_path = target / 'FS/background_groups.json'
    plan = json.loads(plan_path.read_text())
    plan['groups'][0]['pointings'][0]['exposure_ids'] = ['jw02555001001_02101_00001_nrs']
    plan_path.write_text(json.dumps(plan))
    def measurements(root, group, **kwargs):
        slits = [('S200A1', 1.), ('S200A2', 3.), ('S200B1', 100.),
                 ('S400A1', 200.), ('S1600A1', 300.)]
        if root.parent == sky:
            slits = [('S200A1', 9.), ('S200A2', 11.), ('S200B1', 1000.)]
        return [('p0', f'{root.parent.name}/p0/{slit}', wave, np.full_like(wave, v))
                for slit, v in slits], [pools.fingerprint(root / 'reviewed.txt')], []
    with patch.object(pools, 'fs_measurements', side_effect=measurements):
        roots = prepare_fs_variants(target)
    assert roots['comparison_FS_200'][0].parent.name == 'FS_200_scipointings'
    np.testing.assert_allclose(values(roots['comparison_FS_200'][0]), 2.)
    np.testing.assert_allclose(values(roots['FS_200'][0]), 6.)
    for key in ('comparison_FS_200', 'FS_200'):
        meta = json.loads((roots[key][0] / 'PRISM_CLEAR_smoothed_bkg.json').read_text())
        assert {label.rsplit('/', 1)[-1] for label in meta['measurements']} == {'S200A1', 'S200A2'}
        assert meta['allowed_slits'] == ['S200A1', 'S200A2']
        assert meta['source'] == 'FS_200'
        assert len(meta['members']) == (1 if key.startswith('comparison') else 2)
    row = dict(background_group='local', grating='PRISM', filter='CLEAR')
    directory = background_directory(target / 'FS', row, method='FS_200')
    assert directory == roots['FS_200'][0]
    validate_backgrounds([dict(row, epoch='2023-01-01',
        files=['jw02555001001_02101_00001_nrs1_cal.fits'])], target / 'FS', method='FS_200')
    estimate = load_diagnostic_background(directory, 'PRISM', 'CLEAR', wave)
    assert estimate['used'][0]['source'] == 'diagnostic_smoothed_FS_200'
    cube = tmp_path / 'corrected.fits'
    fits.PrimaryHDU().writeto(cube)
    write_background_header(cube, estimate['used'])
    assert fits.getheader(cube)['BGSOURCE'] == 'FS_200'


@pytest.mark.parametrize('allowed', [[], ['S200A1'], ['S200A2']])
def test_fs_200_missing_allowed_slits_never_falls_back(tmp_path, allowed):
    target, sky, wave, _ = fixture_inputs(tmp_path)
    def measurements(root, group, **kwargs):
        slits = allowed + ['S200B1', 'S400A1', 'S1600A1']
        return [('p0', f'{root.parent.name}/p0/{slit}', wave, np.ones_like(wave))
                for slit in slits], [], []
    with patch.object(pools, 'fs_measurements', side_effect=measurements):
        roots = prepare_fs_variants(target)
    row = dict(background_group='local', grating='PRISM', filter='CLEAR')
    if allowed:
        assert subtraction_directory(target / 'FS', row, method='FS_200') == roots['FS_200'][0]
        np.testing.assert_allclose(values(roots['FS_200'][0]), 1.)
    else:
        assert 'FS_200' not in roots and 'comparison_FS_200' not in roots
        with pytest.raises(ValueError, match='Expected one usable FS_200'):
            subtraction_directory(target / 'FS', row, method='FS_200')


def test_fs_200_selection_and_review_requirement(tmp_path):
    assert resolve_background_selection(True, False, 'FS_200') == (False, True)
    assert resolve_background_selection(False, False, 'FS_200') == (False, False)
    with pytest.raises(ValueError, match='FS_200 requires reviewed'):
        background_directory(tmp_path / 'FS', dict(epoch='2023-01-01', method='cube'), method='FS_200')


@pytest.mark.parametrize('with_cube,compare', [(False, True), (True, False), (True, True)])
def test_default_background_refresh_prepares_fs_200(tmp_path, with_cube, compare):
    from nirspec_ninja.pipeline.background_diagnostics import refresh_background_diagnostics
    target, sky, wave, measurements = fixture_inputs(tmp_path)
    if with_cube:
        (target / 'L3').mkdir()
        (target / 'L3/science_NOBG_s3d.fits').touch()
    with patch.object(pools, 'fs_measurements', side_effect=measurements), \
         patch('nirspec_ninja.pipeline.background_diagnostics.measure_target'), \
         patch.object(pools, 'pool_combined_backgrounds', return_value={}), \
         patch('nirspec_ninja.pipeline.background_diagnostics.optional_dedicated_directory', return_value=None), \
         patch('nirspec_ninja.pipeline.background_diagnostics.compare_methods', return_value=[]) as plot:
        refresh_background_diagnostics(target, compare=compare)
    from nirspec_ninja.subtract_background.fs_variants import load_variant_roots
    roots = load_variant_roots(target)
    assert 'FS_200' in roots and 'comparison_FS_200' in roots
    if with_cube and compare:
        assert plot.call_args.args[0]['FS_200'] == roots['comparison_FS_200']
    else:
        plot.assert_not_called()


@pytest.mark.parametrize('include_other_fs', [False, True])
def test_png_fs_methods_are_optional_but_all_metrics_remain(tmp_path, include_other_fs):
    import csv
    from matplotlib.figure import Figure
    from nirspec_ninja.subtract_background.compare_backgrounds import compare_methods, METHODS
    directories = {}
    wave = np.linspace(1., 5., 200)
    for i, method in enumerate(METHODS):
        directory = tmp_path / method
        directory.mkdir()
        directories[method] = directory
        for kind in ('median', 'smoothed'):
            values = 2. + .1 * wave + (.01 * np.sin(wave * 20 + i) if kind == 'median' else 0.)
            np.savetxt(directory / f'PRISM_CLEAR_{kind}_bkg.csv', np.column_stack((wave, values)),
                       delimiter=',', header='wavelength_um,median_bkg_MJy_sr', comments='')
        (directory / "PRISM_CLEAR_smoothed_bkg.json").write_text(json.dumps(dict(members=[dict(start_mjd=60000., end_mjd=60000.1)])))
    captured = {}
    savefig = Figure.savefig
    def capture(figure, *args, **kwargs):
        captured['labels'] = figure.axes[0].get_legend_handles_labels()[1]
        table = next(iter(figure.axes[3].tables))
        captured['columns'] = [cell.get_text().get_text() for (row, col), cell in table.get_celld().items() if row == 0]
        return savefig(figure, *args, **kwargs)
    with patch.object(Figure, 'savefig', capture):
        outputs = compare_methods(directories, tmp_path / 'plots', include_other_fs=include_other_fs)
    assert outputs[0].read_bytes().startswith(b'\x89PNG')
    expected = set(METHODS) if include_other_fs else {'FS_200', 'peripheral IFU', 'dedicated IFU pointing'}
    assert {label.split(' (')[0].rsplit(' ', 1)[0] for label in captured['labels']} == expected
    assert set(captured['columns']) == {'Statistic'} | expected
    with (tmp_path / 'plots/2023-02-25/PRISM_CLEAR_background_methods_noise_metrics.csv').open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 10
    assert {row['method_a'] for row in rows} | {row['method_b'] for row in rows} == set(METHODS)
