"""Combined backgrounds pool raw estimates by episode and retain input provenance."""
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
from astropy.io import fits

from nirspec_ninja.subtract_background.pool_backgrounds import (
    pool_combined_backgrounds, load_pooled_roots, write_pool, fs_measurements, subtraction_pool_directory,
)
from nirspec_ninja.subtract_background.fs_background import SlitPixels
from nirspec_ninja.subtract_background.compare_backgrounds import locate_method_directories


def setup_sources(tmp_path):
    target = tmp_path / 'SUNBURST'
    manifest = target / 'L3/combined_PRISM-CLEAR_inputs.json'
    manifest.parent.mkdir(parents=True)
    names = ['SUNBURST-POS1', 'SUNBURST-POS2', 'SUNBURST-POS3']
    manifest.write_text(json.dumps(dict(grating='PRISM', filter='CLEAR', sources=names)))
    wave = np.linspace(1., 5., 100)
    for i, (name, start) in enumerate(zip(names, [60000., 60000.5, 60010.])):
        root = tmp_path / name / 'FS'
        root.mkdir(parents=True)
        record = dict(id=f'p{i}', target='SUNBURST', grating='PRISM', filter='CLEAR',
                      start_mjd=start, end_mjd=start+.1, files=[], exposure_ids=[])
        group = dict(id=f'local{i}', target='SUNBURST', grating='PRISM', filter='CLEAR',
                     pointings=[record])
        (root / 'background_groups.json').write_text(json.dumps(dict(groups=[group])))
        for sampling in ('0p1', '0p05'):
            cube = tmp_path / name / 'L3' / f'Level3_{name}_NOBG_XY{sampling}_s3d.fits'
            cube.parent.mkdir(exist_ok=True)
            fits.PrimaryHDU(header=fits.Header(dict(EXPSTART=start, EXPEND=start+.1))).writeto(cube)
            out = tmp_path / name / 'backgrounds/peripheral_IFU' / cube.stem
            out.mkdir(parents=True)
            np.savetxt(out / 'PRISM_CLEAR_median_bkg.csv',
                       np.column_stack((wave, np.full_like(wave, i*4.+1))),
                       delimiter=',', header='wavelength_um,median_bkg_MJy_sr', comments='')
            (out / 'PRISM_CLEAR_smoothed_bkg.json').write_text(json.dumps(dict(input_cube=str(cube))))
    return target, wave


def test_pooling_episodes_measurement_weights_sampling_and_comparison_precedence(tmp_path):
    target, wave = setup_sources(tmp_path)

    def measurements(root, group, **kwargs):
        i = int(group['pointings'][0]['id'][1:])
        # Two slit measurements in POS1, one in POS2: equal slit weights give
        # median(1, 3, 9)=3, rather than median(group medians 2, 9)=5.5.
        values = [1., 3.] if i == 0 else [9. if i == 1 else 20.]
        return [(f'p{i}', f'{root.parent.name}/slit{j}', wave, np.full_like(wave, value))
                for j, value in enumerate(values)], [], []

    with patch('nirspec_ninja.subtract_background.pool_backgrounds.fs_measurements', side_effect=measurements):
        roots = pool_combined_backgrounds(target)
    assert len(roots['FS']) == 2  # ten-day gap remains separate
    assert len(roots['peripheral IFU']) == 4  # two samplings per episode
    raw = np.genfromtxt(roots['FS'][0] / 'PRISM_CLEAR_median_bkg.csv', delimiter=',', names=True)
    np.testing.assert_allclose(raw['median_bkg_MJy_sr'], 3.)
    raw = np.genfromtxt(roots['peripheral IFU'][0] / 'PRISM_CLEAR_median_bkg.csv', delimiter=',', names=True)
    np.testing.assert_allclose(raw['median_bkg_MJy_sr'], 3.)  # median of cube estimates 1,5
    assert load_pooled_roots(target) == roots
    located = locate_method_directories(target)
    assert located['FS'] == roots['FS']
    assert located['peripheral IFU'] == roots['peripheral IFU']
    path = tmp_path / 'SUNBURST-POS1/FS/background_groups.json'
    path.write_text(path.read_text() + '\n')
    assert load_pooled_roots(target) == roots  # Formatting is not a scientific dependency.
    changed = json.loads(path.read_text())
    changed['groups'][0]['pointings'][0]['end_mjd'] += .001
    path.write_text(json.dumps(changed))
    with pytest.raises(ValueError, match='Stale pooled backgrounds'):
        load_pooled_roots(target)


def test_pointing_builds_family_pool_once_and_ignores_unused_stale_local_index(tmp_path):
    owner, wave = setup_sources(tmp_path)
    pointing = tmp_path / 'SUNBURST-POS1'
    stale = pointing / 'backgrounds/pooling.json'
    stale.write_text(json.dumps(dict(status='building')))

    def measurements(root, group, **kwargs):
        pid = group['pointings'][0]['id']
        return [(pid, f'{root.parent.name}/S200A1', wave, np.ones_like(wave))], [], []

    with patch('nirspec_ninja.subtract_background.pool_backgrounds.fs_measurements', side_effect=measurements):
        roots = pool_combined_backgrounds(pointing)
    assert all(path.is_relative_to(owner) for paths in roots.values() for path in paths)
    selected = subtraction_pool_directory(pointing / 'FS', dict(
        background_group='local0', grating='PRISM', filter='CLEAR'))
    assert selected == roots['FS'][0]
    assert json.loads(stale.read_text()) == dict(status='building')


def test_pooling_never_bridges_unmeasured_gaps_in_raw_estimates(tmp_path):
    wave = np.linspace(1., 5., 101)
    values = np.ones_like(wave)
    values[40:60] = np.nan
    write_pool(tmp_path, ('PRISM', 'CLEAR'), [('one', wave, values), ('two', wave, values*3)],
               method='peripheral IFU', inputs=[], members=[], skipped=[], smoothing={})
    table = np.genfromtxt(tmp_path / 'PRISM_CLEAR_median_bkg.csv', delimiter=',', names=True)
    gap = (table['wavelength_um'] >= wave[40]) & (table['wavelength_um'] <= wave[59])
    assert np.isnan(table['median_bkg_MJy_sr'][gap]).all()
    np.testing.assert_allclose(table['median_bkg_MJy_sr'][~gap], 2.)


def test_cube_spanning_multiple_episodes_is_rejected_without_reusing_old_pools(tmp_path):
    target, wave = setup_sources(tmp_path)
    cube = next((tmp_path / 'SUNBURST-POS1/L3').glob('*XY0p1_s3d.fits'))
    with fits.open(cube, mode='update') as hdus:
        hdus[0].header['EXPEND'] = 60011.
    # Add the same source to the later episode: its cube is now ambiguous.
    plan_file = tmp_path / 'SUNBURST-POS1/FS/background_groups.json'
    plan = json.loads(plan_file.read_text())
    later = json.loads(json.dumps(plan['groups'][0]))
    later['id'] = 'later'
    later['pointings'][0].update(id='later', start_mjd=60010., end_mjd=60010.1)
    plan['groups'].append(later)
    plan_file.write_text(json.dumps(plan))
    with patch('nirspec_ninja.subtract_background.pool_backgrounds.fs_measurements', return_value=([], [], [])):
        with pytest.raises(ValueError, match='do not pool mixed epochs'):
            pool_combined_backgrounds(target)
    assert load_pooled_roots(target) == {}  # No incomplete index was published.


def test_fs_pooling_reuses_reviewed_whole_slit_and_trace_settings(tmp_path):
    root = tmp_path / 'Target/FS'
    s2d = root / 'pointings/p1/L3/slit_s2d.fits'
    s2d.parent.mkdir(parents=True)
    fits.PrimaryHDU(header=fits.Header(dict(GRATING='PRISM', FILTER='CLEAR'))).writeto(s2d)
    directory = tmp_path / 'Target/backgrounds/FS/g1'
    directory.mkdir(parents=True)
    selection = directory / 'FS_bkg_override.txt'
    contents = 'pointing_id S200A2 S400A1 S1600A1 S200A1\np1 -1 0 0 0\n'
    selection.write_text(contents)
    (directory / 'diagnostic_settings.json').write_text(json.dumps(dict(detect_traces=False)))
    wave = np.broadcast_to(np.linspace(.7, 5.3, 100), (40, 100)).copy()
    slit = SlitPixels('S200A2', np.full_like(wave, 7.), wave, np.full_like(wave, .01), None)
    group = dict(id='g1', grating='PRISM', filter='CLEAR', pointings=[dict(id='p1')])
    with patch('nirspec_ninja.subtract_background.pool_backgrounds.fs.read_slit_pixels',
               side_effect=lambda path: iter([slit])), \
         patch('nirspec_ninja.subtract_background.pool_backgrounds.diag.diagnostic_trace') as trace:
        spectra, inputs, skipped = fs_measurements(root, group)
    trace.assert_not_called()
    assert len(spectra) == 1 and not skipped
    np.testing.assert_allclose(spectra[0][3], 7.)
    assert selection.read_text() == contents
    assert str(selection.resolve()) in {item['path'] for item in inputs}


def test_pooled_spatial_pixel_counts_sum_cube_contributors(tmp_path):
    wave = np.linspace(1., 5., 100)
    values = np.ones_like(wave)
    write_pool(tmp_path, ('PRISM', 'CLEAR'), [('a', wave, values), ('b', wave, values*3)],
               method='peripheral IFU', inputs=[], members=[], skipped=[], smoothing={},
               pixel_estimates=[(wave, values, np.full(len(wave), 100)),
                                (wave, values*3, np.full(len(wave), 80))])
    table = np.genfromtxt(tmp_path / 'PRISM_CLEAR_spatial_pixel_counts.csv', delimiter=',', names=True)
    np.testing.assert_array_equal(table['n_spatial_pixels'], 180)


@pytest.mark.parametrize('science,sky_name', [('SUNBURST', 'SUNBURST1SKY'),
                                           ('J1241+2219', 'WAZ-SKY')])
def test_dedicated_sky_slits_join_matching_episode_only(tmp_path, science, sky_name):
    target, wave = setup_sources(tmp_path)
    if science != target.name:
        target = target.rename(tmp_path / science)
    sky = tmp_path / sky_name / 'FS'
    sky.mkdir(parents=True)
    record = dict(id='p0', grating='PRISM', filter='CLEAR', start_mjd=60000.8,
                  end_mjd=60000.9, files=[], exposure_ids=[])
    (sky / 'background_groups.json').write_text(json.dumps(dict(groups=[
        dict(id='sky', grating='PRISM', filter='CLEAR', pointings=[record])])))

    def measurements(root, group, **kwargs):
        sky_input = root == sky
        value = 9. if sky_input else 1.
        return [(r['id'], f'{root.parent.name}/{r["id"]}/S200A1', wave,
                 np.full_like(wave, value)) for r in group['pointings']], [], []

    with patch('nirspec_ninja.subtract_background.pool_backgrounds.fs_measurements',
               side_effect=measurements):
        roots = pool_combined_backgrounds(target)
    first, later = [json.loads((p / 'PRISM_CLEAR_smoothed_bkg.json').read_text())
                    for p in roots['FS']]
    assert len(first['measurements']) == 3  # two science slits plus sky
    assert len(later['measurements']) == 1
    assert first['members'][-1]['id'] == sky_name + '/p0'  # local IDs may collide
    assert len(roots['peripheral IFU']) == 4  # sky is not a peripheral cube input
    assert load_pooled_roots(target) == roots
    plan = sky / 'background_groups.json'
    plan.write_text(plan.read_text() + '\n')
    changed = json.loads(plan.read_text())
    changed['groups'][0]['pointings'][0]['end_mjd'] += .001
    plan.write_text(json.dumps(changed))
    with pytest.raises(ValueError, match='Stale pooled'):
        load_pooled_roots(target)


def test_existing_sky_without_fs_products_fails_explicitly(tmp_path):
    target, _ = setup_sources(tmp_path)
    (tmp_path / 'SUNBURST1SKY').mkdir()
    with patch('nirspec_ninja.subtract_background.pool_backgrounds.fs_measurements',
               return_value=([], [], [])):
        with pytest.raises(FileNotFoundError, match='run leggos_fs'):
            pool_combined_backgrounds(target)


def test_single_science_pointing_can_pool_sky_without_combined_manifest(tmp_path):
    target = tmp_path / 'J1241+2219'
    sky = tmp_path / 'WAZ-SKY'
    wave = np.linspace(1., 5., 100)
    for source in (target, sky):
        root = source / 'FS'
        root.mkdir(parents=True)
        record = dict(id='p0', grating='PRISM', filter='CLEAR', start_mjd=60000.,
                      end_mjd=60000.1, files=[], exposure_ids=[])
        (root / 'background_groups.json').write_text(json.dumps(dict(groups=[
            dict(id='local', grating='PRISM', filter='CLEAR', pointings=[record])])))

    def measurements(root, group, **kwargs):
        return [('p0', root.parent.name + '/p0/S200A1', wave,
                 np.full_like(wave, 1. if root.parent == target else 9.))], [], []

    with patch('nirspec_ninja.subtract_background.pool_backgrounds.fs_measurements',
               side_effect=measurements):
        roots = pool_combined_backgrounds(target)
    table = np.genfromtxt(roots['FS'][0] / 'PRISM_CLEAR_median_bkg.csv', delimiter=',', names=True)
    np.testing.assert_allclose(table['median_bkg_MJy_sr'], 5.)
    from nirspec_ninja.pipeline.epoch_background import background_directory, validate_backgrounds
    row = dict(background_group='local', grating='PRISM', filter='CLEAR', files=[])
    # The actual cube subtraction resolver must select the pooled curve, whose
    # value is 5, rather than the local science-only measurement of 1.
    assert background_directory(target / 'FS', row) == roots['FS'][0]
    validate_backgrounds([row], target / 'FS')
    from nirspec_ninja.subtract_background.fs_background import load_diagnostic_background
    estimate = load_diagnostic_background(background_directory(target / 'FS', row),
                                          'PRISM', 'CLEAR', wave)
    # Check through the loader used by both individual and combined cubes.
    np.testing.assert_allclose(estimate['brightness'], 5.)
    plan = sky / 'FS/background_groups.json'
    plan.write_text(plan.read_text() + '\n')
    changed = json.loads(plan.read_text())
    changed['groups'][0]['pointings'][0]['end_mjd'] += .001
    plan.write_text(json.dumps(changed))
    with pytest.raises(ValueError, match='Stale pooled'):
        background_directory(target / 'FS', row)
