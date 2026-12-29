"""S1600 exclusion must precede pooling; comparison sky exclusion is independent."""
import csv
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest
from astropy.io import fits

from nirspec_ninja.subtract_background import pool_backgrounds as pools
from nirspec_ninja.subtract_background.fs_variants import (
    prepare_fs_variants, load_variant_roots, subtraction_directory,
)
from nirspec_ninja.subtract_background.compare_backgrounds import compare_methods, locate_method_directories
from nirspec_ninja.subtract_background.fs_background import load_diagnostic_background, write_background_header


def fixture_inputs(tmp_path):
    target, sky = tmp_path / 'SUNBURST-POS1', tmp_path / 'SUNBURST1SKY'
    wave = np.linspace(1., 5., 200)
    for source in [target, sky]:
        root = source / 'FS'
        root.mkdir(parents=True)
        record = dict(id='p0', target='SUNBURST', grating='PRISM', filter='CLEAR',
                      start_mjd=60000., end_mjd=60000.1, files=[], exposure_ids=[])
        group = dict(id='local', grating='PRISM', filter='CLEAR', pointings=[record])
        (root / 'background_groups.json').write_text(json.dumps(dict(groups=[group])))
        (root / 'reviewed.txt').write_text('Keep my reviewed slit choices unchanged\n')
    def measurements(root, group, **kwargs):
        values = [('S200A1', 1.), ('S400A1', 3.), ('S1600A1', 100.)] if root.parent == target else [('S200A1', 9.), ('S1600A1', 1000.)]
        return [('p0', f'{root.parent.name}/p0/{slit}', wave, np.full_like(wave, value)) for slit,value in values], [pools.fingerprint(root/'reviewed.txt')], []
    return target, sky, wave, measurements


def values(directory):
    return np.genfromtxt(directory / 'PRISM_CLEAR_median_bkg.csv', delimiter=',', names=True)['median_bkg_MJy_sr']


def test_wide_and_sky_exclusions_are_independent_and_production_FS_unchanged(tmp_path):
    target, sky, wave, measurements = fixture_inputs(tmp_path)
    original = target / 'backgrounds/FS/production.txt'
    original.parent.mkdir(parents=True);original.write_text('Existing FS product\n')
    with patch.object(pools, 'fs_measurements', side_effect=measurements):
        roots = prepare_fs_variants(target)
    assert roots['comparison_FS'][0].parent.name == 'FS_scipointings'
    assert roots['comparison_FS_no1600'][0].parent.name == 'FS_no1600_scipointings'
    np.testing.assert_allclose(values(roots['comparison_FS'][0]), 3.)
    np.testing.assert_allclose(values(roots['comparison_FS_no1600'][0]), 2.)
    np.testing.assert_allclose(values(roots['FS_no1600'][0]), 3.)
    assert original.read_text() == 'Existing FS product\n'
    for method, directories in roots.items():
        meta = json.loads((directories[0]/'PRISM_CLEAR_smoothed_bkg.json').read_text())
        if 'no1600' in method:
            assert not any(s.endswith('/S1600A1') for s in meta['measurements'])
        if method.startswith('comparison'):
            assert {m['source_directory'] for m in meta['members']} == {target.name}
        else:
            assert {m['source_directory'] for m in meta['members']} == {target.name, sky.name}
    assert load_variant_roots(target) == roots
    row = dict(background_group='local', grating='PRISM', filter='CLEAR')
    assert subtraction_directory(target/'FS', row) == roots['FS_no1600'][0]
    estimate = load_diagnostic_background(roots['FS_no1600'][0], 'PRISM', 'CLEAR', wave)
    assert estimate['used'][0]['source'] == 'diagnostic_smoothed_FS_no1600'
    cube = tmp_path/'corrected.fits';fits.PrimaryHDU().writeto(cube)
    write_background_header(cube, estimate['used'])
    assert fits.getheader(cube)['BGSOURCE'] == 'FS_no1600'
    (target/'FS/reviewed.txt').write_text('Changed selection\n')
    with pytest.raises(ValueError, match='Stale FS method variants'):
        load_variant_roots(target)


def test_five_method_png_metrics_and_science_only_discovery(tmp_path):
    target, sky, wave, measurements = fixture_inputs(tmp_path)
    with patch.object(pools, 'fs_measurements', side_effect=measurements):
        variants = prepare_fs_variants(target)
    for method,directory in [('peripheral IFU', target/'backgrounds/peripheral_IFU/cube'),
                             ('dedicated IFU pointing', sky/'backgrounds/dedicated_IFU'/sky.name/'cube')]:
        directory.mkdir(parents=True)
        if method == 'peripheral IFU':
            (directory/'measurement.json').write_text(json.dumps(dict(status='ok')))
        for kind in ['median','smoothed']:
            v=5.+.1*np.sin(wave*40) if kind=='median' else np.full_like(wave,5.)
            np.savetxt(directory/f'PRISM_CLEAR_{kind}_bkg.csv',np.column_stack([wave,v]),delimiter=',',header='wavelength_um,median_bkg_MJy_sr',comments='')
        (directory/'PRISM_CLEAR_smoothed_bkg.json').write_text(json.dumps(dict(members=[dict(start_mjd=60000., end_mjd=60000.1)])))
    (sky/'L3').mkdir()
    roots=locate_method_directories(target)
    assert roots['FS']==variants['comparison_FS']
    assert roots['FS_no1600']==variants['comparison_FS_no1600']
    outputs=compare_methods(roots,target/'backgrounds/comparisons')
    assert len(outputs)==1 and outputs[0].read_bytes().startswith(b'\x89PNG')
    with (target/'backgrounds/comparisons/2023-02-25/PRISM_CLEAR_background_methods_noise_metrics.csv').open() as h:
        rows=list(csv.DictReader(h))
    assert len(rows)==10  # all pairs of five methods, same CSV schema
    assert set(r['method_a'] for r in rows)|set(r['method_b'] for r in rows)=={'FS','FS_no1600','FS_200','peripheral IFU','dedicated IFU pointing'}
    assert 'robust_scatter_a_over_b' in rows[0]


def test_only_wide_slits_do_not_fall_back_to_FS_and_batch_dry_run_writes_nothing(tmp_path):
    target, sky, wave, _ = fixture_inputs(tmp_path)
    def wide_only(root, group, **kwargs):
        return [('p0',f'{root.parent.name}/p0/S1600A1',wave,np.ones_like(wave))],[],[]
    with patch.object(pools, 'fs_measurements', side_effect=wide_only):
        roots=prepare_fs_variants(target)
    assert set(roots)=={'comparison_FS'}
    with pytest.raises(ValueError,match='Expected one usable FS_no1600'):
        subtraction_directory(target/'FS',dict(background_group='local',grating='PRISM',filter='CLEAR'))
    from nirspec_ninja.pipeline.regenerate_background_comparisons import main
    before=set(tmp_path.rglob('*'))
    main(['--output-root',str(tmp_path),'--dry-run'])
    assert set(tmp_path.rglob('*'))==before


def test_pipeline_selects_new_background_without_enabling_expected_subtraction(tmp_path):
    from nirspec_ninja.pipeline.leggos import resolve_background_selection
    assert resolve_background_selection(True, False, 'FS_no1600') == (False, True)
    assert resolve_background_selection(False, False, 'FS_no1600') == (False, False)
    target, sky, wave, measurements = fixture_inputs(tmp_path)
    plan_path = target/'FS/background_groups.json'
    plan = json.loads(plan_path.read_text())
    plan['groups'][0]['pointings'][0]['exposure_ids'] = ['jw02555001001_02101_00001_nrs']
    plan_path.write_text(json.dumps(plan))
    with patch.object(pools, 'fs_measurements', side_effect=measurements):
        roots = prepare_fs_variants(target)
    from nirspec_ninja.pipeline.epoch_background import background_directory, validate_backgrounds
    row = dict(background_group='local', grating='PRISM', filter='CLEAR', epoch='2023-01-01',
               files=['jw02555001001_02101_00001_nrs1_cal.fits'])
    assert background_directory(target/'FS', row, method='FS_no1600') == roots['FS_no1600'][0]
    # Validation accepts only the prepared S1600-free subtraction spectrum.
    validate_backgrounds([row], target/'FS', method='FS_no1600')
