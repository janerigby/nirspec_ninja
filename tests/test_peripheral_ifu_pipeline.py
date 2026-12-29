"""Peripheral IFU publication, three-method comparison and pipeline integration."""
import csv
import json
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pytest
from astropy.io import fits

from nirspec_ninja.subtract_background.compare_backgrounds import (
    compare_methods, locate_method_directories, method_spectra,
)
from nirspec_ninja.subtract_background.peripheral_ifu import measure_cube, NoPeripheralSkyError
from nirspec_ninja.pipeline.background_diagnostics import refresh_background_diagnostics
from nirspec_ninja.subtract_background.pool_plan import PoolPlan


def pair(root, noise=.01, start=1., end=2.):
    if 'L3' in root.parts:
        level3 = next(p for p in (root, *root.parents) if p.name == 'L3')
        level3.mkdir(parents=True, exist_ok=True)
        root = level3.parent/'backgrounds/dedicated_IFU'/level3.parent.name/root.relative_to(level3)
    root.mkdir(parents=True, exist_ok=True)
    if root.parent.name == 'peripheral_IFU':
        (root/'measurement.json').write_text(json.dumps(dict(status='ok', smoothed_csv='G235M_F170LP_smoothed_bkg.csv')))
    if root.parent.name == 'FS' and root.parent.parent.name == 'backgrounds':
        plan = root.parents[2]/'FS/background_groups.json'
        plan.parent.mkdir(parents=True, exist_ok=True)
        saved = json.loads(plan.read_text()) if plan.exists() else dict(groups=[])
        if not any(g['id'] == root.name for g in saved['groups']):
            saved['groups'].append(dict(id=root.name, grating='G235M', filter='F170LP', pointings=[]))
            plan.write_text(json.dumps(saved))
    wave=np.linspace(start,end,61)
    fit=1+wave*.2
    raw=fit+noise*np.sin(np.arange(len(wave))*2)
    for name,values in [('median',raw),('smoothed',fit)]:
        np.savetxt(root/f'G235M_F170LP_{name}_bkg.csv',np.column_stack((wave,values,np.zeros(len(wave)))),
                   delimiter=',',header='wavelength_um,median_bkg_MJy_sr,interpolated',comments='')

    (root/"G235M_F170LP_smoothed_bkg.json").write_text(json.dumps(dict(members=[dict(start_mjd=60000., end_mjd=60000.1)])))


def test_comparison_without_dedicated_and_then_all_three(tmp_path):
    target=tmp_path/'SGAS1050'
    fs=target/'backgrounds/FS/group1'; peripheral=target/'backgrounds/peripheral_IFU/cube'
    pair(fs,.03);pair(peripheral,.01,start=1.1)
    # Individual region estimates must not be mistaken for the pooled method.
    pair(peripheral/'regions/P1_candidate_1',99)
    pair(peripheral/'regions/All_candidates',99)
    roots=locate_method_directories(target)
    assert set(roots)=={'FS','peripheral IFU'}
    assert len(method_spectra('peripheral IFU',roots['peripheral IFU']))==1
    out=target/'background_comparison'
    paths=compare_methods(roots,out)
    assert len(paths)==1 and paths[0].is_file()
    metrics=out/'2023-02-25/G235M_F170LP_background_methods_noise_metrics.csv'
    with metrics.open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==1
    assert (rows[0]['method_a'],rows[0]['method_b'])==('FS','peripheral IFU')
    # Different coverage/grid gives an explicit common-range measurement.
    assert float(rows[0]['common_min_um'])==1.1
    sky=tmp_path/'SGAS1050-BACKGROUND/L3/cube_background'
    pair(sky,.02,start=1.15)
    roots=locate_method_directories(target)
    assert set(roots)=={'FS','peripheral IFU','dedicated IFU pointing'}
    compare_methods(roots,out)
    with metrics.open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==3
    assert {tuple((r['method_a'],r['method_b'])) for r in rows}=={
        ('FS','peripheral IFU'),('FS','dedicated IFU pointing'),('peripheral IFU','dedicated IFU pointing')}


def test_combined_sunburst_discovers_fs_from_recorded_source_positions(tmp_path):
    target = tmp_path / 'SUNBURST'
    manifest = target / 'L3/combined_G235M-F170LP_inputs.json'
    manifest.parent.mkdir(parents=True)
    manifest.write_text(json.dumps(dict(grating='G235M', filter='F170LP',
                                        sources=['SUNBURST-POS1', 'SUNBURST-POS2'])))
    first = tmp_path / 'SUNBURST-POS1/backgrounds/FS/group'
    second = tmp_path / 'SUNBURST-POS2/backgrounds/FS/group'
    pair(first); pair(second)
    pair(target / 'backgrounds/peripheral_IFU/cube')
    (tmp_path / 'SUNBURST1SKY/L3').mkdir(parents=True)
    pair(tmp_path / 'SUNBURST1SKY/backgrounds/dedicated_IFU/SUNBURST1SKY/cube')
    roots = locate_method_directories(target)
    assert set(roots) == {'FS', 'peripheral IFU', 'dedicated IFU pointing'}
    assert roots['FS'] == [first.parent, second.parent]
    out = target / 'backgrounds/comparisons'
    compare_methods(roots, out)
    with (out / '2023-02-25/G235M_F170LP_background_methods_noise_metrics.csv').open() as handle:
        rows = list(csv.DictReader(handle))
    assert {row['method_a'] for row in rows} | {row['method_b'] for row in rows} == set(roots)


def test_missing_partner_and_ambiguous_dedicated_fail(tmp_path):
    target=tmp_path/'T';pair(target/'backgrounds/FS/group');pair(target/'backgrounds/peripheral_IFU/cube')
    for name in ['T-BACKGROUND','T-SKY']:pair(tmp_path/name/'L3/cube')
    with pytest.raises(ValueError):locate_method_directories(target)
    roots=locate_method_directories(target,ifu_dir=tmp_path/'T-SKY/L3')
    (target/'backgrounds/peripheral_IFU/cube/G235M_F170LP_median_bkg.csv').unlink()
    with pytest.raises(ValueError,match='Missing raw/smoothed'):compare_methods(roots,tmp_path/'plots')


def test_pipeline_refresh_calls_measurement_then_comparison(tmp_path):
    target=tmp_path/'T';(target/'L3').mkdir(parents=True)
    (target/'L3/science_NOBG_s3d.fits').touch()
    pair(target/'backgrounds/FS/group');pair(target/'backgrounds/peripheral_IFU/cube')
    with patch('nirspec_ninja.subtract_background.pool_plan.make_pool_plan', return_value=PoolPlan(target.resolve(), {}, False)), \
         patch('nirspec_ninja.pipeline.background_diagnostics.measure_target') as measure, \
         patch('nirspec_ninja.pipeline.background_diagnostics.compare_methods',return_value=[]) as compare:
        refresh_background_diagnostics(target,medium_smoothing_fraction=.3)
    measure.assert_called_once_with(target.resolve(),cube_dir=target.resolve()/'L3',medium_smoothing_fraction=.3)
    assert set(compare.call_args.args[0])=={'FS','peripheral IFU'}
    assert compare.call_args.kwargs['medium_smoothing_fraction'] == .3


def test_real_publication_pools_pixels_and_caches(tmp_path):
    cube=tmp_path/'science_NOBG_s3d.fits'
    wave=np.linspace(2,3,101)
    rng=np.random.default_rng(31)
    data=(1+wave[:,None,None])+rng.normal(0,.01,(101,40,40))
    data[:,18:22,5:35]+=5
    primary=fits.PrimaryHDU();primary.header['GRATING']='G235M';primary.header['FILTER']='F170LP';primary.header['EXPSTART']=60000.;primary.header['EXPEND']=60000.01
    sci=fits.ImageHDU(data,name='SCI');sci.header['BUNIT']='MJy/sr'
    fits.HDUList([primary,sci,fits.ImageHDU(np.zeros(data.shape,np.uint32),name='DQ')]).writeto(cube)
    y,x=np.indices(data.shape[1:]);coords=np.stack((x*.1,y*.1),axis=-1)
    out=tmp_path/'backgrounds/peripheral_IFU/cube'
    with patch('nirspec_ninja.subtract_background.distant_sky.angular_coordinates',return_value=coords), \
         patch('nirspec_ninja.subtract_background.ifu_background.cube_wavelengths',return_value=wave):
        spectrum=measure_cube(cube,out,pixels=12)
    assert spectrum.parent==out
    assert json.loads(spectrum.with_suffix('.json').read_text())['method']=='peripheral IFU'
    included=np.load(out/'regions/All_candidates_inclusion_mask.npy')
    raw=np.genfromtxt(out/'G235M_F170LP_median_bkg.csv',delimiter=',',names=True)
    np.testing.assert_allclose(raw['median_bkg_MJy_sr'],np.median(data[:,included],axis=1))
    from nirspec_ninja.subtract_background.distant_sky import replot_candidates
    before = {path: (path.read_bytes(), path.stat().st_mtime_ns)
              for path in out.rglob('*') if path.is_file() and path.suffix != '.png'}
    with patch('nirspec_ninja.subtract_background.distant_sky.extract_background', side_effect=AssertionError('extraction forbidden')), \
         patch('nirspec_ninja.subtract_background.distant_sky.source_mask', side_effect=AssertionError('measurement forbidden')):
        assert replot_candidates(out / 'regions').is_file()
    assert before == {path: (path.read_bytes(), path.stat().st_mtime_ns) for path in before}
    with patch('nirspec_ninja.subtract_background.peripheral_ifu.analyze_cube') as analyze:
        assert measure_cube(cube,out,pixels=12)==spectrum
        analyze.assert_not_called()
    # Explicit refresh recomputes matching inputs and updates the reusable cache.
    from nirspec_ninja.subtract_background.distant_sky import analyze_cube
    with patch('nirspec_ninja.subtract_background.distant_sky.angular_coordinates',return_value=coords), \
         patch('nirspec_ninja.subtract_background.ifu_background.cube_wavelengths',return_value=wave), \
         patch('nirspec_ninja.subtract_background.peripheral_ifu.analyze_cube',wraps=analyze_cube) as analyze:
        assert measure_cube(cube,out,pixels=12,force=True)==spectrum
        analyze.assert_called_once()
    with patch('nirspec_ninja.subtract_background.peripheral_ifu.analyze_cube') as analyze:
        assert measure_cube(cube,out,pixels=12)==spectrum
        analyze.assert_not_called()
    # A failed changed-settings run must retire old canonical spectra.
    with patch('nirspec_ninja.subtract_background.peripheral_ifu.analyze_cube',side_effect=ValueError('No candidate regions: no source')):
        with pytest.raises(NoPeripheralSkyError):measure_cube(cube,out,pixels=13)
    assert not list(out.glob('*_bkg.csv'))
    assert method_spectra('peripheral IFU',out)=={}


@pytest.mark.parametrize("reuse_option", ["--reuse-saved-ifu-spectra", "--comparison-only"])
def test_batch_cli_all_science_targets_without_pid_filter(tmp_path, reuse_option):
    from nirspec_ninja.pipeline import background_diagnostics as cli
    for name in ['SGAS1050','ANOTHER_PID_TARGET','SGAS1050-BACKGROUND']:
        folder=tmp_path/name/'L3';folder.mkdir(parents=True)
        (folder/'science_NOBG_s3d.fits').touch()
    with patch.object(cli,'refresh_background_diagnostics',return_value=[]) as refresh:
        cli.main(['--output-root',str(tmp_path),'--dry-run'])
        refresh.assert_not_called()
        assert not (tmp_path/'background_methods_summary.json').exists()
        cli.main(['--output-root',str(tmp_path),reuse_option,'--peripheral-pixels','20'])
    assert refresh.call_count==2
    assert all(call.kwargs['measure'] is False for call in refresh.call_args_list)
    assert all(call.kwargs['pixels']==20 for call in refresh.call_args_list)
    summary=json.loads((tmp_path/'background_methods_summary.json').read_text())
    assert {row['target'] for row in summary}=={'SGAS1050','ANOTHER_PID_TARGET'}


def test_batch_error_lists_failures_after_attempting_all_targets(tmp_path):
    from nirspec_ninja.pipeline import background_diagnostics as cli
    for name in ('A', 'B', 'C'):
        folder = tmp_path / name / 'L3'
        folder.mkdir(parents=True)
        (folder / 'science_NOBG_s3d.fits').touch()
    with patch.object(cli, 'refresh_background_diagnostics', side_effect=[
            ValueError('invalid epoch'), [], FileNotFoundError('missing saved pool')]) as refresh:
        with pytest.raises(RuntimeError) as error:
            cli.main(['--output-root', str(tmp_path), '--reuse-saved-ifu-spectra'])
    assert refresh.call_count == 3
    assert 'A: ValueError: invalid epoch' in str(error.value)
    assert 'C: FileNotFoundError: missing saved pool' in str(error.value)
    assert str(tmp_path / 'background_methods_summary.json') in str(error.value)
    rows = json.loads((tmp_path / 'background_methods_summary.json').read_text())
    assert [row['status'] for row in rows] == ['failed', 'ok', 'failed']


def test_redo_all_refreshes_measurements_and_pools(tmp_path):
    from nirspec_ninja.pipeline import background_diagnostics as cli
    target = tmp_path / 'T'
    (target / 'L3').mkdir(parents=True)
    (target / 'L3/science_NOBG_s3d.fits').touch()
    with patch.object(cli, 'refresh_background_diagnostics', return_value=[]) as refresh:
        cli.main(['--output-root', str(tmp_path), '--redo-all'])
    assert refresh.call_args.kwargs['force_remeasure'] is True
    assert refresh.call_args.kwargs['measure'] is True
    assert refresh.call_args.kwargs['compare'] is True
    with patch('nirspec_ninja.subtract_background.fs_variants.prepare_fs_variants'), \
         patch.object(cli, 'measure_target') as measure, \
         patch('nirspec_ninja.subtract_background.pool_backgrounds.pool_combined_backgrounds', return_value={}) as pool:
        refresh_background_diagnostics(target, force_remeasure=True, compare=False)
    assert measure.call_args.kwargs['force'] is True
    assert pool.call_args.kwargs['force'] is True


def test_plots_only_preserves_fits_and_never_extracts_or_pools(tmp_path):
    from nirspec_ninja.pipeline import background_diagnostics as cli
    target = tmp_path / 'T'
    pair(target / 'backgrounds/FS/group', .03)
    pair(target / 'backgrounds/peripheral_IFU/cube', .01)
    roots = locate_method_directories(target)
    out = target / 'backgrounds/comparisons'
    plots = compare_methods(roots, out)
    diagnostic = target/'backgrounds/peripheral_IFU/cube/regions/saved_diagnostic.png'
    diagnostic.parent.mkdir(parents=True)
    diagnostic.write_bytes(plots[0].read_bytes())
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns)
              for p in target.rglob('*') if p.is_file() and p.suffix != '.png'}
    for plot in plots:
        plot.unlink()
    with patch('nirspec_ninja.subtract_background.compare_backgrounds.matched_comparison_fits', side_effect=AssertionError('refitting forbidden')), \
         patch('nirspec_ninja.subtract_background.distant_sky.replot_candidates', return_value=diagnostic), \
         patch('nirspec_ninja.subtract_background.compare_backgrounds.method_table', side_effect=AssertionError('remeasuring summary forbidden')), \
         patch('nirspec_ninja.subtract_background.fs_variants.prepare_fs_variants', side_effect=AssertionError('FS extraction forbidden')), \
         patch('nirspec_ninja.subtract_background.pool_backgrounds.pool_combined_backgrounds', side_effect=AssertionError('pooling forbidden')), \
         patch.object(cli, 'measure_target', side_effect=AssertionError('IFU extraction forbidden')):
        cli.main(['--output-root', str(tmp_path), '--plots-only'])
    assert all(plot.is_file() for plot in plots)
    assert before == {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in before}


def test_replot_missing_inputs_requires_explicit_refresh(tmp_path):
    from nirspec_ninja.subtract_background.distant_sky import replot_candidates
    with patch('nirspec_ninja.subtract_background.distant_sky.extract_background', side_effect=AssertionError('extraction forbidden')):
        with pytest.raises(FileNotFoundError, match='run --redo-all once'):
            replot_candidates(tmp_path)


def test_comparison_accepts_fs_groups_from_multiple_pointing_directories(tmp_path):
    pair(tmp_path/'P1/backgrounds/FS/group',.01);pair(tmp_path/'P2/backgrounds/FS/group',.02)
    pair(tmp_path/'backgrounds/peripheral_IFU/cube',.03)
    out=tmp_path/'plots'
    compare_methods({'FS':[tmp_path/'P1/backgrounds/FS',tmp_path/'P2/backgrounds/FS'],
                     'peripheral IFU':tmp_path/'backgrounds/peripheral_IFU'},out)
    with (out/'2023-02-25/G235M_F170LP_background_methods_noise_metrics.csv').open() as f:rows=list(csv.DictReader(f))
    assert len(rows)==2


def test_missing_dedicated_csv_is_measured_from_saved_cube_without_reduction(tmp_path):
    target=tmp_path/'T';(target/'L3').mkdir(parents=True)
    (target/'L3/science_NOBG_s3d.fits').touch()
    sky=tmp_path/'T-BACKGROUND/L3';sky.mkdir(parents=True)
    cube=sky/'sky_NOBG_s3d.fits'
    fits.PrimaryHDU(header=fits.Header(dict(GRATING='G235M',FILTER='F170LP',EXPSTART=60000.,EXPEND=60000.01))).writeto(cube)
    pair(target/'backgrounds/FS/group');pair(target/'backgrounds/peripheral_IFU/cube')
    def extract(path,**settings):
        from nirspec_ninja.subtract_background.paths import dedicated_output
        pair(dedicated_output(path))
        return {'spectrum_path':'dedicated.csv'}
    with patch('nirspec_ninja.subtract_background.pool_plan.make_pool_plan', return_value=PoolPlan(target.resolve(), {}, False)), \
         patch('nirspec_ninja.pipeline.background_diagnostics.measure_target'), \
         patch('nirspec_ninja.subtract_background.ifu_background.extract_background',side_effect=extract) as measured, \
         patch('nirspec_ninja.pipeline.background_diagnostics.compare_methods',return_value=[]) as compare:
        refresh_background_diagnostics(target)
        measured.assert_called_once_with(cube)
        assert set(compare.call_args.args[0])=={'FS','peripheral IFU','dedicated IFU pointing'}
        refresh_background_diagnostics(target)
        measured.assert_called_once() # Existing dedicated CSVs are reused.
        refresh_background_diagnostics(target, force_remeasure=True)
        assert measured.call_count == 2  # Explicit refresh replaces saved measurements.
