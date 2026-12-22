"""Physical exposure accounting for heterogeneous contributors and coverage."""
import json
import numpy as np
from astropy.io import fits
from nirspec_ninja.subtract_background.sky_exposure import sky_exposure_arrays, sky_exposure_summary


def make_ifu(root, counts, pixel_area, seconds):
    root.mkdir()
    wave = np.arange(1., 5.)
    cube = root / 'cube.fits'
    primary = fits.PrimaryHDU()
    primary.header['EFFEXPTM'] = seconds
    primary.header['EXPSTART'] = 60000.
    primary.header['EXPEND'] = 60000.1
    sci = fits.ImageHDU(name='SCI')
    sci.header['PIXAR_A2'] = pixel_area
    fits.HDUList([primary, sci]).writeto(cube)
    stem = root / 'G235M_F170LP'
    path = root / 'G235M_F170LP_median_bkg.csv'
    np.savetxt(path, np.column_stack((wave, np.ones(4))), delimiter=',',
               header='wavelength_um,median_bkg_MJy_sr', comments='')
    np.savetxt(str(stem)+'_spatial_stats.csv', np.column_stack((wave, counts)),
               delimiter=',', header='wavelength_um,n_spaxels', comments='')
    (root / 'G235M_F170LP_smoothed_bkg.json').write_text(json.dumps(dict(input_cube=str(cube))))
    return path, wave


def test_ifu_scale_time_and_common_mask(tmp_path):
    path, wave = make_ifu(tmp_path/'ifu', [100, 200, 300, 9999], .01, 1000)
    spectrum = wave, wave, np.array([True, True, True, False])
    assert sky_exposure_summary('dedicated IFU pointing', dict(median=path), spectrum, [(2., 4.)]) == ['2.5', '2.5e+03']
    assert sky_exposure_summary('FS', dict(median=path), spectrum, []) == ['—', '—']


def test_pool_sums_area_times_each_inputs_time_not_total_area_times_total_time(tmp_path):
    a, wave = make_ifu(tmp_path/'a', [100]*4, .01, 1000)
    b, _ = make_ifu(tmp_path/'b', [50]*4, .04, 2000)
    pooled = tmp_path/'G235M_F170LP_median_bkg.csv'
    (tmp_path/'G235M_F170LP_smoothed_bkg.json').write_text(json.dumps(dict(
        pooled=True, inputs=[dict(path=str(a)), dict(path=str(b)), dict(path=str(a))])))
    area, area_time = sky_exposure_arrays('peripheral IFU', pooled, wave)
    np.testing.assert_allclose(area, 3)
    np.testing.assert_allclose(area_time, 5000)


def test_comparison_plot_with_physical_exposure_table(tmp_path):
    from nirspec_ninja.subtract_background.compare_backgrounds import compare_methods
    a, wave = make_ifu(tmp_path/'a', [100]*4, .01, 1000)
    b, _ = make_ifu(tmp_path/'b', [50]*4, .04, 2000)
    for path in [a, b]:
        np.savetxt(path.with_name('G235M_F170LP_smoothed_bkg.csv'),
                   np.column_stack((wave, np.full(4, .9))), delimiter=',',
                   header='wavelength_um,median_bkg_MJy_sr', comments='')
    originals = {p: p.read_bytes() for directory in [a.parent, b.parent] for p in directory.iterdir()}
    outputs = compare_methods({'peripheral IFU': a.parent, 'dedicated IFU pointing': b.parent}, tmp_path/'plots')
    assert len(outputs) == 1
    assert outputs[0].read_bytes()[:8] == b'\x89PNG\r\n\x1a\n'
    assert all(p.read_bytes() == data for p, data in originals.items())
    fits = list((tmp_path/'plots/2023-02-25/matched_smoothing').rglob('*_smoothed_bkg.json'))
    assert len(fits) == 2
    assert all(np.isclose(json.loads(p.read_text())['smoothing_um'], .6) for p in fits)
    import csv
    with (tmp_path/'plots/2023-02-25/G235M_F170LP_background_methods_noise_metrics.csv').open() as handle:
        row = next(csv.DictReader(handle))
    assert 'matched_smoothing' in row['smoothed_csv_a']
    assert 'matched_smoothing' in row['smoothed_csv_b']


def test_fs_width_mask_and_source_time(tmp_path, monkeypatch):
    from nirspec_ninja.subtract_background import pool_backgrounds, sky_exposure
    root = tmp_path/'FS'/'backgrounds'/'group'
    root.mkdir(parents=True)
    (root/'members.json').write_text(json.dumps(dict(grating='G235M', filter='F170LP')))
    wave = np.arange(1., 5.)
    files = []
    for name, seconds in [('S200A1', 1000), ('S1600A1', 2000)]:
        p = tmp_path/'FS'/'pointings'/'p1'/'L3'/f'{name}_s2d.fits'
        p.parent.mkdir(parents=True, exist_ok=True)
        hdu = fits.PrimaryHDU()
        hdu.header['SLTNAME'] = name
        hdu.header['EFFEXPTM'] = seconds
        hdu.writeto(p)
        files.append(dict(path=str(p)))
    class Slit:
        def __init__(self, name):
            self.name = name
    def measurements(*args, pixel_sources, **kwargs):
        pixel_sources.update({'target/p1/S200A1': (Slit('S200A1'), None),
                              'target/p1/S1600A1': (Slit('S1600A1'), 'masked')})
        return [], files, []
    monkeypatch.setattr(pool_backgrounds, 'fs_measurements', measurements)
    monkeypatch.setattr(sky_exposure, '_slit_geometry', lambda p: {'S200A1': .02, 'S1600A1': .16})
    from nirspec_ninja.diagnostics import fs_gradients
    monkeypatch.setattr(fs_gradients, 'spatial_pixel_counts',
                        lambda slit, wave, extra_excluded_rows: np.full(4, 5 if extra_excluded_rows else 20))
    area, area_time = sky_exposure_arrays('FS', root/'G235M_F170LP_median_bkg.csv', wave)
    np.testing.assert_allclose(area, 1.2)  # 20*.02 + 5*.16
    np.testing.assert_allclose(area_time, 2000)  # .4*1000 + .8*2000
