# Script to reduce LEGGOS JWST NIRSpec IFU data.
# This was a script by Brian Welch, running v1.20 of the pipeline.
# Jane Rigby upgraded to run v2 and v3 of the pipeline, to check for missing CRDS files,
# and to run in parallel. The patched-v3.0.0 workflow adds UNCAL custom masks for Detector1
# flicker cleaning, following the Scratch notebook and jrmulti helpers.

import numpy as np
import glob
import os
import subprocess
import warnings
from pathlib import Path
from nirspec_ninja.pipeline.associations import writel3asn
import jwst
from copy import deepcopy
from multiprocessing import current_process
from nirspec_ninja.pipeline.multiprocessing import preflight_crds, run_pipeline_tasks
from nirspec_ninja.pipeline.execution import (
    apply_pipeline_parameters, check_pipeline_step_statuses, close_pipeline_result,
)
from packaging.version import InvalidVersion, Version

###############################################
# Directories to customize for your machine
dir_calib = "/Users/jrrigby1/Ref_files/"
dir_inputdata  = "/Volumes/Rawdata/Raw_LEGGOS/PID04125/"
dir_outputdata =  "/Users/jrrigby1/SCIENCE/JWST_Data/LEGGOS/Reduced_v3.0p/"
dir_bkgfiles = "/Users/jrrigby1/SCIENCE/JWST_Data/LEGGOS/Backgrounds/"

# Retain the final illumination- and calibrated-rate-refined user mask.
# Optional geometry-only masks cost extra disk; shared IFU WCS is cached.
save_masks_before_illumination = False
# IFU artifact PNGs accompany final cleaned RATE files in L2a/sci and L2a/bkg.
save_artifact_png = True
# Shared immutable geometry; illumination and rejection remain per exposure.
ifu_geometry_cache_dir = Path(dir_outputdata) / 'ifu_geometry_cache'
custom_mask_rejection_sigma = 3.0
# Maximum inverse-density NSClean weight; passed explicitly to every worker.
nsclean_max_weight = 4.0


pipev = jwst.__version__

try:
    pipeline_version = Version(pipev)
except InvalidVersion as error:
    raise RuntimeError(
        f'Cannot interpret JWST pipeline version {pipev!r}; stopping.'
    ) from error

# The clean_flicker_noise least-squares calculation can overflow internally
# while handling masked/invalid pixels. Suppress only these known warnings;
# unrelated RuntimeWarnings remain visible.
warnings.filterwarnings(
    "ignore",
    message=r"(?:overflow encountered|invalid value encountered) in matmul",
    category=RuntimeWarning,
    module=r"jwst\.clean_flicker_noise\.lib",
)


if pipeline_version < Version('3.0.0'):
    raise RuntimeError(f'LEGGOS patched-v3.0.0 workflow requires JWST >=3.0.0; got {pipev}')

# Validated against locally patched JWST 3.0.0. Later versions use these
# explicit settings; changes to their behavior still require validation.
det1_param_nested_dict = {
    'save_results': True,
    'save_rateints': False,  # Set True to retain per-integration diagnostic products.
    'jump': {'expand_large_events': True},
    'picture_frame': {'skip': False},
    'clean_flicker_noise': {'skip': False, 'autoparam': False,
        'fit_method': 'fft', 'background_method': None, 'fit_by_channel': False,
        'mask_science_regions': False, 'save_results': False,
        'save_mask': False, 'save_noise': False, 'save_background': False},}
spec2_param_nested_dict = {
    'save_results': True,
    'clean_flicker_noise': {'skip': True},
    'srctype': {'source_type': 'EXTENDED'},
    'cube_build': {'skip': True},
    'extract_1d': {'skip': True},
    'pixel_replace': {'skip': False, 'algorithm': 'mingrad'},}
# Fixed-slit defaults follow the Scratch notebook rather than IFU-specific
# pixel replacement/cube settings. Pipeline X1D extraction is unnecessary
# because the requested spectra come from the custom S2D median extractor.
fs_spec2_param_nested_dict = {
    'save_results': True,
    'clean_flicker_noise': {'skip': True},
    'srctype': {'source_type': 'EXTENDED'},
    'extract_1d': {'skip': True},
}
spec3_param_nested_dict = {
    'save_results': True,
    'outlier_detection': {'skip': False, 'ifu_second_check': True},
    'cube_build': {'coord_system': 'skyalign', 'linear_wave': False},
    'extract_1d': {'skip': True},
    'adaptive_trace_model': {'skip': False, 'maximum_cores': 'half', 'oversample': 3.0, 'save_intermediate_results': True},
}











def has_ifu_science(header):
    """IFU detector coverage, including the user's PRISM/NRS2 exclusion.

    JWST 3.0.0 assign_wcs.nirspec.ifu explicitly excludes NRS2 for medium
    gratings and G140H/F070LP. Use FITS metadata, never filename guesses.
    """
    if str(header['DETECTOR']).upper() != 'NRS2':
        return True
    grating = str(header['GRATING']).upper()
    return not (
        grating == 'PRISM' or grating.endswith('M')
        or (grating == 'G140H' and str(header['FILTER']).upper() == 'F070LP')
    )


def make_uncal_custom_mask(input_file, output_dir):
    """Build and retain the notebook mask from UNCAL before Detector1 runs.

    The builder auto-selects IFU slices from the original NRS_IFU metadata,
    handles IRS2 science-grid conversion, and uses ramp group differences
    for illumination refinement. Do not change the exposure to FIXEDSLIT.
    """
    # The standalone builder sets CRDS variables at module import. Preserve
    # the context/reference cache already selected by LEGGOS preflight.
    crds_environment = {name: os.environ.get(name) for name in
                        ('CRDS_PATH', 'CRDS_SERVER_URL', 'CRDS_CONTEXT')}
    try:
        from nirspec_ninja.masks.custom_nirspec_mask_2 import make_custom_NIRSpec_mask
    finally:
        for name, value in crds_environment.items():
            if value is None:
                os.environ.pop(name, None)
            else:
                os.environ[name] = value

    source = Path(input_file).expanduser().resolve()
    with fits.open(source) as hdus:
        ifu_coverage = has_ifu_science(hdus[0].header)
    mask_dir = Path(output_dir) / 'custom_masks'
    mask_dir.mkdir(parents=True, exist_ok=True)
    stem = source.stem.removesuffix('_uncal')
    options = dict(
        mask_MSA_by_wcs=True, mask_FS_by_wcs=True, mask_grating_extrapolate=True,
        mask_FS_strip=False, mask_FSprism=False,
        mask_illumination_nsigma=5.0, overwrite=True,
        ifu_geometry_cache_dir=str(ifu_geometry_cache_dir),
        input_dir=str(source.parent),
    )
    if not ifu_coverage:
        # IFU WCS raises NoDataOnDetectorError on these detectors. Build the
        # fixed-slit geometry instead, preserving failed-open shutter masking.
        # The source exposure's metadata is never modified on disk.
        options.update(exp_type_override='NRS_FIXEDSLIT', mask_IFU=False,
                       mask_failed_open=True)
    if save_masks_before_illumination:
        make_custom_NIRSpec_mask(
            str(source), str(mask_dir / (stem + '_preillum_mask.fits')),
            mask_by_illumination=False, **options,
        )
    mask_path = mask_dir / (stem + '_mask.fits')
    make_custom_NIRSpec_mask(
        str(source), str(mask_path), mask_by_illumination=True, **options,
    )
    if not mask_path.is_file():
        raise FileNotFoundError(f'Mask builder did not produce {mask_path}')
    return str(mask_path.resolve())


def fit_rate_before_cleaning(det1, input_model):
    """Fit a private ramp with production settings, without intermediate saves."""
    step = det1.ramp_fit
    if step.skip:
        raise ValueError('A pre-cleaning RATE requires ramp_fit.skip=False')
    saved = step.save_results
    step.save_results = False
    try:
        with input_model.copy() as draft_input:
            rate, rateints = step.run(draft_input)
    finally:
        step.save_results = saved
    if rateints is not None:
        rateints.close()
    if rate is None:
        raise ValueError('Ramp fitting produced no pre-cleaning RATE')
    return rate


def save_rate_before_cleaning(det1, rate):
    """Apply the normal gain scaling and save only the exposure-level RATE."""
    step = det1.gain_scale
    saved = step.save_results, step.suffix
    step.save_results = False
    step.suffix = 'gain_scale'
    scaled = None
    try:
        scaled = step.run(rate)
        scaled.meta.cal_step.clean_flicker_noise = 'SKIPPED'
        return det1.save_model(scaled, suffix='rate_before_cleaning', force=True,
                        output_file=det1.output_file or rate.meta.filename)
    finally:
        step.save_results, step.suffix = saved
        if scaled is not None and scaled is not rate:
            scaled.close()


def install_scene_mask_refinement(clean_step, mask_file, input_dir, det1=None):
    """Refine the private exposure mask on the calibrated ramp at cleaning entry.

    user_mask bypasses the step's normal scene rejection. Build a draft rate
    here, without assigning another WCS, and intersect global rejection with
    the existing custom mask. Retain background_method=None for actual cleaning.
    """
    from jwst.clean_flicker_noise.clean_flicker_noise import make_rate
    # make_uncal_custom_mask already imported the builder with CRDS preserved.
    from nirspec_ninja.masks.custom_nirspec_mask_2 import refine_mask_file_from_rate
    original_run = clean_step.run

    def run_with_refined_mask(input_model, *args, **kwargs):
        # Protect the common calibrated ramp from draft fitting side effects.
        if det1 is None:
            with input_model.copy() as draft_input:
                rate = make_rate(draft_input, input_dir=input_dir, return_cube=False)
        else:
            rate = fit_rate_before_cleaning(det1, input_model)
        try:
            final_mask = refine_mask_file_from_rate(mask_file, rate.data,
                                       nsigma=custom_mask_rejection_sigma,
                                       pixel_dq=getattr(input_model, 'pixeldq', None))
            if hasattr(clean_step, 'flicker_patch_status'):
                from nirspec_ninja.pipeline.patches.nirspec_flicker_patch import verify_patch, save_patch_record
                from stdatamodels.jwst.datamodels import dqflags
                status = verify_patch(clean_step.flicker_patch_status['max_weight'])
                dq = input_model.pixeldq
                flags = sum(dqflags.pixel[name] for name in status['pixel_exclusions'])
                bad = (dq & flags) != 0
                if np.any(final_mask & bad):
                    raise RuntimeError('Additional pixel-DQ exclusions were not applied')
                status.update(pixel_dq_verified=True,
                              flagged_pixels=int(np.count_nonzero(bad)),
                              flagged_pixels_admitted=0)
                save_patch_record(mask_file, status)
            if det1 is not None:
                clean_step.noise_before_file = save_rate_before_cleaning(det1, rate)
        finally:
            rate.close()
        return original_run(input_model, *args, **kwargs)

    clean_step.run = run_with_refined_mask


def run_jwst_det1(input_file, parameters):
    """Run Detector1 for one exposure inside a worker process."""
    parameters = deepcopy(parameters)
    max_weight = parameters.pop('nsclean_max_weight', nsclean_max_weight)
    save_rateints = parameters.pop('save_rateints', False)
    artifact_png = parameters.pop('save_artifact_png', save_artifact_png)
    mask_file = None
    if not parameters['clean_flicker_noise']['skip']:
        from jwst.assign_wcs.util import NoDataOnDetectorError
        try:
            mask_file = make_uncal_custom_mask(input_file, parameters['output_dir'])
        except NoDataOnDetectorError:
            with fits.open(input_file) as hdus:
                if has_ifu_science(hdus[0].header):
                    raise  # Unexpected loss of geometry is an error.
            print(f'No IFU or fixed-slit WCS coverage: skipping cleaning for {input_file}')
            parameters['clean_flicker_noise']['skip'] = True
        else:
            parameters['clean_flicker_noise']['user_mask'] = mask_file
    det1 = Detector1Pipeline()
    from nirspec_ninja.pipeline.detector1_outputs import configure_rateints_saving
    configure_rateints_saving(det1, save_rateints=save_rateints)
    apply_pipeline_parameters(det1, parameters)
    if mask_file is not None:
        from nirspec_ninja.pipeline.patches.nirspec_flicker_patch import install_patch, save_patch_record
        patch_status = install_patch(max_weight=max_weight)
        det1.clean_flicker_noise.flicker_patch_status = patch_status
        record = save_patch_record(mask_file, patch_status)
        print(f"Verified NSClean patch: cap={patch_status['max_weight']}, "
              f"saturation exclusion and centered kernels; record={record}")
        install_scene_mask_refinement(det1.clean_flicker_noise, mask_file,
                                      str(Path(input_file).parent), det1=det1)
    result = det1.run(input_file)
    try:
        check_pipeline_step_statuses(result, input_file)
        if (mask_file is not None
                and getattr(result.meta.cal_step, 'clean_flicker_noise', None) == 'COMPLETE'):
            from nirspec_ninja.diagnostics.flicker_noise_diagnostics import write_noise_report
            before_file = Path(det1.clean_flicker_noise.noise_before_file)
            after_file = before_file.with_name(
                before_file.name.removesuffix('_rate_before_cleaning.fits') + '_rate.fits')
            from nirspec_ninja.artifacts.leggos import score_ifu_rate
            score_ifu_rate(after_file, mask_file, model=result, save_png=artifact_png)
            row = write_noise_report(before_file, after_file, mask_file,
                                     fit_method=det1.clean_flicker_noise.fit_method)
            print(f"{row['Rate_filename']}: background RMS "
                  f"{row['RMS_before']:.6g} -> {row['RMS_after']:.6g} "
                  f"{row['Units']} ({row['RMS_reduction_percent']:.2f}% reduction)")
    finally:
        close_pipeline_result(result)
    return input_file


def run_jwst_spec2(input_file, parameters):
    """Run Spec2 for one rate file or association inside a worker process."""
    spec2 = Spec2Pipeline()
    apply_pipeline_parameters(spec2, parameters)
    result = spec2.run(input_file)
    try:
        check_pipeline_step_statuses(result, input_file)
    finally:
        close_pipeline_result(result)
    return input_file


def run_jwst_spec3(spec3, input_file, fs_background_context=None):
    """Build an unsubtracted cube, optionally followed by saved FS-background subtraction."""
    if fs_background_context is not None and 'epoch_rows' in fs_background_context:
        from nirspec_ninja.pipeline.epoch_background import run_epoch_background
        return run_epoch_background(spec3, input_file, fs_background_context)
    if fs_background_context is not None:
        # Save pristine step settings before Spec3 changes step output options.
        spec3.output_file = None
        from nirspec_ninja.subtract_background.fs_background import clone_spec3_parameters
        parameters = clone_spec3_parameters(spec3)
    result = spec3.run(input_file)
    try:
        check_pipeline_step_statuses(result, input_file)
    finally:
        close_pipeline_result(result)
    if fs_background_context is not None:
        from nirspec_ninja.subtract_background.fs_background import build_subtracted_cube
        association = json.loads(Path(input_file).read_text())
        product = association['products'][0]['name']
        cubes = sorted(Path(spec3.output_dir).glob(product + '*_s3d.fits'))
        if not cubes:
            raise FileNotFoundError(f'No unsubtracted IFU cubes for {product}')
        for cube in cubes:
            build_subtracted_cube(cube, input_file, parameters, **fs_background_context)


def load_fixed_slit_extractor():
    """Load the shared fixed-slit extractor from nirspec_ninja."""
    from nirspec_ninja.fixed_slit.extraction import median_combine_level3_nirspecFS2
    return median_combine_level3_nirspecFS2


def preflight_fixed_slit_crds(rate_files):
    """Cache FS references in the parent using the same metadata as FS Spec2."""
    import crds
    context = preflight_crds([], 'fixed-slit Spec2')
    print(f'CRDS fixed-slit preflight: {len(rate_files)} RATE file(s); '
          'downloading missing references before starting workers.', flush=True)
    for filename in rate_files:
        with datamodels.open(filename) as rate:
            rate.meta.exposure.type = 'NRS_FIXEDSLIT'
            rate.meta.instrument.opmode = 'FIXEDSLIT'
            crds.getreferences(rate.get_crds_parameters(), context=context,
                               observatory='jwst')
    print('CRDS fixed-slit reference preflight complete.', flush=True)


def exclude_uncalibrated_fixed_slits(model):
    """Remove S200B* slit models before calibration/resampling can save them."""
    for index in range(len(model.slits) - 1, -1, -1):
        if str(model.slits[index].name).upper().startswith('S200B'):
            del model.slits[index]
    return model


def suppress_s200b_spec3(spec3):
    """Also filter existing CAL inputs when rerunning only fixed-slit Spec3."""
    prepare_output = spec3.prepare_output

    def prepare_without_s200b(*args, **kwargs):
        models = prepare_output(*args, **kwargs)
        for index in range(len(models) - 1, -1, -1):
            model = exclude_uncalibrated_fixed_slits(models[index])
            if not model.slits:
                basename = Path(model.meta.filename).name
                members = models.asn_table['products'][0]['members']
                members[:] = [m for m in members if Path(m['expname']).name != basename]
                model.close()
                del models[index]
        if not models:
            raise ValueError('Fixed-slit association contains only uncalibrated S200B slits')
        return models

    spec3.prepare_output = prepare_without_s200b


def run_jwst_fs_spec2(input_file, parameters):
    """Calibrate fixed slits in an in-memory view of a shared Detector1 RATE."""
    from jwst.assign_wcs.util import NoDataOnDetectorError
    parameters = deepcopy(parameters)
    parameters['clean_flicker_noise'] = {'skip': True}
    parameters['srctype'] = {'source_type': 'EXTENDED'}
    with datamodels.open(input_file) as rate:
        rate.meta.exposure.type = 'NRS_FIXEDSLIT'
        rate.meta.instrument.opmode = 'FIXEDSLIT'
        spec2 = Spec2Pipeline()
        apply_pipeline_parameters(spec2, parameters)
        extract_2d = spec2.extract_2d.run

        def extract_without_s200b(*args, **kwargs):
            model = exclude_uncalibrated_fixed_slits(extract_2d(*args, **kwargs))
            if not model.slits:
                model.close()
                raise NoDataOnDetectorError('Only uncalibrated S200B fixed slits on detector')
            return model

        spec2.extract_2d.run = extract_without_s200b
        # In-memory inputs must retain the disk RATE's basename for outputs.
        spec2.input_dir = str(Path(input_file).resolve().parent)
        output_stem = Path(input_file).stem.removesuffix('_rate')
        spec2.output_file = output_stem
        try:
            result = spec2.run(rate)
        except NoDataOnDetectorError:
            print(f'No fixed-slit WCS coverage: {input_file}')
            return None
        try:
            check_pipeline_step_statuses(result, input_file)
        finally:
            close_pipeline_result(result)
    cal_file = Path(parameters['output_dir']) / (output_stem + '_cal.fits')
    if not cal_file.is_file():
        raise FileNotFoundError(f'Fixed-slit Spec2 did not produce {cal_file}')
    return str(cal_file.resolve())


def group_fixed_slit_calibrations(cal_files):
    """Separate wavelength configurations before Spec3 combines exposures."""
    groups = {}
    for filename in sorted(cal_files):
        with fits.open(filename) as hdus:
            header = hdus[0].header
            if header['EXP_TYPE'] != 'NRS_FIXEDSLIT':
                raise ValueError(f'Expected fixed-slit calibration: {filename}')
            key = (str(header['GRATING']).lower(), str(header['FILTER']).lower())
        groups.setdefault(key, []).append(str(Path(filename).resolve()))
    return groups


def extract_fixed_slit_s2d(s2d_files, output_dir, clip_nan=5):
    """Notebook spatial-median extraction; retain metadata in *_s2d.csv.

    S200B1 is excluded by the notebook because it is uncalibrated. Other
    slit names must match the four supported by the notebook helper.
    """
    extractor = load_fixed_slit_extractor()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs = []
    for filename in sorted(s2d_files):
        filename = Path(filename).resolve()
        with fits.open(filename) as hdus:
            slit = hdus['SCI'].header['SLTNAME']
        if str(slit).upper().startswith('S200B'):
            print(f'Skipping uncalibrated S200B extraction: {filename.name}')
            continue
        # The notebook routine writes *_s2d_extract.csv, with comment metadata
        # and wave/fnu/stddev/mad columns. Rename rather than reserialize it.
        extractor(str(filename), slit, str(output_dir.resolve()) + os.sep,
                  clip_nan=clip_nan, detect_traces=False)
        written = output_dir / (filename.stem + '_extract.csv')
        if not written.is_file():
            raise FileNotFoundError(f'Fixed-slit extraction did not produce {written}')
        destination = output_dir / (filename.stem + '.csv')
        written.replace(destination)
        outputs.append(str(destination.resolve()))
    return outputs


def run_fixed_slit_pipeline(target, output_path, rate_files, cores2use=4,
                            runspec2=True, runspec3=True, runextract=True,
                            rungradients=True,
                            runsources=True, source_significance_threshold=4.,
                            keep_source_intermediates=False, fs_root=None,
                            pointing_grouping='auto', pointing_separation=1.,
                            prism_smoothing_fraction=.02, high_smoothing_fraction=.4,
                            medium_smoothing_fraction=.2,
                            _pointing_subset=False, _pointing_base_root=None):
    """Independent fixed-slit stages alongside the existing IFU reduction.

    Shared rates stay in L2a/sci and original CALs in FS/L2b. Downstream
    products live under FS/pointings/<finder-pointing-id>/, with separate
    L3, extracted_bkg, sources and diagnostics directories per placement.
    No IFU cleaning thresholds, cube settings or background subtraction are
    applied to this branch. Extraction matches the notebook's clip_nan=5.
    """
    fs_root = Path(fs_root) if fs_root is not None else Path(output_path) / 'FS'
    l2b, l3 = (fs_root / name for name in ('L2b', 'L3'))
    for directory in (l2b, l3):
        directory.mkdir(parents=True, exist_ok=True)
    if runextract:
        load_fixed_slit_extractor()  # Fail on missing dependencies before reducing.
    if runspec2:
        if not rate_files:
            raise FileNotFoundError('Fixed-slit Spec2 requires Detector1 RATE files')
        params = deepcopy(fs_spec2_param_nested_dict)
        params['output_dir'] = str(l2b.resolve())
        preflight_fixed_slit_crds(rate_files)
        cal_files = [filename for filename in run_pipeline_tasks(
            run_jwst_fs_spec2, [(filename, params) for filename in rate_files], cores2use,
        ) if filename is not None]
        if not cal_files:
            print(f'No fixed-slit science coverage for {target}')
            return []
    else:
        cal_files = sorted(str(p) for p in l2b.glob('*_cal.fits'))
    if cal_files and not _pointing_subset:
        from nirspec_ninja.pointings import plan_pointings, prepare_pointing_roots
        attitude_files = rate_files or sorted((Path(output_path) / 'L2a' / 'sci').glob('*_rate.fits'))
        records = plan_pointings(cal_files, pointing_grouping, pointing_separation,
                                 attitude_files=attitude_files)
        roots = prepare_pointing_roots(fs_root, records, pointing_grouping,
                                      pointing_separation, base_root=_pointing_base_root)
        outputs = []
        for record, root in zip(records, roots):
            print(f"FS pointing {record['id']}: {root}", flush=True)
            outputs.extend(run_fixed_slit_pipeline(
                target, output_path, [], cores2use=cores2use, runspec2=False,
                runspec3=runspec3, runextract=runextract, rungradients=False,
                runsources=runsources,
                source_significance_threshold=source_significance_threshold,
                keep_source_intermediates=keep_source_intermediates,
                fs_root=root, _pointing_subset=True))
        if rungradients:
            from nirspec_ninja.pipeline.fs_background_groups import build_background_groups
            build_background_groups(_pointing_base_root or fs_root, records, target,
                prism_smoothing_fraction=prism_smoothing_fraction,
                high_smoothing_fraction=high_smoothing_fraction,
                medium_smoothing_fraction=medium_smoothing_fraction)
        return outputs
    if runspec3:
        if not cal_files:
            raise FileNotFoundError(f'Fixed-slit Spec3 requires calibrations in {l2b}')
        preflight_crds(cal_files, 'fixed-slit Spec3')
        s2d_files = []
        for (grating, filt), members in group_fixed_slit_calibrations(cal_files).items():
            # STPipe strips everything after a period as a file extension.
            # Keep the original target directory, but use a dot-free label
            # so COSMIC.EYE slit outputs do not collide at Level3_COSMIC.
            product_target = target.replace('.', '')
            product = f'Level3_{product_target}_FS_{grating}-{filt}'
            association = l3 / (product + '_asn.json')
            writel3asn(members, None, str(association), product)
            spec3 = Spec3Pipeline()
            suppress_s200b_spec3(spec3)
            # Match notebook outlier detection and default spectral resampling;
            # use custom CSV extraction instead of pipeline X1D extraction.
            apply_pipeline_parameters(spec3, {
                'save_results': True, 'output_dir': str(l3.resolve()),
                'outlier_detection': {'skip': False},
                'extract_1d': {'skip': True},
            })
            run_jwst_spec3(spec3, str(association))
            products = sorted(str(p) for p in l3.glob(product + '_*_s2d.fits'))
            if not products:
                raise FileNotFoundError(f'Fixed-slit Spec3 produced no S2D for {product}')
            pointing_metadata = fs_root / 'pointing.json'
            if pointing_metadata.exists():
                import json
                placement = json.loads(pointing_metadata.read_text())
                for filename in products:
                    with fits.open(filename, mode='update') as hdus:
                        hdus[0].header['FSPOINT'] = placement['id']
                        hdus[0].header['FSDIR'] = placement['fs_directory']
            s2d_files.extend(products)
    else:
        s2d_files = sorted(str(p) for p in l3.glob('*_s2d.fits'))
    if rungradients:
        from nirspec_ninja.diagnostics.fs_gradients import make_fs_gradient_report
        make_fs_gradient_report(fs_root, fs_root / 'diagnostics', target,
            prism_smoothing_fraction=prism_smoothing_fraction,
            high_smoothing_fraction=high_smoothing_fraction, medium_smoothing_fraction=medium_smoothing_fraction)
    if runsources:
        from nirspec_ninja.pipeline.leggos_extract_fs_sources import extract_leggos_sources
        extract_leggos_sources(cal_files, fs_root / 'sources', source_significance_threshold,
                               keep_intermediates=keep_source_intermediates,
                               _pointing_subset=True)
    if runextract:
        if not s2d_files:
            raise FileNotFoundError(f'Fixed-slit extraction requires S2D products in {l3}')
        return extract_fixed_slit_s2d(s2d_files, fs_root / 'extracted_bkg', clip_nan=5)
    return s2d_files





###############################################
# Set up CRDS path and server environment variables
os.environ["CRDS_PATH"] = os.path.join(dir_calib, "crds_cache/jwst_ops")
os.environ["CRDS_SERVER_URL"] = "https://jwst-crds.stsci.edu"
# Let CRDS select the build context associated with the installed JWST version.
# Only the parent clears a possibly stale shell setting. Pool workers retain
# the literal context selected dynamically by preflight_crds().
if current_process().name == 'MainProcess':
    os.environ.pop("CRDS_CONTEXT", None)

import zipfile
import urllib.request

import json
import asdf

from astropy.io import fits
from astropy.utils.data import download_file
import astropy.units as u
from astropy import wcs
from astropy.wcs import WCS
from astropy.visualization import ImageNormalize, ManualInterval, LogStretch, LinearStretch, AsinhStretch

import matplotlib.pyplot as plt
import matplotlib as mpl

# The calwebb_spec and spec3 pipelines
from jwst.pipeline import Spec2Pipeline
from jwst.pipeline import Spec3Pipeline

# the level1 pipeline:
from jwst.pipeline import Detector1Pipeline

# data models
from jwst import datamodels

# association file utilities
from jwst.associations.lib.rules_level2_base import DMSLevel2bBase # Definition of a Lvl2 association file

#from stcal import dqflags

from scipy.interpolate import interp1d

targetlist = ['SGAS1110','SGAS2111','SGAS1050','SGAS1527','SGAS1429','COSMIC.EYE',
                'SGAS1723','SGAS1226','SPT0418-47','SPT2147-50', 'SGAS1402m28']

def resolve_background_selection(run_bgsub, runfs_background, background_source):
    source = str(background_source).casefold()
    if source not in ('expected', 'fs'):
        raise ValueError('background_source must be expected or FS')
    fs_enabled = bool(runfs_background or (run_bgsub and source == 'fs'))
    return bool(run_bgsub and not fs_enabled), fs_enabled


def run_pipeline(target, rundet1=True, runspec2=True, runspec3=True, runspec3_PRISM=False,
                 clean_data=True, run_bgsub=False, cube_resolutions=(0.1, 0.05),
                 cores2use=4, runfs_spec2=True, runfs_spec3=True,
                 runfs_extract=True, runfs_background=False,
                 fs_background_gap_policy="flag", runfs_tracefinding=False,
                 runfs_gradients=True, input_directories=None, output_root=None,
                 output_target=None, background_source='expected',
                 reuse_calibrated=False, runfs_sources=True,
                 source_significance_threshold=4., keep_source_intermediates=False,
                 epoch_assignments=None, rebuild_nobg=False, background_provider=None,
                 pointing_grouping='auto', pointing_separation=1.,
                 prism_smoothing_fraction=.02, high_smoothing_fraction=.4, medium_smoothing_fraction=.2):
    '''
    runspec3_PRISM == use non-linear wavelength solution for prism observations
        only runs the prism data through spec3 pipeline (things break trying to do all data here)
    clean_data = whether or not to run the "cleaning" step before stage 3 (turn off to save time when only running spec3)
    run_bgsub = opt in to subtraction (default False); background_source='expected' or 'FS'
    cube_resolutions = spatial pixel scales to build in the Spec3 pipeline
    cores2use = number of worker processes for Detector1 and Spec2; use 1 for sequential execution
    runfs_background = opt in to the saved smoothed FS diagnostic background (default False);
        equivalent to run_bgsub=True, background_source='FS'. Uses matching
        FS/backgrounds/<group>/GRATING_FILTER_smoothed_bkg.csv rather than recomputing sky.
        keeps both NOBG and FSBGSUB cubes, and disables legacy run_bgsub.
    fs_background_gap_policy = flag uncovered pixels ("flag") or withhold cubes ("withhold")
    runfs_tracefinding = legacy screening flag; saved-CSV subtraction uses the diagnostics' stored decisions
    runfs_gradients = save spatial-gradient comparisons under each FS pointing's diagnostics
    runfs_sources = extract discrete sources from original FS/L2b CALs (default True),
        updating FS/pointings/<id>/sources/SLIT_GRATING_FILTER; threshold defaults to 4 sigma.
    pointing_grouping/pointing_separation = finder-compatible auto/visit/exposure grouping,
        with a default maximum pairwise separation of 1 arcsec.
    keep_source_intermediates = retain source-only FITS and artifact reports (default False).
    Background choices live in FS/backgrounds/<group>/FS_bkg_override.txt,
        selecting independent pointing/slit measurements for one shared fit.
    reuse_calibrated = use existing output_root CALs without reading raw data;
        requires Detector1, Spec2, cleaning and all FS stages disabled.
    epoch_assignments = optional PROGRAM/OBSERVTN/VISIT -> ISO date mapping for reviewed groups.
    rebuild_nobg = explicitly rebuild existing NOBG cubes after inputs/settings change.
    background_provider = optional callable(grating, filter, wavelength_um, epoch),
        returning an estimate dictionary independently of the measurement method.
        With background application enabled, replaces FS/expected lookup and writes BGSUB.
    runfs_spec2/runfs_spec3/runfs_extract/runfs_sources = independent fixed-slit stages under FS/
        Set these, runfs_gradients and runfs_background False for an IFU-only run. To rerun only FS CSV extraction,
        set the IFU/Detector1 and other FS stages False (including runfs_sources), runfs_background=False, clean_data=False,
        run_bgsub=False, and runfs_extract=True. Or call run_fixed_slit_pipeline
        directly for FS-only work.
    '''
    if reuse_calibrated:
        if any((rundet1, runspec2, clean_data, runfs_spec2, runfs_spec3,
                runfs_extract, runfs_gradients, runfs_sources)):
            raise ValueError('reuse_calibrated requires all early stages, cleaning and FS diagnostics disabled')
        if output_root is None:
            raise ValueError('reuse_calibrated requires output_root')
        caldir = Path(output_root) / (output_target or target) / 'L2b' / 'sci'
        if not any(caldir.glob('*_cal.fits')):
            raise FileNotFoundError(f'No IFU Spec2 CAL files in {caldir}')
    if not isinstance(cores2use, int) or isinstance(cores2use, bool) or cores2use < 1:
        raise ValueError(f'cores2use must be a positive integer; got {cores2use!r}')
    if fs_background_gap_policy not in ('flag', 'withhold'):
        raise ValueError(f'Unknown FS background gap policy: {fs_background_gap_policy}')
    expected_bgsub, fs_bgsub = resolve_background_selection(run_bgsub, runfs_background, background_source)
    if background_provider is not None:
        if not callable(background_provider):
            raise ValueError('background_provider must be callable')
        if run_bgsub or runfs_background:
            expected_bgsub, fs_bgsub = False, True
    if fs_bgsub and run_bgsub:
        print('Using supplied epoch background spectra.' if background_provider is not None else
              'Using saved smoothed FS background instead of expected-background subtraction.')
    run_bgsub, runfs_background = expected_bgsub, fs_bgsub
    if runfs_extract:
        load_fixed_slit_extractor()
    print(f"JWST pipeline version: {pipev}")
    print(f'Starting NIRSpec IFU pipeline for {target}')
    # Batch callers can supply multiple position directories for one target.
    target_directories = [
        target_name for target_name in targetlist + ['SPARKLER', 'SUNBURST', 'J1757132']
        if not reuse_calibrated
        and glob.glob(os.path.join(dir_inputdata, target_name, '**', '*_uncal.fits'), recursive=True)
    ]

    for target_name in target_directories if input_directories is None else ():
        if target == target_name:
            this_inputdir = os.path.join(dir_inputdata, target_name, '')
            this_outputdir = os.path.join(dir_outputdata, target_name, '')
            break
    else:
        if input_directories is None and not reuse_calibrated:
            raise ValueError(f'No input directory containing data is available for {target}')
        this_inputdir = None
        this_outputdir = os.path.join(str(output_root or dir_outputdata), output_target or target, '')
    if output_root is not None:
        this_outputdir = os.path.join(str(output_root), output_target or target, '')

    input_path = this_inputdir
    output_path = this_outputdir


    if os.path.exists(output_path) == False: # if folder doesn't exist
        print('Creating folder ' + output_path)
        os.makedirs(output_path, exist_ok=True) # creates the folder and any missing parents


    # test by TAH to see if the files are accessible

    roots = [] if reuse_calibrated else (input_directories if input_directories is not None else [input_path])
    files = sorted({str(path.resolve()) for root in roots
                    for path in Path(root).rglob('*_uncal.fits')})
    if not files and not reuse_calibrated:
        raise ValueError(f'No UNCAL files found for {target} in {roots}')

    ifu,sky = 0,0

    for exposure in files:
        with fits.open(exposure) as test:
            head = test[0].header
        if head['BKGDTARG'] == False: ifu += 1
        elif head['BKGDTARG'] == True: sky += 1

    print(f'Number of IFU: {ifu}, Number of sky: {sky}')


    # checking that the file system is in place for these data
    # if not, creating the folders
    folders_L2a = ['L2a/','L2a/sci/','L2a/bkg/']

    for folder in folders_L2a:
        if os.path.exists(output_path + folder) == False: # if folder doesn't exist
            print('Creating folder ' + output_path + folder)
            os.makedirs(output_path + folder, exist_ok=True) # creates the folder


    # Reports describe IFU input RATEs only, independently of the FS branch.
    from nirspec_ninja.artifacts.leggos import summarize_l2a
    expected_rates = []
    for exposure in files:
        header = fits.getheader(exposure)
        if header.get('IS_IMPRT', False):
            continue
        role = 'bkg' if header['BKGDTARG'] else 'sci'
        expected_rates.append(Path(output_path) / 'L2a' / role /
                              (Path(exposure).name.removesuffix('_uncal.fits') + '_rate.fits'))

    # Run the pipeline, splitting outputs into "sci" and "bkg" output folders
    # Leakcals will be in the same folders as their associated observations
    if rundet1 == True:
        print(f'Preparing Detector1 Pipeline tasks for {target}')
        det1_tasks = []
        for exposure in files:
            # set output directory based on sci vs bkg exposure
            with fits.open(exposure) as hdu:
                head = hdu[0].header.copy()
            det1_params = deepcopy(det1_param_nested_dict)
            det1_params['nsclean_max_weight'] = nsclean_max_weight
            det1_params['save_artifact_png'] = save_artifact_png
            if head['BKGDTARG'] == False:
                det1_params['output_dir'] = output_path + folders_L2a[1]
            elif head['BKGDTARG'] == True:
                det1_params['output_dir'] = output_path + folders_L2a[2]
            else: print('not target')
            if head['IS_IMPRT'] == True:
                print('Skipping leak cal file: ',exposure)
                continue
            # The worker builds IFU + fixed-slit masks, or fixed-slit-only
            # masks where IFU slices are absent. Only a confirmed WCS
            # NoDataOnDetectorError permits skipping cleaning there.

            # Each exposure already occupies a pool worker. Avoid starting a
            # second multiprocessing layer inside the JWST steps.
            if cores2use > 1:
                for step_name in ('jump', 'ramp_fit'):
                    step_params = det1_params.get(step_name, {})
                    if 'maximum_cores' in step_params:
                        step_params['maximum_cores'] = '1'
            det1_tasks.append((exposure, det1_params))

        print(
            f'Running {len(det1_tasks)} Detector1 task(s) with '
            f'{min(cores2use, len(det1_tasks)) if det1_tasks else 0} worker(s)'
        )
        preflight_crds(
            [input_file for input_file, _parameters in det1_tasks],
            'Detector1',
        )
        try:
            run_pipeline_tasks(run_jwst_det1, det1_tasks, cores2use)
        finally:
            summarize_l2a(Path(output_path) / 'L2a', expected_rates)

        print(f'Done Detector1 for {target}')
    elif not reuse_calibrated:
        summarize_l2a(Path(output_path) / 'L2a', expected_rates)

    # checking that the file system is in place for these data
    # if not, creating the folders
    folders_L2b = ['L2b/','L2b/sci/','L2b/bkg/']

    for folder in folders_L2b:
        if os.path.exists(output_path + folder) == False: # if folder doesn't exist
            print('Creating folder ' + output_path + folder)
            os.makedirs(output_path + folder, exist_ok=True) # creates the folder

    # define some path names for easy access
    use_leak = False
    process_background = False

    level1_sci_dir = os.path.join(output_path, folders_L2a[1]) 
    level2outputdir = os.path.join(output_path, folders_L2b[0])

    ratefiles = sorted(glob.glob(os.path.join(level1_sci_dir,'*rate.fits')))

    # And now we run the pipeline with the asn files we just made! 
    if runspec2 == True:
        print(f'Preparing Spec2 Pipeline tasks for {target}')
        spec2_tasks = []
        # this first part is kinda not needed, but its still here in case we want to reduce the background files at some point
        if (use_leak == True) or (process_background == True):
            if target == 'SGAS1723':
                asnfiles_sci = glob.glob(level2outputdir+'jw'+program_id+'-o'+obs_num_sci[0]+'*asn.json') 
                asnfiles_sci += glob.glob(level2outputdir+'jw'+program_id+'-o'+obs_num_sci[1]+'*asn.json')
            else:
                asnfiles_sci = glob.glob(level2outputdir+'jw'+'*asn.json')
            
            for asn in asnfiles_sci:
                #print(asn)
                spec2_params = deepcopy(spec2_param_nested_dict)
                spec2_params['output_dir'] = output_path + folders_L2b[1]
                # These steps were only explicitly skipped for direct rate-file runs.
                spec2_params.pop('cube_build', None)
                spec2_params.pop('extract_1d', None)
                # NSClean in Spec2 is deprecated, moved to Detector1 pipeline 
                #spec2.nsclean.skip = False
                #spec2.nsclean.save_mask = True
                spec2_tasks.append((asn, spec2_params))
            
            if process_background == True:
                asnfiles_bkg = glob.glob(level2outputdir+'jw'+program_id+'-o'+obs_num_bkg+'*asn.json')
                for asn in asnfiles_bkg:
                    spec2_params = deepcopy(spec2_param_nested_dict)
                    spec2_params['output_dir'] = output_path + folders_L2b[2]
                    # Preserve the original background-processing defaults.
                    spec2_params.pop('cube_build', None)
                    spec2_params.pop('extract_1d', None)
                    spec2_params.pop('pixel_replace', None)
                    spec2_tasks.append((asn, spec2_params))

        else:
            for file in ratefiles:
                with fits.open(file) as hdu:
                    head = hdu[0].header.copy()
                if not has_ifu_science(head):
                    continue
                spec2_params = deepcopy(spec2_param_nested_dict)
                spec2_params['output_dir'] = output_path + folders_L2b[1]
                spec2_tasks.append((file, spec2_params))

        print(
            f'Running {len(spec2_tasks)} Spec2 task(s) with '
            f'{min(cores2use, len(spec2_tasks)) if spec2_tasks else 0} worker(s)'
        )
        preflight_crds(
            [input_file for input_file, _parameters in spec2_tasks],
            'Spec2',
        )
        run_pipeline_tasks(run_jwst_spec2, spec2_tasks, cores2use)
        print(f'Done Spec2 Pipeline for {target}')


    if runfs_spec2 or runfs_spec3 or runfs_extract or runfs_gradients or runfs_sources:
        run_fixed_slit_pipeline(
            target, output_path, ratefiles, cores2use=cores2use,
            runspec2=runfs_spec2, runspec3=runfs_spec3, runextract=runfs_extract,
            rungradients=runfs_gradients,
            runsources=runfs_sources, source_significance_threshold=source_significance_threshold,
            keep_source_intermediates=keep_source_intermediates,
            pointing_grouping=pointing_grouping, pointing_separation=pointing_separation,
            prism_smoothing_fraction=prism_smoothing_fraction,
            high_smoothing_fraction=high_smoothing_fraction, medium_smoothing_fraction=medium_smoothing_fraction,
        )
        if runfs_spec3 or runfs_gradients:
            from nirspec_ninja.pipeline.epochs import plan_epochs, prepare_epoch_fs, write_epoch_table
            ifu_cals = sorted((Path(output_path) / 'L2b' / 'sci').glob('*_cal.fits'))
            if ifu_cals:
                from nirspec_ninja.pipeline.fs_background_groups import plan_background_epochs
                rows = plan_background_epochs(ifu_cals, Path(output_path) / 'FS', epoch_assignments)
                write_epoch_table(rows, Path(output_path) / 'background_epochs.csv')
                if runfs_background and background_provider is None and any(r['method'] == 'detector' for r in rows):
                    raise RuntimeError('FS background groups prepared. Review FS/backgrounds/ selections '
                                       'and curves, then run leggos_fs_background_cubes to apply them.')

    fs_background_context = None
    if run_bgsub:
        from nirspec_ninja.pipeline.epochs import plan_epochs
        rows = plan_epochs(sorted((Path(output_path) / 'L2b' / 'sci').glob('*_cal.fits')),
                           epoch_assignments)
        if any(r['method'] == 'detector' for r in rows):
            raise ValueError('Multi-epoch expected-background subtraction requires an explicit '
                             'background_provider with a spectrum for each epoch')
    if runfs_background:
        from nirspec_ninja.pipeline.epochs import plan_epochs, write_epoch_table
        from nirspec_ninja.pipeline.epoch_background import validate_backgrounds
        from nirspec_ninja.pipeline.fs_background_groups import plan_background_epochs
        epoch_rows = plan_background_epochs(sorted((Path(output_path) / 'L2b' / 'sci').glob('*_cal.fits')),
                                            Path(output_path) / 'FS', epoch_assignments)
        diagnostic_dir = Path(output_path) / 'FS' / 'diagnostics'
        if background_provider is None:
            from nirspec_ninja.pipeline.fs_background_groups import assign_background_groups
            epoch_rows = assign_background_groups(epoch_rows, Path(output_path) / 'FS')
            validate_backgrounds(epoch_rows, Path(output_path) / 'FS')
        write_epoch_table(epoch_rows, Path(output_path) / 'background_epochs.csv')
        background_dir = (Path(output_path) / 'background' if background_provider is not None
                          else Path(output_path) / 'FS' / 'background')
        fs_background_context = dict(
            s2d_files=[], trace_records=None, diagnostic_spectra_dir=diagnostic_dir,
            background_dir=background_dir, target=target,
            gap_policy=fs_background_gap_policy,
            epoch_rows=epoch_rows, fs_root=Path(output_path) / 'FS',
            rebuild_nobg=rebuild_nobg, background_provider=background_provider,
            output_tag='BGSUB' if background_provider is not None else 'FSBGSUB',
        )


    # checking that the file system is in place for these data
    # if not, creating the folders
    folders_L3 = ['L3/']#, 

    for folder in folders_L3:
        if os.path.exists(output_path + folder) == False: # if folder doesn't exist
            print('Creating folder ' + output_path + folder)
            os.makedirs(output_path + folder, exist_ok=True) # creates the folder


    #orig_calfiles = glob.glob(level2outputdir + '/sci/*cal.fits') # cal files output from L2 pipeline

    # set different thresholds for each target - done by-eye w/ L2 ratefiles
    calmax_by_target = {
        'SGAS1723': 2000,
        'SGAS1110': 500,  # for g140h grating
        'SGAS2111': 50,
        'SGAS1050': 1000,  # increased from 500 on July 14 2026
        'SGAS1429': 400,
        'SGAS1527': 300,  # increased from 150 on July 14 2026
        'COSMIC.EYE': 200,
        'SGAS1226': 50,
        'SPT0418-47': 40,
        'SPT2147-50': 30,
        'SPARKLER': 15,
    }
    calmax = calmax_by_target.get(target)

    calfiles = glob.glob(level2outputdir + '/sci/*cal.fits') # cal files output from L2 pipeline

    #for file in calfiles:
    #   outfile = file[:-5] + '2.fits'
    #   if target == 'SUNBURST':
    #       if ('_02101_' in file) or ('_10101_' in file):
    #           cut_cal(file, outfile, max_threshold=3000, min_threshold=-10)
    #       elif ('_04101_' in file) or ('_12101_' in file):
    #           cut_cal(file, outfile, max_threshold=1800, min_threshold=-10)
    #       elif ('_06101_' in file) or ('_14101_' in file):
    #           cut_cal(file, outfile, max_threshold=2300, min_threshold=-10)
    #       else:
    #           cut_cal(file, outfile, max_threshold=2000, min_threshold=-10)
    #   else:
    #       cut_cal(file, outfile, max_threshold=calmax, min_threshold=-10)
    #print(outfile)

    if process_background == True:
        bkg_calfiles = glob.glob(level2outputdir + '/bkg/*cal.fits') # cal files output from L2 pipeline
        for file in bkg_calfiles:
            outfile = file[:-5] + '2.fits'
            cut_cal(file, outfile, max_threshold=calmax, min_threshold=-10)
            #print(outfile)

    input_spec2 = output_path + folders_L2b[1]
    clean_dir = output_path + folders_L2b[1] # just chuck them all in the same directory. Fuck me up fam. 
    #clean_data = True # turn to True to flag additional pixels - False will not set additional DQ flags
    if clean_data:
        for file in glob.glob(input_spec2+'*cal.fits'):
            run_clean_step(file, clean_dir, expand_flat=False)

    if target == 'COSMIC.EYE':
        target = 'COSMICEYE' # for better saving purposes

    # Make association files 
    calfiles = glob.glob(output_path + folders_L2b[1] + '*cal.fits')

    #bkgfiles = glob.glob(output_path + folders_L2b[2] + '*x1d.fits')
    if process_background == True:
        bkgfiles_cal = glob.glob(output_path + folders_L2b[2] + '*cal.fits') # for background testing only

    version = 'nobg' 
    #if process_background == True:
    #    version = 'standard'


    if version == 'standard':
        if len(folders_L3) == 1:
            fold = folders_L3[0]
            asnfile = os.path.join(output_path, fold, 'L3asn.json')
        else:
            fold = folders_L3[1]
            asnfile = os.path.join(output_path, fold, 'L3asn.json')
            lev3asnname = 'Level3_' + target + '_ALLOBS'
            writel3asn(calfiles, bkgfiles, asnfile, lev3asnname) 
        
    if version == 'bgonly':
        fold = folders_L3[0]
        asnfile = os.path.join(output_path, fold, 'L3asn.json')
        lev3asnname = 'Level3_' + target + '_BGONLY'
        writel3asn(bkgfiles_cal, None, asnfile, lev3asnname)

    if version == 'nobg':
        if len(folders_L3) == 1:
            fold = folders_L3[0]
            asnfile = os.path.join(output_path, fold, 'L3asn.json')
        else:
            fold = folders_L3[3]
            asnfile = os.path.join(output_path, fold, 'L3asn.json')
            lev3asnname = 'Level3_' + target + '_NOBG_IFUALIGN_XY0p1'
            writel3asn(calfiles, None, asnfile, lev3asnname)
            # I guess this is deprecated since I put it all in the loop below to be able to do multiple resolutions
            # oh well
                    
    # make multiple cubes at different resolutions:
    if runspec3 == True:
        reslist = cube_resolutions
        print(f'Starting Spec3 Pipeline for {target}')
        for res in reslist:
            print(f'Starting res: {res}')
            spec3 = Spec3Pipeline()
            spec3_params = deepcopy(spec3_param_nested_dict)
            spec3_params['output_dir'] = output_path + folders_L3[0]
            spec3_params['cube_build']['scalexy'] = res
            if target == 'SUNBURST':
                calpath = os.path.join(output_path, folders_L2b[1]) # for convenience
                res_str = str(res).split('.')[-1]
                calfiles_p1 = glob.glob(calpath + '*_02101_*cal.fits') + glob.glob(calpath + '*_10101_*cal.fits')
                calfiles_p2 = glob.glob(calpath + '*_04101_*cal.fits') + glob.glob(calpath + '*_12101_*cal.fits')
                calfiles_p3 = glob.glob(calpath + '*_06101_*cal.fits') + glob.glob(calpath + '*_14101_*cal.fits')
                pos1asnfile = os.path.join(output_path, folders_L3[0], 'P1asn.json')
                lev3asnnameP1 = 'Level3_'+target+'_P1_NOBG_SKYALIGN_XY0p'+res_str
                writel3asn(calfiles_p1, None, pos1asnfile, lev3asnnameP1)
                pos23asnfile = os.path.join(output_path, folders_L3[0], 'P2P3asn.json')
                lev3asnnameP23 = 'Level3_'+target+'_P2P3_NOBG_SKYALIGN_XY0p'+res_str
                writel3asn(calfiles_p2+calfiles_p3, None, pos23asnfile, lev3asnnameP23)
                asnlist = [pos1asnfile,pos23asnfile]
                offsetfileP1 = os.path.join(output_path, fold, 'offsetsP1.asdf')
                make_offset_file(target, calfiles_p1, offsetfileP1)
                offsetfileP23 = os.path.join(output_path, fold, 'offsetsP2P3.asdf')
                make_offset_file(target, calfiles_p2+calfiles_p3, offsetfileP23)
            else:
                fold = folders_L3[0]
                asnfile = os.path.join(output_path, fold, 'L3asn.json')
                res_str = str(res).split('.')[-1]
                lev3asnname = 'Level3_' + target + '_NOBG_NIRCAMALIGN_XY0p'+res_str 
                writel3asn(calfiles, None, asnfile, lev3asnname)
                offsetfile = os.path.join(output_path, fold, 'offsets.asdf')
                make_offset_file(target, calfiles, offsetfile)
                ###############################################
            # Each line is: target, x pixels, y pixels, RA center, Dec center.
            cube_sizes = [
                ('COSMICEYE', 59, 65, 323.8028721, -1.0287456),
                ('SGAS1110',  59, 79, 167.5832686, 64.9974530),
                ('SGAS1429',  55, 51, 217.4787892, 12.0439266),
                ('SGAS1527',  53, 53, 231.9388828, 6.8719792),
                ('SGAS1050', 109, 79, 162.6633975, 0.2910689),
                ('SGAS2111',  79, 75, 317.8276240, -1.2412612),
            ]

            for target_name, nspax_x, nspax_y, ra_center, dec_center in cube_sizes:
                if target == target_name:
                    spec3_params['cube_build'].update({
                        'nspax_x': nspax_x,
                        'nspax_y': nspax_y,
                        'ra_center': ra_center,
                        'dec_center': dec_center,
                    })
                    break
            if target != 'SUNBURST':
                spec3_params['cube_build']['offset_file'] = offsetfile
                            ###############################################
            apply_pipeline_parameters(spec3, spec3_params)
            if target == 'SUNBURST':
                for i,asn in enumerate(asnlist):
                    ##### COMMENTED ONLY FOR ONE RUN - ADD BACK IN FOR NEXT PRODUCTION VERSION
                    #if i == 0:
                    #   # P1
                    #   spec3.cube_build.nspax_x = 67
                    #   spec3.cube_build.nspax_y = 61
                    #   spec3.cube_build.ra_center  = 237.5198779
                    #   spec3.cube_build.dec_center = -78.1830012
                    #   spec3.cube_build.offset_file = offsetfileP1
                    #if i == 1:
                    #   # P2+P3
                    #   spec3.cube_build.nspax_x = 65
                    #   spec3.cube_build.nspax_y = 75
                    #   spec3.cube_build.ra_center  = 237.5008791
                    #   spec3.cube_build.dec_center = -78.1864364
                    #   spec3.cube_build.offset_file = offsetfileP23
                    run_jwst_spec3(spec3, asn, fs_background_context=fs_background_context)
                    # run bg subtraction:
                    if run_bgsub:
                        do_bgsub_step(target, output_path, folders_L3, lev3asnnameP1)
                        do_bgsub_step(target, output_path, folders_L3, lev3asnnameP23)
            else:
                run_jwst_spec3(spec3, asnfile, fs_background_context=fs_background_context)
                # run bg subtraction:
                if run_bgsub:
                    do_bgsub_step(target, output_path, folders_L3, lev3asnname)
                print(f'Done res: {res}')

        if target == 'SGAS1110': # handle wopr:
            calfiles2 = glob.glob(output_path + folders_L2b[1] + 'jw03843005*cal.fits') # wopr only = obs 005
            if not calfiles2:
                print(
                    'Skipping WOPR-only Spec3 processing: no files matched '
                    f'{os.path.join(output_path, folders_L2b[1], "jw03843005*cal.fits")}'
                )
            for res in reslist if calfiles2 else ():
                print(f'Starting wopr-only res: {res}')
                fold = folders_L3[0]
                asnfile = os.path.join(output_path, fold, 'L3asn.json')
                res_str = str(res).split('.')[-1]
                lev3asnname = 'Level3_' + target + '_NOBG_NIRCAMALIGN_WOPRONLY_XY0p'+res_str
                writel3asn(calfiles2, None, asnfile, lev3asnname)
                offsetfile2 = os.path.join(output_path, fold, 'offsets_wopr.asdf')
                make_offset_file(target, calfiles2, offsetfile2)
                spec3 = Spec3Pipeline()
                spec3_params = deepcopy(spec3_param_nested_dict)
                spec3_params['output_dir'] = output_path + fold
                spec3_params['cube_build'].update({
                    'scalexy': res,
                    'nspax_x': 59,
                    'nspax_y': 79,
                    'ra_center': 167.5832686,
                    'dec_center': 64.9974530,
                    'offset_file': offsetfile2,
                })
                apply_pipeline_parameters(spec3, spec3_params)
                run_jwst_spec3(spec3, asnfile, fs_background_context=fs_background_context)
                # run bg subtraction:
                if run_bgsub:
                    do_bgsub_step(target, output_path, folders_L3, lev3asnname, special=True)
                print(f'Done wopr-only res: {res}')

        print(f'Done Spec3 Pipeline for {target}')
                    # and now, run spec3 cube building with non-linear prism wavelength solutions:
    if runspec3_PRISM:
        # get calfiles for prism only:
        calfiles_prism = []
        for file in calfiles:
            with fits.open(file) as hdu:
                if hdu[0].header['GRATING'] == 'PRISM':
                    calfiles_prism.append(file)
                    # print(calfiles_prism)
                    asnfile = os.path.join(output_path, fold, 'L3PRISMasn.json')
                    reslist = [0.1]#, 0.03]
        for res in reslist:
            print(f'Starting non-linear prism, res {res}')
            res_str = str(res).split('.')[-1]
            lev3asnname = 'Level3_' + target + '_NOBG_MULTICUBE_XY0p'+res_str
            writel3asn(calfiles_prism, None, asnfile, lev3asnname)
            spec3 = Spec3Pipeline()
            spec3_params = deepcopy(spec3_param_nested_dict)
            spec3_params['output_dir'] = output_path + fold
            spec3_params['cube_build'].update({
                'coord_system': 'ifualign',
                'scalexy': res,
                'output_type': 'multi',
            })
            apply_pipeline_parameters(spec3, spec3_params)
            run_jwst_spec3(spec3, asnfile, fs_background_context=fs_background_context)
            print(f'Done res {res}')





###############################################
## HELPER FUNCTIONS FOR RUNNING THE PIPELINE ##
###############################################



def make_offset_file(target, calfiles, offsetfile):
    ra_offsets  = []
    dec_offsets = []
    filelist    = []
    if target == 'COSMICEYE':
        prism_dra  = 0.04427999992913101
        prism_ddec = 0.13320000000023313
        g235m_dra  = -0.016199999959098932
        g235m_ddec = -0.16164000000005174
    if target == 'SGAS1429':
        prism_dra  = 0.0748
        prism_ddec = 0.1256
        g235m_dra  = 0.0748
        g235m_ddec = 0.1256 
    if target == 'SGAS1110':
        prism_dra  = 0.4 - 0.2
        prism_ddec = 0.01368
        g235m_dra  = 0.4 - 0.2
        g235m_ddec = 0.01368
        g140h_dra  = 0.11 - 0.05
        g140h_ddec = -0.14
    if target == 'SGAS1527':
        prism_dra  = 0.154
        prism_ddec = 0.065
        g235m_dra  = 0.104 
        g235m_ddec = 0.103
    if target == 'SGAS1050':
        prism_dra  = 0.09
        prism_ddec = 0.1184
        g235m_dra  = 0.084
        g235m_ddec = 0.1116
    if target == 'SGAS2111':
        prism_dra  = -0.039
        prism_ddec = -0.134
        g235m_dra  = -0.039
        g235m_ddec = -0.134
    if target == 'SUNBURST':
        g235m_dra  = -1.25#6.37
        g235m_ddec = 0.48
        g140h_dra  = -1.25#6.37
        g140h_ddec = 0.48
        #print(calfiles)
    for file in calfiles:
        with fits.open(file) as hdu:
            head = hdu[0].header.copy()
        grating = head['GRATING']
        if grating == 'PRISM':
            ra_offsets.append(prism_dra)
            dec_offsets.append(prism_ddec)
        if grating == 'G235M':
            ra_offsets.append(g235m_dra)
            dec_offsets.append(g235m_ddec)
        if grating == 'G140H':
            ra_offsets.append(g140h_dra)
            dec_offsets.append(g140h_ddec)
        if grating == 'G235H':
            ra_offsets.append(g235m_dra) # use g235m also for g235h - they're close enough by eye
            dec_offsets.append(g235m_ddec)
        if grating in ('PRISM', 'G235M', 'G140H', 'G235H'):
            filelist.append(os.path.basename(file))
    tree = {
        "units": str(u.arcsec),
        "filename":filelist,
        "raoffset": ra_offsets,
        "decoffset": dec_offsets
    }
    with asdf.AsdfFile(tree) as af:
        af.write_to(offsetfile)


def cut_cal(infile, outfile, max_threshold=20, min_threshold=-1):
    hdu=fits.open(infile)
    sci=hdu['SCI'].data
    dq=hdu['DQ'].data

    dnubit=dqflags.interpret_bit_flags('DO_NOT_USE', mnemonic_map=datamodels.dqflags.pixel)
    indx=np.where((dq & dnubit) != 0)
    sci[indx]=np.nan

    indx=np.where((sci > max_threshold) | (sci < min_threshold))
    sci[indx]=np.nan
    dq[indx] = np.bitwise_or(dq[indx], dnubit)

    hdu['SCI'].data=sci
    hdu.writeto(outfile, overwrite=True)



def run_clean_step(file, clean_dir, expand_flat=False):
    DO_NOT_USE = datamodels.dqflags.pixel["DO_NOT_USE"]
    NON_SCIENCE= datamodels.dqflags.pixel["NON_SCIENCE"]
    NO_SAT_CHECK = datamodels.dqflags.pixel["NO_SAT_CHECK"] # 2^21 = 2097152
    UNRELIABLE_FLAT = datamodels.dqflags.pixel["UNRELIABLE_FLAT"] # 2^25 = 33554432
    OTHER_BAD_PIXEL = datamodels.dqflags.pixel['OTHER_BAD_PIXEL'] # 2^30 = 1073741824
    TELEGRAPH_PIXEL = datamodels.dqflags.pixel['TELEGRAPH'] # 2^15 = 32768
    MSA_FAILED_OPEN = datamodels.dqflags.pixel['MSA_FAILED_OPEN'] # 2^29 = 536870912
    FLUX_ESTIMATED = datamodels.dqflags.pixel['FLUX_ESTIMATED'] # 2^28 = 268435456
    UNRELIABLE_DARK = datamodels.dqflags.pixel['UNRELIABLE_DARK'] # 2^23 = 8388608

    filename = os.path.basename(file)
    #filename = filename.replace('cal2','cal3') # don't update the names for this run, to save some disk space

    new_file = clean_dir + filename  # write to a different directory to keep things straight
    test_file = filename.replace('.fits','test.fits') # this is just for testing and looking at where the new bad pixels have 
    # been flagged
    new_test_file = clean_dir + test_file
    print('test file', new_test_file)

    print('new file', new_file)
    input_cal = datamodels.IFUImageModel(file)
    input_test = input_cal.copy()

    non_science = np.bitwise_and(input_cal.dq, NON_SCIENCE).astype(bool)
    bad = np.bitwise_and(input_cal.dq, DO_NOT_USE).astype(bool)
    num_science = np.where(~non_science & ~bad)
    num_science = len(num_science[0])
    print('number of good science pixels at the start', num_science)
    loc_non_science = np.where(np.bitwise_and(input_cal.dq, NON_SCIENCE).astype(bool))

    data1 = input_cal.data
    dq1 = input_cal.dq
    dq1_donotuse = np.where(np.bitwise_and(dq1, DO_NOT_USE).astype(bool))
    dq_test =  dq1.copy() * 0 # initialize to 0 
    dq_test[dq1_donotuse] = 1 # set up bad pixels
    dq_test[loc_non_science] = 1 

    uflat = np.bitwise_and(dq1, UNRELIABLE_FLAT).astype(bool)
    bad =  np.bitwise_and(dq1, DO_NOT_USE).astype(bool)
    non_science =  np.bitwise_and(dq1, NON_SCIENCE).astype(bool)
    test1 = np.where( uflat & ~bad & ~non_science)
    num = len(test1[0])

    # flag new unreliable flat 
    dq_test[test1] = 3  
    ##

    if num > 0:
        print('Number of pixels with UNREIABLE_FLAT but no DO_NOT_USE', num)
        print('% valid pixels',(num/num_science)* 100)
        input_cal.dq[test1] = np.bitwise_or(input_cal.dq[test1], datamodels.dqflags.pixel['DO_NOT_USE'])
        input_cal.data[test1] = np.nan


    # NO_SAT_CHECK
    data2 = input_cal.data
    dq2 = input_cal.dq

    no_sat = np.bitwise_and(dq2, NO_SAT_CHECK).astype(bool)
    bad =  np.bitwise_and(dq2, DO_NOT_USE).astype(bool)
    non_science =  np.bitwise_and(dq2, NON_SCIENCE).astype(bool) # check if it is a NON-Science pixel
    test2 = np.where( no_sat & ~bad & ~non_science)
    num = len(test2[0])

    # set test DQ
    dq_test[test2] = 5
    ##

    if num > 0:
        print('Number of pixels with NO_SAT_CHECK but no DO_NOT_USE ', num)
        print('% valid pixels',(num/num_science)* 100)
        input_cal.dq[test2] = np.bitwise_or(input_cal.dq[test2], datamodels.dqflags.pixel['DO_NOT_USE']) 
        input_cal.data[test2] = np.nan


    # OTHER_BAD_PIXEL 
    data3 = input_cal.data
    dq3 = input_cal.dq

    other_bad = np.bitwise_and(dq3, OTHER_BAD_PIXEL).astype(bool)
    bad =  np.bitwise_and(dq3, DO_NOT_USE).astype(bool)
    non_science =  np.bitwise_and(dq3, NON_SCIENCE).astype(bool)
    test3 = np.where( other_bad & ~bad & ~non_science)
    num = len(test3[0])

    # set test DQ
    dq_test[test3] = 7
    ##


    if num > 0:
        print('Number of pixels with OTHER_BAD_PIXEL but not DO_NOT_USE', num)
        print('% valid pixels',(num/num_science)* 100)
        input_cal.dq[test3] = np.bitwise_or(input_cal.dq[test3], datamodels.dqflags.pixel['DO_NOT_USE'])
        input_cal.data[test3] = np.nan

    # TELEGRAPH Pixel
    data4 = input_cal.data
    dq4 = input_cal.dq

    # set test DQ
    tp = np.bitwise_and(dq4, TELEGRAPH_PIXEL).astype(bool)
    bad =  np.bitwise_and(dq4, DO_NOT_USE).astype(bool)
    non_science =  np.bitwise_and(dq4, NON_SCIENCE).astype(bool)
    test4 = np.where( tp & ~bad & ~non_science)
    num = len(test4[0])

    #
    dq_test[test4] = 9
    ##


    if num > 0:  
        print('Number of pixels with Random Telegraph  but no DO_NOT_USE', num)
        print('% valid pixels',(num/num_science)* 100)
        input_cal.dq[test4] = np.bitwise_or(input_cal.dq[test4], datamodels.dqflags.pixel['DO_NOT_USE'])
        input_cal.data[test4] = np.nan


    # MSA_FAILED_OPEN Pixel
    data5 = input_cal.data
    dq5 = input_cal.dq

    # set test DQ
    msa = np.bitwise_and(dq5, MSA_FAILED_OPEN).astype(bool)
    bad =  np.bitwise_and(dq5, DO_NOT_USE).astype(bool)
    non_science =  np.bitwise_and(dq5, NON_SCIENCE).astype(bool)
    test5 = np.where( msa & ~bad & ~non_science)
    num = len(test5[0])

    #
    dq_test[test5] = 11
    ##


    if num > 0:  
        print('Number of pixels with Failed Open Shutter but no DO_NOT_USE', num)
        print('% valid pixels',(num/num_science)* 100)
        input_cal.dq[test5] = np.bitwise_or(input_cal.dq[test5], datamodels.dqflags.pixel['DO_NOT_USE'])
        input_cal.data[test5] = np.nan


    # FLUX_ESTIMATED Pixel
    data6 = input_cal.data
    dq6 = input_cal.dq

    # set test DQ
    fe = np.bitwise_and(dq6, FLUX_ESTIMATED).astype(bool)
    bad =  np.bitwise_and(dq6, DO_NOT_USE).astype(bool)
    non_science =  np.bitwise_and(dq6, NON_SCIENCE).astype(bool)
    test6 = np.where( fe & ~bad & ~non_science)
    num = len(test6[0])

    #
    dq_test[test6] = 13
    ##


    if num > 0:  
        print('Number of pixels with Flux Estimated  but no DO_NOT_USE', num)
        print('% valid pixels',(num/num_science)* 100)
        input_cal.dq[test6] = np.bitwise_or(input_cal.dq[test6], datamodels.dqflags.pixel['DO_NOT_USE'])
        input_cal.data[test6] = np.nan


    # UNRELIABLE_DARK Pixel
    data7 = input_cal.data
    dq7 = input_cal.dq

    # set test DQ
    ud = np.bitwise_and(dq7, UNRELIABLE_DARK).astype(bool)
    bad =  np.bitwise_and(dq7, DO_NOT_USE).astype(bool)
    non_science =  np.bitwise_and(dq7, NON_SCIENCE).astype(bool)
    test7 = np.where( ud & ~bad & ~non_science)
    num = len(test7[0])

    #
    dq_test[test7] = 14
    ##


    if num > 0:  
        print('Number of pixels with Unreliable Dark but no DO_NOT_USE', num)
        print('% valid pixels',(num/num_science)* 100)
        input_cal.dq[test7] = np.bitwise_or(input_cal.dq[test7], datamodels.dqflags.pixel['DO_NOT_USE'])
        input_cal.data[test7] = np.nan


    # This one may not be need. You should check
    # now expand the unrelaible_flat flag to be 1 pixel more along the edge of the slices
    #expand_flat = True
    if expand_flat:
        dq_expand = input_cal.dq
        uflat = np.where(np.bitwise_and(dq_expand, UNRELIABLE_FLAT).astype(bool))
        nflat = len(uflat[0])
        # loop over the pixels with UNRELIABLE FLAT set. Check y+1, y-1 (not sure which edge of the slice we
        # on) and then these pixels to UNRELIABLE_FLAT
        print('Looping over ', nflat)

        for i in range (nflat):
            ix = uflat[1][i]
            iy = uflat[0][i]
            input_cal.dq[iy+1, ix] = np.bitwise_or(input_cal.dq[iy+1,ix], datamodels.dqflags.pixel['DO_NOT_USE'])
            input_cal.dq[iy+1, ix] = np.bitwise_or(input_cal.dq[iy+1,ix], datamodels.dqflags.pixel['UNRELIABLE_FLAT'])
                    
            input_cal.dq[iy-1, ix] = np.bitwise_or(input_cal.dq[iy-1,ix], datamodels.dqflags.pixel['DO_NOT_USE'])
            input_cal.dq[iy-1, ix] = np.bitwise_or(input_cal.dq[iy-1,ix], datamodels.dqflags.pixel['UNRELIABLE_FLAT'])
                    
            input_cal.dq[iy-2, ix] = np.bitwise_or(input_cal.dq[iy-2,ix], datamodels.dqflags.pixel['DO_NOT_USE'])
            input_cal.dq[iy-2, ix] = np.bitwise_or(input_cal.dq[iy-2,ix], datamodels.dqflags.pixel['UNRELIABLE_FLAT'])
                    
            input_cal.dq[iy+2, ix] = np.bitwise_or(input_cal.dq[iy+2,ix], datamodels.dqflags.pixel['DO_NOT_USE'])
            input_cal.dq[iy+2, ix] = np.bitwise_or(input_cal.dq[iy+2,ix], datamodels.dqflags.pixel['UNRELIABLE_FLAT'])
                    

    input_cal.save(new_file)
    input_test.dq = dq_test
    #input_test.save(new_test_file) # you can view the DQ plane in DS9 and easily see additional pixels that are flagged as bad
    print(test_file)




# Moved 2026-11-19; keep this import for existing pipeline callers.
from nirspec_ninja.subtract_background.subtraction import exp_bg_sub


def do_bgsub_step(target, output_path, folders_L3, lev3asnname, special=False):
    cube_suffixes = {
        'SGAS1110': ('_g140h-f100lp_s3d.fits', '_g235h-f170lp_s3d.fits',
                     '_g235m-f170lp_s3d.fits'),
        'SGAS2111': ('_g235m-f170lp_s3d.fits',),
        'SGAS1050': ('_g235m-f170lp_s3d.fits',),
        'SGAS1429': ('_g235m-f170lp_s3d.fits',),
        'SGAS1527': ('_g235m-f170lp_s3d.fits',),
        'COSMIC.EYE': ('_g235m-f170lp_s3d.fits',),
        'COSMICEYE': ('_g235m-f170lp_s3d.fits',),
        'SGAS1723': ('_g140h-f100lp_s3d.fits', '_g395h-f290lp_s3d.fits'),
        'SGAS1226': ('_g235h-f170lp_s3d.fits',),
        'SPT0418-47': ('_g395m-f290lp_s3d.fits',),
        'SPT2147-50': ('_g395m-f290lp_s3d.fits',),
        'SPARKLER': ('_g140m-f070lp_s3d.fits',),
        'SUNBURST': ('_g140h-f100lp_s3d.fits', '_g235h-f170lp_s3d.fits'),
    }

    if target not in cube_suffixes:
        return

    expbg_file = os.path.join(dir_bkgfiles, target + '_background.txt')

    suffixes = cube_suffixes[target]
    if target == 'SGAS1110' and special:
        suffixes = ('_g235h-f170lp_s3d.fits',)

    for suffix in suffixes:
        cubefile = os.path.join(output_path, folders_L3[0], lev3asnname + suffix)
        outfile = cubefile.replace('NOBG', 'BGSUB')
        exp_bg_sub(cubefile, expbg_file, outfile)


