"""Install optional native-CAL rejection before background Spec3 outliers/resampling.

The pipeline saves its standard combined CAL before this hook. Only deep-copied
working models are flagged; all original association members remain in use.
"""
from pathlib import Path
import json


def install_background_nod_hook(pipeline, output_dir):
    """Return owned working containers for the caller to close after Spec3."""
    from jwst.datamodels import SourceModelContainer
    from nirspec_ninja.fixed_slit.background_cal_artifacts import prepare_background_container
    from nirspec_ninja.fixed_slit.cal_artifacts import json_safe

    # Replacement/oversampling would change which native samples are excluded.
    # Explicit skip values also prevent parameter references enabling these steps.
    pipeline.pixel_replace.skip = True
    pipeline.adaptive_trace_model.skip = True
    original_run = pipeline.outlier_detection.run
    owned = []
    outdir = Path(output_dir)
    inputs = outdir / '_background_nod_inputs'

    def flag_then_run(container, *args, **kwargs):
        working, report = prepare_background_container(container)
        owned.append(working)
        product = Path(str(pipeline.output_file)).name
        inputs.mkdir(parents=True, exist_ok=True)
        names = [m.meta.filename for m in working]
        saved = []
        if isinstance(working, SourceModelContainer):
            path = inputs / f'{product}_background_nod_cal.fits'
            working.save(str(path))
            saved.append(str(path.resolve()))
        else:
            for index, model in enumerate(working):
                path = inputs / f'{product}_member{index:04d}_background_nod_cal.fits'
                model.save(str(path))
                saved.append(str(path.resolve()))
        for model, name in zip(working, names, strict=True):
            model.meta.filename = name
        standard_cal = outdir / f'{product}_cal.fits'
        report.update(working_cal_files=saved, association_members_unchanged=True,
                      standard_cal_file=str(standard_cal.resolve()) if standard_cal.is_file() else None,
                      standard_cal_saved_before_flags=standard_cal.is_file(), pixel_replace_skip=True,
                      adaptive_trace_model_skip=True)
        path = outdir / f'{product}_background_nod_artifacts.json'
        path.write_text(json.dumps(json_safe(report), indent=2, allow_nan=False) + '\n')
        # The original configured outlier step still runs (or explicitly skips).
        return original_run(working, *args, **kwargs)

    pipeline.outlier_detection.run = flag_then_run
    return owned
