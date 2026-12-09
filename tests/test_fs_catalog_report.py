"""Skip labels distinguish nondetection, positivity, geometry and extraction."""
import importlib.util
import json
from pathlib import Path
import pytest

spec=importlib.util.spec_from_file_location('report',Path(__file__).parents[1]/'scripts/write_fs_catalog_report.py')
report=importlib.util.module_from_spec(spec);spec.loader.exec_module(report)


@pytest.mark.parametrize('status,significance,coverage,expected',[
    ('no_source_anchor',7.,'uncertain','A'),
    ('no_source_anchor',12.,'uncertain','B'),
    (None,12.,'outside','C'),
])
def test_source_detection_skip_categories(tmp_path,status,significance,coverage,expected):
    manifest=tmp_path/'source.json'
    manifest.write_text(json.dumps(dict(status=status,groups=[dict(trace=dict(significance=significance),coverage=coverage,brightness=-1.)])))
    row=dict(reason='no supported source within a transverse group',cal_preparation=dict(manifest=str(manifest),provenance=dict(settings=dict(threshold=10.))))
    assert report.skip_codes(row)==[expected]


def test_multiple_reasons_include_human_exclusion():
    row=dict(reason="No supported aperture: ['PSF aperture requires a usable, non-boundary spatial-width fit', 'no complete aperture columns with usable background']")
    assert report.skip_codes(row,'Human: too far outside the slit to fit.')==['E','H','I']


def test_unrecognized_reason_is_not_silently_labeled():
    with pytest.raises(ValueError,match='Unmapped skip'):
        report.skip_codes(dict(reason='unexpected condition'))
