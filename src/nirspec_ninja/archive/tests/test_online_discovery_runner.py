"""Exercise online-runner routing and reference reuse without any network."""
import argparse
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from astropy.table import Table
from astroquery.mast.observations import ObservationsClass
from nirspec_ninja.archive import discovery

ROOT = Path(__file__).resolve().parents[4]
spec = importlib.util.spec_from_file_location("online_discovery_test_runner", ROOT / "scripts/test_archive_discovery_online.py")
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


class OnlineRunnerTests(unittest.TestCase):
    def run_case(self, wrong_target=False):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            output = root / "output"
            output.mkdir()
            baseline = root / "baseline"
            case = baseline / "01_4125_nirspec"
            case.mkdir(parents=True)
            observations = Table({"obsid": [123, 124],
                                  "obs_id": ["jw04125-o001_t001", "jw04125-o001_t002"],
                                  "target_name": ["Alpha", "Beta"]})
            observations.write(case / "caom_sample.ecsv")
            rows = Table({"fileSetName": ["jw04125001001_02101_00001", "jw04125001001_04101_00001"],
                          "detector": ["NRS1", "NRS2"], "exp_type": ["NRS_IFU"]*2,
                          "program": [4125]*2, "observtn": [1]*2,
                          "targprop": ["Alpha", "Beta"], "targname": ["catalog"]*2})
            products = discovery.exposures_to_products(rows)
            products["parent_obsid"] = [123, 124]
            products["target_name"] = ["Beta" if wrong_target else "Alpha", "Beta"]
            products.write(case / "reference_01.ecsv")
            args = argparse.Namespace(worker="4125:nirspec", output=output,
                                      reference_run=baseline, sample_observations=6, head_files=3)
            with patch.object(ObservationsClass, "query_criteria", return_value=observations), \
                    patch.object(ObservationsClass, "get_product_list", side_effect=AssertionError("Repeated CAOM product query")), \
                    patch.object(discovery, "query_program_exposures", return_value=rows), \
                    patch.object(discovery, "get_cloud_paths", side_effect=lambda uris, **kw: ["jwst/public/a.fits"]*len(uris)), \
                    patch.object(discovery, "_head_size", return_value=6):
                runner.worker(args)
            result = json.loads((output / "summary.json").read_text())
            runner.report(output, [result])
            self.assertIn(str(case), (output / "report.md").read_text())
            return result

    def test_saved_reference_tests_live_production_mapping_without_product_queries(self):
        result = self.run_case()
        self.assertEqual(result["status"], "pass")
        self.assertEqual(result["production_route"], "mission")
        self.assertEqual(result["missing_from_mission"], [])
        self.assertEqual(result["target_directory_mismatches"], [])
        self.assertEqual(result["aws_files_checked"], 2)

    def test_directory_disagreement_fails_the_online_check(self):
        result = self.run_case(wrong_target=True)
        self.assertEqual(result["status"], "fail")
        self.assertEqual(len(result["target_directory_mismatches"]), 1)
