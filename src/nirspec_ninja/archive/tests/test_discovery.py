"""Public mission discovery preserves coverage and CAOM target directories."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from astropy.table import Table

from nirspec_ninja.archive import discovery
from nirspec_ninja.archive import MAST_download_PID as pid


def exposures():
    return Table({
        "fileSetName": [f"jw04125001001_02101_{i:05d}" for i in range(1, 7)],
        "detector": ["NRS1", "NRS2", "NRS1", "NRS2", "NRS1", "MIRIMAGE"],
        "exp_type": ["NRS_MSASPEC", "NRS_MSASPEC", "NRS_IFU",
                     "NRS_FIXEDSLIT", "NRS_BRIGHTOBJ", "MIR_IMAGE"],
        "program": [4125]*6, "observtn": [1]*6,
    })


class DiscoveryTests(unittest.TestCase):
    def test_public_modes_detectors_and_other_instruments(self):
        observations = Table({"target_name": ["Alpha Centauri"]})
        for instrument, count in [("nirspec", 5), ("miri", 1), ("all", 6)]:
            with self.subTest(instrument=instrument), \
                    patch.object(discovery, "query_program_exposures", return_value=exposures()) as query, \
                    patch.object(discovery, "add_cloud_locations_and_sizes", side_effect=lambda t: t):
                products = pid.public_mission_products(4125, instrument, observations)
                self.assertEqual(len(products), count)
                self.assertEqual(query.call_args.args, (4125, instrument))
                self.assertEqual(set(products["target_name"]), {"Alpha Centauri"})
                self.assertTrue(all(str(x).endswith("_uncal.fits") for x in products["productFilename"]))

    def test_distinct_observation_targets_keep_their_names(self):
        observations = Table({"obs_id": ["jw04125-o001_s001", "jw04125-o002_s002"],
                              "target_name": ["Alpha", "Beta"]})
        rows = exposures()[:2]
        rows["observtn"] = [1, 2]
        with patch.object(discovery, "query_program_exposures", return_value=rows), \
                patch.object(discovery, "add_cloud_locations_and_sizes", side_effect=lambda t: t):
            products = pid.public_mission_products(4125, "nirspec", observations)
        self.assertEqual(list(products["target_name"]), ["Alpha", "Beta"])

    def test_ambiguous_targets_cross_observation_and_custom_modes_use_caom(self):
        cases = [
            ("nirspec", Table({"obs_id": ["jw04125-c1001", "jw04125-o002_s002"],
                                "target_name": ["Alpha", "Beta"]})),
            ("NIRSPEC/SLIT", Table({"target_name": ["Alpha"]})),
        ]
        with patch.object(discovery, "query_program_exposures") as query:
            for instrument, observations in cases:
                self.assertIsNone(pid.public_mission_products(4125, instrument, observations))
            query.assert_not_called()

    def test_public_download_uses_mission_without_product_lists(self):
        observations = Table({"target_name": ["Alpha Centauri"]})
        with tempfile.TemporaryDirectory() as directory, \
                patch.object(pid.Observations, "query_criteria", return_value=observations), \
                patch.object(pid.Observations, "get_product_list", side_effect=AssertionError("CAOM product lookup")), \
                patch.object(discovery, "query_program_exposures", return_value=exposures()), \
                patch.object(discovery, "add_cloud_locations_and_sizes", side_effect=lambda t: t), \
                patch.object(pid, "download_flat", return_value=5) as download:
            pid.download_pid(4125, "AWS", "nirspec", Path(directory))
            products, path, source = download.call_args.args
            self.assertEqual(len(products), 5)
            self.assertEqual(path.name, "PID04125")
            self.assertEqual(pid.safe_target_directory_name(products["target_name"][0]), "Alpha_Centauri")

    def test_authenticated_download_retains_private_caom_products(self):
        observations = Table({"obsid": [123], "target_name": ["Private target"]})
        products = Table({"parent_obsid": [123], "productFilename": ["private_uncal.fits"], "calib_level": [1]})
        with patch.object(pid.Observations, "query_criteria", return_value=observations), \
                patch.object(pid, "get_products", return_value=products), \
                patch.object(discovery, "query_program_exposures", side_effect=AssertionError("Public-only query")), \
                patch.object(pid, "download_flat", return_value=1) as download:
            pid.download_pid(4125, "MAST", "all", Path("unused"), authenticated=True)
        self.assertEqual(download.call_args.args[0]["target_name"][0], "Private target")

    def test_pagination_rejects_duplicate_detector_rows(self):
        class Client:
            def query_criteria(self, count_only=False, **kwargs):
                if count_only:
                    return 2
                return Table({"fileSetName": ["same", "same"], "detector": ["NRS1", "NRS1"]})
        with self.assertRaisesRegex(RuntimeError, "Duplicate"):
            discovery.query_jwst_exposures({}, client=Client())

    def test_size_lookup_rejects_misaligned_paths(self):
        products = discovery.exposures_to_products(exposures()[:2])
        with self.assertRaisesRegex(RuntimeError, "path count"):
            discovery.add_cloud_locations_and_sizes(products, path_lookup=lambda *a, **kw: ["one"])

    def test_unrecognized_exposure_types_preserve_caom_coverage(self):
        rows = exposures()
        rows["exp_type"][0] = "UNKNOWN"
        with patch.object(discovery, "query_program_exposures", return_value=rows):
            self.assertIsNone(pid.public_mission_products(
                4125, "nirspec", Table({"target_name": ["Alpha"]})))

    def test_empty_mission_result_is_valid_and_does_not_lookup_sizes(self):
        with patch.object(discovery, "query_program_exposures", return_value=exposures()[:0]), \
                patch.object(discovery, "add_cloud_locations_and_sizes") as sizes:
            self.assertEqual(len(pid.public_mission_products(
                4125, "nirspec", Table({"target_name": ["Alpha"]}))), 0)
            sizes.assert_not_called()


if __name__ == "__main__":
    unittest.main()
