"""Preserve CAOM directory names when observation-level targets are ambiguous."""
import unittest
from unittest.mock import patch
from astropy.table import Table, MaskedColumn
from nirspec_ninja.archive import discovery
from nirspec_ninja.archive import MAST_download_PID as pid


class TargetResolutionTests(unittest.TestCase):
    def observations(self):
        return Table({"obs_id": ["jw03843-o002_t001", "jw03843-o002_t002"],
                      "target_name": ["SGAS-POS1", "SGAS-POS2"]})

    def exposures(self):
        return Table({"fileSetName": ["jw03843002001_02101_00001", "jw03843002001_04101_00001"],
                      "detector": ["NRS1", "NRS2"], "exp_type": ["NRS_IFU"]*2,
                      "program": [3843]*2, "observtn": [2]*2,
                      "targprop": ["SGAS-POS1", "SGAS-POS2"], "targname": ["SGAS", "SGAS"]})

    def test_exact_names_resolve_two_targets_within_one_observation(self):
        self.assertEqual(pid.resolve_mission_targets(self.exposures(), self.observations()),
                         ["SGAS-POS1", "SGAS-POS2"])

    def test_catalog_name_can_match_but_conflicting_names_cannot(self):
        rows = self.exposures()[:1]
        rows["targprop"][0] = "alias"
        rows["targname"] = ["SGAS-POS1"]
        self.assertEqual(pid.resolve_mission_targets(rows, self.observations()), ["SGAS-POS1"])
        rows["targprop"][0] = "SGAS-POS2"
        self.assertIsNone(pid.resolve_mission_targets(rows, self.observations()))

    def test_missing_masked_and_nearly_matching_names_do_not_guess(self):
        rows = self.exposures()
        rows["targprop"] = MaskedColumn(["SGAS-POS1", "SGAS-POS2"], mask=[True, False])
        self.assertIsNone(pid.resolve_mission_targets(rows, self.observations()))
        rows = self.exposures()
        rows["targprop"][0] = "sgas-pos1"
        self.assertIsNone(pid.resolve_mission_targets(rows, self.observations()))
        rows.remove_columns(["targprop", "targname"])
        self.assertIsNone(pid.resolve_mission_targets(rows, self.observations()))

    def test_names_are_scoped_to_program_and_observation(self):
        rows = self.exposures()
        rows["observtn"] = [9, 9]
        self.assertIsNone(pid.resolve_mission_targets(rows, self.observations()))

    def test_public_discovery_resolves_ambiguity_without_caom_products(self):
        with patch.object(discovery, "query_program_exposures", return_value=self.exposures()), \
                patch.object(discovery, "add_cloud_locations_and_sizes", side_effect=lambda t: t), \
                patch.object(pid, "get_products", side_effect=AssertionError("product lookup")):
            products = pid.public_mission_products(3843, "nirspec", self.observations())
        self.assertEqual(list(products["target_name"]), ["SGAS-POS1", "SGAS-POS2"])
        self.assertNotIn("targprop", products.colnames)
        self.assertNotIn("targname", products.colnames)

    def test_unresolved_ambiguity_retains_fallback(self):
        rows = self.exposures()
        rows.remove_columns(["targprop", "targname"])
        with patch.object(discovery, "query_program_exposures", return_value=rows), \
                patch.object(discovery, "add_cloud_locations_and_sizes") as sizes:
            self.assertIsNone(pid.public_mission_products(3843, "nirspec", self.observations()))
            sizes.assert_not_called()
