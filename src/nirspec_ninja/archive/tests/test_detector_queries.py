"""Reject fileset grouping as evidence of detector-file completeness."""
import unittest
from unittest.mock import patch
from astropy.table import Table
from nirspec_ninja.archive import discovery
from nirspec_ninja.archive import MAST_query_large_nirspec_datasets as science


class DetectorQueryTests(unittest.TestCase):
    def test_explicit_filters_recover_counterparts_without_inventing_files(self):
        rows = Table({"fileSetName": ["a", "a", "b"],
                      "detector": ["NRS1", "NRS2", "NRS2"]})
        class Client:
            def query_criteria(self, count_only=False, detector=None, limit=5000, offset=0, **kwargs):
                selected = rows[[0, 2]] if detector is None else rows[rows["detector"] == detector]
                return len(selected) if count_only else selected[offset:offset+limit]
        client = Client()
        self.assertEqual(len(discovery.query_jwst_exposures({}, client=client, columns=rows.colnames)), 2)
        recovered = discovery.query_detector_exposures({}, ["NRS1", "NRS2"], client=client,
                                                        columns=rows.colnames, page_size=1)
        self.assertEqual(set(zip(recovered["fileSetName"], recovered["detector"])),
                         {("a", "NRS1"), ("a", "NRS2"), ("b", "NRS2")})

    def test_server_must_honor_detector_filter(self):
        class Client:
            def query_criteria(self, count_only=False, **kwargs):
                return 1 if count_only else Table({"fileSetName": ["a"], "detector": ["NRS2"]})
        with self.assertRaisesRegex(RuntimeError, "different detector"):
            discovery.query_detector_exposures({}, ["NRS1"], client=Client(),
                                                columns=["fileSetName", "detector"])

    def test_instrument_detector_inventory(self):
        for instrument, expected in [("nirspec", {"NRS1", "NRS2"}),
                                     ("miri", {"MIRIMAGE", "MIRIFUSHORT", "MIRIFULONG"}),
                                     ("nircam", {f"NRC{a}{b}" for a in "AB" for b in ("1", "2", "3", "4", "LONG")}),
                                     ("niriss", {"NIS"})]:
            with self.subTest(instrument=instrument), patch.object(discovery, "query_detector_exposures") as query:
                discovery.query_program_exposures(3843, instrument)
                self.assertEqual(set(query.call_args.args[1]), expected)
                self.assertEqual(query.call_args.args[0],
                                 {"program": "3843", "productLevel": "1b", "access": "PUBLIC"})

    def test_gratings_query_both_detectors_but_prism_keeps_nrs1(self):
        with patch.object(discovery, "query_detector_exposures") as query:
            science.query_jwst_exposures({"nirspec_grating": "G235H"})
            self.assertEqual(query.call_args.args[1], ("NRS1", "NRS2"))
        with patch.object(discovery, "query_jwst_exposures") as query:
            science.query_jwst_exposures({"nirspec_grating": "PRISM", "detector": "NRS1"})
            self.assertEqual(query.call_args.args[0]["detector"], "NRS1")
