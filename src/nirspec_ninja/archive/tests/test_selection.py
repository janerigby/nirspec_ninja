"""Protect scientific selection and PID/target mapping using synthetic tables."""

import contextlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Table, MaskedColumn
import astropy.units as u

from nirspec_ninja.archive import MAST_download_PID as pid
from nirspec_ninja.archive import MAST_query_large_nirspec_datasets as query
from nirspec_ninja.archive.tests.helpers import NAME


class SelectionTests(unittest.TestCase):
    def setUp(self):
        stack = contextlib.ExitStack()
        self.addCleanup(stack.close)
        for key, value in dict(minexptime=500, earliest_release_time=2022.5, mingal_lat=20,
                               myfilter_grating_combo="CLEAR;prism", TARGET_TYPE="EITHER",
                               EXPOSURE_TIME_SCOPE="OBSERVATION", EXCLUDE_MIRROR_GRATING=True,
                               LOOKUP_FILE_SIZES=False).items():
            stack.enter_context(patch.object(query, key, value))

    @staticmethod
    def exposures(latitudes=(60, 60, 60, 60, 10, -60)):
        coords = SkyCoord(l=[0] * len(latitudes) * u.deg, b=list(latitudes) * u.deg,
                          frame="galactic").icrs
        rows = len(latitudes)
        return Table({
            "fileSetName": [f"jw0000{p}001001_02101_0000{e}" for p, e in
                            [(1, 1), (1, 2), (2, 1), (3, 1), (4, 1), (5, 1)]][:rows],
            "detector": ["NRS1"] * rows,
            "exp_type": ["NRS_MSASPEC"] * rows,
            "filter": ["CLEAR"] * rows,
            "nirspec_grating": ["PRISM"] * rows,
            # Program 1 has two 300 s exposures: 600 s per observation.
            "effexptm": [300.0, 300.0, 2001.0, 2001.0, 2001.0, 2001.0][:rows],
            "targ_ra": coords.ra.deg, "targ_dec": coords.dec.deg,
            "targtype": ["FIXED"] * rows,
            "publicReleaseDate": ["2023-01-01T00:00:00", "2023-01-01T00:00:00",
                                  "2023-01-01T00:00:00", "2022-06-01T00:00:00",
                                  "2023-01-01T00:00:00", "2023-01-01T00:00:00"][:rows],
            "program": [1, 1, 2, 3, 4, 5][:rows],
            "observtn": [1] * rows,
        })

    def test_mission_criteria_follow_settings(self):
        criteria = query.mission_query_criteria()
        self.assertEqual(criteria, {"exp_type": ["NRS_MSASPEC", "NRS_IFU"], "filter": "CLEAR",
                                    "nirspec_grating": "PRISM", "productLevel": "1b",
                                    "access": "PUBLIC", "detector": "NRS1"})
        with patch.object(query, "myfilter_grating_combo", "F070LP;G140M"):
            criteria = query.mission_query_criteria()
            self.assertEqual((criteria["filter"], criteria["nirspec_grating"]), ("F070LP", "G140M"))
            self.assertNotIn("detector", criteria)
        for target in ("FIXED", "MOVING"):
            with self.subTest(target=target), patch.object(query, "TARGET_TYPE", target):
                self.assertEqual(query.mission_query_criteria()["targtype"], target)
        with patch.object(query, "TARGET_TYPE", "SOMETIMES"), self.assertRaises(ValueError):
            query.mission_query_criteria()

    def test_scientific_boundaries_and_exposure_time_scope(self):
        expected = {
            "OBSERVATION": ["jw00001001001_02101_00001_nrs1_uncal.fits",
                            "jw00001001001_02101_00002_nrs1_uncal.fits",
                            "jw00002001001_02101_00001_nrs1_uncal.fits",
                            "jw00005001001_02101_00001_nrs1_uncal.fits"],
            "EXPOSURE": ["jw00002001001_02101_00001_nrs1_uncal.fits",
                         "jw00005001001_02101_00001_nrs1_uncal.fits"],
        }
        for scope, names in expected.items():
            with self.subTest(scope=scope), tempfile.TemporaryDirectory() as directory, \
                    patch.object(query, "EXPOSURE_TIME_SCOPE", scope), \
                    patch.object(query, "FINAL_PRODUCT_MANIFEST", str(Path(directory) / "final.ecsv")), \
                    patch.object(query, "query_jwst_exposures", return_value=self.exposures()) as archive:
                selected = query.query_and_select_products(workers=2)
                self.assertEqual(archive.call_args.args[0]["detector"], "NRS1")
                self.assertEqual(list(selected["productFilename"]), names)
                self.assertEqual(list(selected["dataURI"]), [f"mast:JWST/product/{n}" for n in names])
                self.assertTrue(all(selected["obs_collection"] == "JWST"))
                saved = query.read_final_product_manifest()
                self.assertEqual(list(saved["productFilename"]), names)
                self.assertEqual(saved.meta["filter_grating"], "CLEAR;prism")

    def test_latitude_boundary_is_strict(self):
        exposures = self.exposures(latitudes=(60,))[:1]
        exposures["effexptm"] = [2001.0]
        boundary = abs(SkyCoord(ra=exposures["targ_ra"] * u.deg,
                                dec=exposures["targ_dec"] * u.deg).galactic.b[0].deg)
        with patch.object(query, "mingal_lat", boundary), \
                patch.object(query, "query_jwst_exposures", return_value=exposures), \
                patch.object(query, "write_final_product_manifest") as manifest:
            self.assertIsNone(query.query_and_select_products())
            manifest.assert_not_called()

    def test_empty_selection_writes_no_manifest(self):
        with patch.object(query, "query_jwst_exposures", return_value=self.exposures()[:0]), \
                patch.object(query, "write_final_product_manifest") as manifest:
            self.assertIsNone(query.query_and_select_products())
            manifest.assert_not_called()

    def test_cloud_locations_and_sizes(self):
        products = query.exposures_to_products(self.exposures()[:3])
        paths = ["jwst/public/a.fits", None, "jwst/public/c.fits"]
        with patch.object(query, "get_cloud_paths", return_value=paths), \
                patch.object(query, "_head_size", side_effect=lambda url: 6 if url.endswith("a.fits") else None):
            products = query.add_cloud_locations_and_sizes(products, workers=2)
        self.assertEqual(list(products["s3_uri"]), ["s3://stpubdata/jwst/public/a.fits", "",
                                                    "s3://stpubdata/jwst/public/c.fits"])
        self.assertEqual(int(products["size"][0]), 6)
        self.assertEqual(list(np.ma.getmaskarray(products["size"])), [False, True, True])
        self.assertIsNone(query.product_expected_size(products[1:2]))

    def test_missing_product_metadata_fails_clearly(self):
        with self.assertRaisesRegex(RuntimeError, "productSubGroupDescription"):
            query.filter_level1_uncal_products(Table({"calib_level": [1]}))
        with self.assertRaisesRegex(RuntimeError, "filters"):
            query.exclude_mirror_products(Table({"calib_level": [1]}))


class PIDSelectionTests(unittest.TestCase):
    def test_program_and_instrument_criteria(self):
        for instrument, expected in [("nirspec", "NIRSPEC*"), ("miri", "MIRI*"),
                                     ("NIRSPEC/IFU", "NIRSPEC/IFU"), ("all", None)]:
            with self.subTest(instrument=instrument):
                criteria = pid.observation_query_criteria(4125, instrument)
                self.assertEqual(criteria["proposal_id"], "4125")
                self.assertEqual(criteria["obs_collection"], "JWST")
                self.assertEqual(criteria.get("instrument_name"), expected)

    def test_raw_selection_handles_types_and_masks(self):
        table = Table({"productFilename": [NAME, "b_UNCAL.FITS", "c_cal.fits", "d_uncal.fits", "e_uncal.fits"]})
        table["calib_level"] = MaskedColumn(["1", "1.0", "1", "2", "1"], mask=[False, False, False, False, True])
        self.assertEqual(set(pid.select_raw_fits(table)["productFilename"]), {NAME, "b_UNCAL.FITS"})
        with self.assertRaisesRegex(RuntimeError, "calib_level"):
            pid.select_raw_fits(Table({"productFilename": [NAME]}))

    def test_target_join_normalizes_ids_and_rejects_missing_names(self):
        observations = Table({"obsid": [123, 124], "target_name": ["Alpha", "Beta"]})
        products = Table({"parent_obsid": ["123.0", "124"]})
        self.assertEqual(list(pid.add_target_names(products, observations)["target_name"]), ["Alpha", "Beta"])
        self.assertNotIn("target_name", products.colnames)
        for invalid in [Table({"parent_obsid": [999]}),
                        Table({"parent_obsid": MaskedColumn([123], mask=[True])})]:
            with self.subTest(products=invalid), self.assertRaisesRegex(RuntimeError, "Could not match"):
                pid.add_target_names(invalid, observations)
        observations["target_name"] = MaskedColumn(["Alpha", "Beta"], mask=[True, False])
        with self.assertRaisesRegex(RuntimeError, "Could not match"):
            pid.add_target_names(products, observations)
        with self.assertRaisesRegex(RuntimeError, "parent_obsid"):
            pid.add_target_names(Table({"other": [123]}), observations)
