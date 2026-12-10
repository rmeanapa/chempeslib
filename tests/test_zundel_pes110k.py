"""Check Zundel proton transfer and dissociation against the released PES110K Fortran."""
import importlib.util
import json
import unittest

import numpy as np

import chempeslib
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, SURFACE_GEOMETRY_SYSTEMS, coordinates
from tests.test_chloride_ammonia_originals import native_results
from tests.verify_zundel_pes110k import ENERGY_ATOL, FIXTURE, GRADIENT_ATOL

SYSTEM, MODEL = "H5O2p", "H5O2p_PES110K"
POINTS = json.loads(FIXTURE.read_text())


class ZundelPES110KTests(unittest.TestCase):
    def test_native_original_and_derivative_flags(self):
        xyz = [np.asarray(point["xyz_angstrom"]) for point in POINTS]
        calls = [(1, x) for x in xyz] + [(0, xyz[0]), (2, xyz[0]), (1, np.zeros_like(xyz[0]))]
        rows = native_results(MODEL, 7, calls)
        for point, row in zip(POINTS, rows):
            with self.subTest(region=point["region"]):
                self.assertEqual(row[0], 0)
                self.assertAlmostEqual(row[1], point["energy_ev"], delta=ENERGY_ATOL)
                np.testing.assert_allclose(row[2:-1].reshape(7,3), point["gradient_ev_per_angstrom"],
                                           rtol=0, atol=GRADIENT_ATOL)
                self.assertEqual(row[-1], 0)
        np.testing.assert_array_equal(rows[-3:,0], [0,1,2])
        self.assertAlmostEqual(rows[-3,1], POINTS[0]["energy_ev"], delta=ENERGY_ATOL)
        np.testing.assert_array_equal(rows[-3,2:], 0)
        self.assertTrue(np.isnan(rows[-2:,1]).all())

    def test_labeled_atoms_and_permutations(self):
        if importlib.util.find_spec(f"chempeslib.{SYSTEM}.{MODEL}") is None:
            self.skipTest("Build H5O2p_PES110K to check the Python extension")
        order = [5,1,6,2,0,4,3]
        for point in POINTS:
            geometry = [["OOHHHHH"[i], *point["xyz_angstrom"][i]] for i in order]
            energy, gradient = chempeslib.pg(SYSTEM, MODEL, geometry)
            with self.subTest(region=point["region"]):
                self.assertAlmostEqual(energy[0], point["energy_ev"], delta=ENERGY_ATOL)
                np.testing.assert_allclose(gradient[0], np.asarray(point["gradient_ev_per_angstrom"])[order],
                                           rtol=0, atol=GRADIENT_ATOL)

    def test_catalog_geometries_and_values(self):
        family = SURFACE_GEOMETRY_SYSTEMS[(SYSTEM, MODEL)]
        self.assertEqual([point["region"] for point in POINTS[:9]], list(REGRESSION_GEOMETRY_NAMES))
        for i, point in enumerate(POINTS[:9], 1):
            np.testing.assert_allclose(point["xyz_angstrom"], coordinates(7,i,system_name=family), rtol=0, atol=1e-15)
        catalog = json.loads(FIXTURE.with_name("all_surface_references.json").read_text())["surfaces"]
        np.testing.assert_allclose(np.asarray(catalog[f"{SYSTEM}/{MODEL}"]["values"], dtype=float),
                                   [point["energy_ev"] for point in POINTS[:9]], atol=ENERGY_ATOL, rtol=0)
