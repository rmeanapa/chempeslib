"""Regress both CCSD(T) torsional surfaces against independent original energies and analytic forces."""
import importlib.util
import json
import unittest

import numpy as np

import chempeslib
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates
from tests.test_chloride_ammonia_originals import native_results
from tests.verify_delta_pip_isomers import ENERGY_ATOL, FIXTURE, GRADIENT_ATOL


class DeltaPIPIsomerTests(unittest.TestCase):
    def test_catalog_and_native_results(self):
        catalog = json.loads(FIXTURE.with_name("all_surface_references.json").read_text())["surfaces"]
        for model, record in json.loads(FIXTURE.read_text()).items():
            with self.subTest(model=model):
                system = model.split("_")[0]
                points = record["points"]
                n = len(record["atom_order"])
                xyz = np.asarray([p["xyz_angstrom"] for p in points])
                expected = [p["energy_ev"] for p in points]
                gradients = [p["gradient_ev_per_angstrom"] for p in points]
                for i, name in enumerate(REGRESSION_GEOMETRY_NAMES):
                    self.assertEqual(name, points[i]["region"])
                    np.testing.assert_allclose(coordinates(n,i+1,system_name=model), xyz[i], atol=2e-15, rtol=0)
                values = np.asarray(catalog[f"{system}/{model}"]["values"], dtype=float)
                np.testing.assert_allclose(values, expected[:len(REGRESSION_GEOMETRY_NAMES)], atol=ENERGY_ATOL, rtol=0)
                calls = [(1, x) for x in xyz] + [(0, xyz[0]), (2, xyz[0]), (1, np.zeros_like(xyz[0]))]
                rows = native_results(model, n, calls)
                np.testing.assert_array_equal(rows[:-2,0], 0)
                np.testing.assert_allclose(rows[:-3,1], expected, atol=ENERGY_ATOL, rtol=0)
                np.testing.assert_allclose(rows[:-3,2:-1].reshape(-1,n,3), gradients, atol=GRADIENT_ATOL, rtol=0)
                np.testing.assert_array_equal(rows[:-3,-1], 0)
                self.assertAlmostEqual(rows[-3,1], expected[0], delta=ENERGY_ATOL)
                np.testing.assert_array_equal(rows[-3,2:], 0)
                np.testing.assert_array_equal(rows[-2:,0], [1,2])
                self.assertTrue(np.isnan(rows[-2:,1:-1]).all())

    def test_shuffled_labeled_atoms(self):
        for model, record in json.loads(FIXTURE.read_text()).items():
            with self.subTest(model=model):
                system = model.split("_")[0]
                if importlib.util.find_spec(f"chempeslib.{system}.{model}") is None:
                    self.skipTest("Build the Python extension for " + model)
                rng = np.random.default_rng(173)
                atoms = record["atom_order"]
                for point in record["points"]:
                    order = rng.permutation(len(atoms))
                    geom = [[atoms[i], *point["xyz_angstrom"][i]] for i in order]
                    energy, gradient = chempeslib.pg(system, model, geom)
                    self.assertAlmostEqual(energy[0], point["energy_ev"], delta=ENERGY_ATOL)
                    np.testing.assert_allclose(gradient[0], np.asarray(point["gradient_ev_per_angstrom"])[order],
                                               rtol=0, atol=GRADIENT_ATOL)
