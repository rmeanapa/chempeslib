"""Regress arsine, ammonia, phosphine and hydronium inversion and hydrogen peroxide torsional barriers against TROVE."""
import importlib.util
import json
import unittest

import numpy as np

import chempeslib
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates
from tests.test_chloride_ammonia_originals import native_results
from tests.verify_arsine_inversions import FIXTURE as ARSINE_FIXTURE
from tests.verify_xy3_inversions import FIXTURE as XY3_FIXTURE
from tests.verify_exomol_inversions import EV_PER_CM, FIXTURE


def inversion_models():
    for fixture in (FIXTURE, XY3_FIXTURE, ARSINE_FIXTURE):
        yield from json.loads(fixture.read_text()).items()


class ExomolInversionTests(unittest.TestCase):
    def test_native_and_catalog(self):
        catalog = json.loads(FIXTURE.with_name("all_surface_references.json").read_text())["surfaces"]
        for model, points in inversion_models():
            with self.subTest(model=model):
                xyz = np.asarray([p["xyz_angstrom"] for p in points])
                energies = [p["energy_ev"] for p in points]
                gradients = [p["gradient_ev_per_angstrom"] for p in points]
                calls = [(1, x) for x in xyz] + [(0, xyz[0]), (2, xyz[0]), (0, np.zeros_like(xyz[0]))]
                rows = native_results(model, 4, calls)
                np.testing.assert_array_equal(rows[:-2,0], 0)
                np.testing.assert_allclose(rows[:-3,1], energies, rtol=0, atol=1e-11)
                np.testing.assert_allclose(rows[:-3,2:-1].reshape(-1,4,3), gradients, rtol=0, atol=3e-8)
                np.testing.assert_array_equal(rows[:-3,-1], 0)
                if model in ("PH3_SAlTY_2015", "AsH3_CYT18_2019"):
                    indices = {point["region"]: i for i, point in enumerate(points)}
                    barrier = rows[indices["published planar geometry"],1] - rows[indices["pyramid +"],1]
                    published, tolerance = (14495.0, 0.5) if model.startswith("AsH3_") else (11130.0, 0.05)
                    self.assertAlmostEqual(barrier / EV_PER_CM, published, delta=tolerance)
                self.assertAlmostEqual(rows[-3,1], energies[0], delta=1e-11)
                np.testing.assert_array_equal(rows[-3,2:], 0)
                np.testing.assert_array_equal(rows[-2:,0], [1,2])
                self.assertTrue(np.isnan(rows[-1,1]))
                count = len(REGRESSION_GEOMETRY_NAMES)
                geometry_key = {"NH3": "NH3_inversion", "PH3": "PH3", "AsH3": "AsH3"}.get(model.split("_")[0], model)
                for i, name in enumerate(REGRESSION_GEOMETRY_NAMES):
                    self.assertEqual(points[i]["region"], name)
                    np.testing.assert_allclose(xyz[i], coordinates(4,i+1,system_name=geometry_key), rtol=0, atol=2e-15)
                key = model.split("_")[0] + "/" + model
                np.testing.assert_allclose(np.asarray(catalog[key]["values"], dtype=float), energies[:count], rtol=0, atol=1e-11)

    def test_shuffled_python_derivatives(self):
        for model, points in inversion_models():
            system = model.split("_")[0]
            with self.subTest(model=model):
                if importlib.util.find_spec(f"chempeslib.{system}.{model}") is None:
                    self.skipTest("Build the Python extension for " + model)
                atoms = {"H2O2": "HOOH", "H3Op": "OHHH", "NH3": "NHHH", "PH3": "PHHH",
                         "AsH3": ("As", "H", "H", "H")}[system]
                rng = np.random.default_rng(907)
                for point in points:
                    order = rng.permutation(4)
                    geom = [[atoms[i], *point["xyz_angstrom"][i]] for i in order]
                    energy, gradient = chempeslib.pg(system, model, geom)
                    self.assertAlmostEqual(energy[0], point["energy_ev"], delta=1e-11)
                    np.testing.assert_allclose(gradient[0], np.asarray(point["gradient_ev_per_angstrom"])[order],
                                               rtol=0, atol=3e-8)
