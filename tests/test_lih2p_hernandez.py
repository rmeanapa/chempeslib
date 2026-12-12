"""Compare the six reactive LiH2+ adiabats with independently compiled Fortran references."""
import importlib.util
import json
import unittest

import numpy as np

import chempeslib
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates
from tests.test_chloride_ammonia_originals import native_results
from tests.verify_lih2p_hernandez import FIXTURE

ENERGY_TOL = 2e-10
GRADIENT_TOL = 3e-10


class LithiumExchangeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = json.loads(FIXTURE.read_text())
        cls.xyz = np.array(cls.data["xyz_angstrom"])

    def test_compiled_surfaces(self):
        catalog = json.loads(FIXTURE.with_name("all_surface_references.json").read_text())["surfaces"]
        n = len(self.xyz)
        for i, name in enumerate(REGRESSION_GEOMETRY_NAMES):
            self.assertEqual(self.data["regions"][i], name)
            np.testing.assert_allclose(self.xyz[i], coordinates(3, i+1, system_name="LiH2p_exchange"), atol=2e-15, rtol=0)
        bent = self.data["regions"].index("bent exchange complex")
        center = self.xyz[bent]
        step = 0.00025
        probes = [(0, center + s*step*axis.reshape(3,3)) for axis in np.eye(9) for s in (-2,-1,1,2)]
        calls = [(1, xyz) for xyz in self.xyz] + probes + [
            (1, center + [0.5,-0.25,1.0]), (0, center), (2, center), (1, np.zeros((3,3)))]
        for model, points in self.data["models"].items():
            with self.subTest(model=model):
                rows = native_results(model, 3, calls)
                np.testing.assert_array_equal(rows[:-2,0], 0)
                np.testing.assert_array_equal(rows[:-2,-1], 0)
                np.testing.assert_allclose(rows[:n,1], points["energy_ev"], atol=ENERGY_TOL, rtol=0)
                gradients = rows[:n,2:-1].reshape(n,3,3)
                np.testing.assert_allclose(gradients, points["gradient_ev_per_angstrom"], atol=GRADIENT_TOL, rtol=0)
                np.testing.assert_allclose(gradients.sum(axis=1), 0, atol=2e-13, rtol=0)
                samples = rows[n:n+len(probes),1].reshape(9,4)
                numerical = samples @ np.array([1,-8,8,-1])/(12*step)
                np.testing.assert_allclose(numerical, gradients[bent].ravel(), atol=1e-7, rtol=0)
                np.testing.assert_allclose(rows[-4,1:-1], rows[bent,1:-1], atol=GRADIENT_TOL, rtol=0)
                self.assertAlmostEqual(rows[-3,1], rows[bent,1], delta=ENERGY_TOL)
                np.testing.assert_array_equal(rows[-3,2:], 0)
                np.testing.assert_array_equal(rows[-2:,0], [1,2])
                self.assertTrue(np.isnan(rows[-2:,1:-1]).all())
                energies = np.array(catalog["LiH2p/" + model]["values"], dtype=float)
                np.testing.assert_allclose(energies, points["energy_ev"][:len(REGRESSION_GEOMETRY_NAMES)], atol=ENERGY_TOL, rtol=0)

    def test_python_atom_order_and_hydrogen_exchange(self):
        for model, points in self.data["models"].items():
            with self.subTest(model=model):
                if importlib.util.find_spec("chempeslib.LiH2p." + model) is None:
                    self.skipTest("Build the Python extension for " + model)
                for xyz, energy, gradient in zip(self.xyz, points["energy_ev"], points["gradient_ev_per_angstrom"]):
                    order = [2,1,0]
                    geometry = [[self.data["atom_order"][i], *xyz[i]] for i in order]
                    value, derivative = chempeslib.pg("LiH2p", model, geometry)
                    self.assertAlmostEqual(value[0], energy, delta=ENERGY_TOL)
                    np.testing.assert_allclose(derivative[0], np.array(gradient)[order], atol=GRADIENT_TOL, rtol=0)
