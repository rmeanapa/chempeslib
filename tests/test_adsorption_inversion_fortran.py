"""Check dissociative adsorption and umbrella inversion against the original analytic SURF results."""
import importlib.util
import json
from pathlib import Path
import unittest

import numpy as np

import chempeslib
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates
from tests.test_chloride_ammonia_originals import native_results


FIXTURE = Path(__file__).parent / "data" / "polyrate17_adsorption_inversion.json"
MODELS = {
    "H2Ni_LD_LEPS_1986": ("H2Ni", ("H", "H"), 3e-10, 3e-10),
    "NH3_MBMW_1984": ("NH3_inversion", ("N", "H", "H", "H"), 2e-11, 1e-10),
}


class AdsorptionInversionTests(unittest.TestCase):
    def test_original_cartesian_results(self):
        for model, (geometry_key, symbols, energy_tol, gradient_tol) in MODELS.items():
            records = json.loads(FIXTURE.read_text())[model]
            self.assertEqual([r["region"] for r in records[:9]], ["catalog:"+g for g in REGRESSION_GEOMETRY_NAMES])
            for i, record in enumerate(records[:9], 1):
                np.testing.assert_allclose(record["coordinates_angstrom"], coordinates(len(symbols), i, system_name=geometry_key))
            xyz = np.array([r["coordinates_angstrom"] for r in records])
            # Difference each Cartesian component at an asymmetric geometry independently of the release.
            base = xyz[12]
            step = 1e-5
            calls = [(1, x) for x in xyz] + [(0, base), (2, base), (1, np.zeros_like(base))]
            for dx in np.eye(base.size).reshape(-1, *base.shape)*step:
                calls.extend(((0, base+dx), (0, base-dx)))
            rows = native_results(model, len(symbols), calls)
            for record, row in zip(records, rows):
                with self.subTest(model=model, region=record["region"]):
                    self.assertEqual(row[0], 0)
                    self.assertEqual(row[-1], 0)
                    self.assertAlmostEqual(row[1], record["energy_ev"], delta=energy_tol)
                    np.testing.assert_allclose(row[2:-1].reshape(-1, 3), record["gradient_ev_per_angstrom"],
                                               rtol=0, atol=gradient_tol)
            offset = len(records)
            np.testing.assert_array_equal(rows[offset:offset+3, 0], [0, 1, 2])
            np.testing.assert_array_equal(rows[offset, 2:], 0)
            self.assertAlmostEqual(rows[offset, 1], rows[12, 1], delta=energy_tol)
            numeric = (rows[offset+3::2, 1]-rows[offset+4::2, 1])/(2*step)
            np.testing.assert_allclose(numeric, rows[12, 2:-1], rtol=0, atol=5e-8)

    def test_gas_limit_above_nickel_cutoff(self):
        # Above the last Ni shell the model reduces to shifted, isolated Morse H2.
        bohr = 0.529177210544
        hartree = 27.211386245981
        bond = 1.65
        xyz = np.array([[0, 0, 22], [bond, 0, 22]])*bohr
        y = np.exp(-1.04435*(bond-1.402))
        expected = (4.7466*(1-y)**2*0.03675024898+0.0049103998)*hartree
        slope = 2*4.7466*(1-y)*1.04435*y*0.03675024898*hartree/bohr
        row = native_results("H2Ni_LD_LEPS_1986", 2, [(1, xyz), (0, xyz)])[0]
        self.assertEqual(row[0], 0)
        self.assertAlmostEqual(row[1], expected, delta=1e-13)
        np.testing.assert_allclose(row[2:-1], [-slope, 0, 0, slope, 0, 0], atol=1e-13, rtol=0)

    def test_python_gradient_order(self):
        for model, (_, symbols, energy_tol, gradient_tol) in MODELS.items():
            system = model.split("_")[0]
            with self.subTest(model=model):
                if importlib.util.find_spec(f"chempeslib.{system}.{model}") is None:
                    self.skipTest(f"{model} extension has not been built")
                permutation = np.arange(len(symbols))[::-1]
                for record in json.loads(FIXTURE.read_text())[model]:
                    xyz = record["coordinates_angstrom"]
                    geometry = [[symbols[i], *xyz[i]] for i in permutation]
                    energy, gradient = chempeslib.pg(system, model, geometry)
                    self.assertAlmostEqual(energy[0], record["energy_ev"], delta=energy_tol)
                    np.testing.assert_allclose(gradient[0], np.array(record["gradient_ev_per_angstrom"])[permutation],
                                               rtol=0, atol=gradient_tol)
