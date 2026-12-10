"""Exercise the two POLYRATE 17-C reaction surfaces against frozen original SURF outputs."""
from importlib import import_module
import json
from pathlib import Path
import shutil
import unittest

import numpy as np

from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates
from tests.test_chloride_ammonia_originals import native_results


FIXTURE = Path(__file__).parent / "data" / "mhg_rsw_original_fortran.json"


@unittest.skipUnless(shutil.which("gfortran"), "requires GNU Fortran")
class OriginalSurfaceTests(unittest.TestCase):
    def compare(self, name, energy_tol, gradient_tol):
        system = name.split("_")[0]
        adapter = import_module("chempeslib." + system)
        symbols = adapter.ATOM_SYMBOLS
        points = json.loads(FIXTURE.read_text())[name]
        self.assertEqual(len(points), 9 + len(REGRESSION_GEOMETRY_NAMES))
        calls = []
        ranks = []
        permutation = np.arange(len(symbols))[::-1]
        for point in points:
            x = point["coordinates_angstrom"]
            geometry = [[symbols[i], *x[i]] for i in permutation]
            ordered, rank = adapter.check(system, name, geometry)
            calls.append((1, ordered))
            ranks.append((geometry, rank))
        for index, label in enumerate(REGRESSION_GEOMETRY_NAMES, 1):
            point = next(p for p in points if p["region"] == "catalog:" + label)
            np.testing.assert_allclose(point["coordinates_angstrom"], coordinates(len(symbols), index, system_name=system),
                                       atol=1e-14, rtol=0)
        xyz = calls[0][1]
        rows = native_results(name, len(symbols), calls + [(0, xyz), (1, xyz*0), (2, xyz)])
        for point, row, (geometry, rank) in zip(points, rows, ranks):
            with self.subTest(surface=name, region=point["region"]):
                self.assertEqual(row[0], 0)
                self.assertEqual(row[-1], 0)
                energy, gradient, _ = adapter.reverse_order(row[1:2], row[2:-1].reshape(1, -1, 3),
                                                            np.zeros((1, 1, len(symbols), 3)), geometry, rank)
                self.assertAlmostEqual(energy[0], point["energy_ev"], delta=energy_tol)
                expected = np.asarray(point["gradient_ev_per_angstrom"])[permutation]
                np.testing.assert_allclose(gradient[0], expected, atol=gradient_tol, rtol=0)
        self.assertEqual(rows[-3, 0], 0)
        self.assertAlmostEqual(rows[-3, 1], rows[0, 1], delta=energy_tol)
        np.testing.assert_array_equal(rows[-3, 2:], 0)
        self.assertEqual(rows[-2, 0], 2)
        self.assertEqual(rows[-1, 0], 1)

    def test_methyl_reaction(self):
        # The oracle differences original energies with an independent five-point stencil.
        self.compare("CH3_MHG_2006", 2e-11, 2e-6)

    def test_oxygen_hydrogen_chloride(self):
        self.compare("OHCl_RSW_4C_1999", 2e-12, 5e-12)

    def test_regular_right_angle_gradient(self):
        # An exact 3-4-5 triangle in bohr gives cos(theta) = 0 in the polynomial.
        xyz = np.asarray([[3, 0, 0], [0, 0, 0], [0, 4, 0]]) * 0.529177210544
        step = 1e-5
        calls = [(1, xyz)]
        for component in range(xyz.size):
            delta = np.zeros_like(xyz)
            delta.flat[component] = step
            calls.extend([(0, xyz + delta), (0, xyz - delta)])
        rows = native_results("OHCl_RSW_4C_1999", 3, calls)
        np.testing.assert_array_equal(rows[:, 0], 0)
        numerical = (rows[1::2, 1] - rows[2::2, 1]) / (2 * step)
        np.testing.assert_allclose(rows[0, 2:-1], numerical, rtol=0, atol=1e-8)
