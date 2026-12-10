"""Compare the 2018 HCN/HNC and IIT Kanpur LiFH fits with independently compiled original Fortran."""
import importlib.util
import json
from pathlib import Path
import unittest

import numpy as np

import chempeslib
from scripts.capture_library_references import coordinates, REGRESSION_GEOMETRY_NAMES, SURFACE_GEOMETRY_SYSTEMS
from tests.test_chloride_ammonia_originals import native_results

DATA = Path(__file__).parent / "data"
MODELS = {
    "CNH_Makhnev_2018": ("cnh_makhnev_2018", ("C", "N", "H"), 1.2e-10, 6e-6),
    "LiFH_AP_IITK": ("lifh_ap_iitk", ("Li", "F", "H"), 2e-11, 5e-11),
}


class OriginalFortranTests(unittest.TestCase):
    def test_energies_and_gradients(self):
        catalog = json.loads((DATA / "all_surface_references.json").read_text())["surfaces"]
        for name, (fixture, _, e_tol, g_tol) in MODELS.items():
            records = json.loads((DATA / (fixture+".json")).read_text())
            xyz = np.array([r["xyz_angstrom"] for r in records])
            self.assertEqual([r["region"] for r in records[:9]], ["catalog:"+s for s in REGRESSION_GEOMETRY_NAMES])
            system = name.split("_")[0]
            catalog_energies = np.asarray(catalog[f"{system}/{name}"]["values"], dtype=float)
            np.testing.assert_allclose(catalog_energies, [r["energy_ev"] for r in records[:9]], rtol=0, atol=e_tol)
            for i in range(9):
                np.testing.assert_allclose(xyz[i], coordinates(3, i+1, system_name=SURFACE_GEOMETRY_SYSTEMS[(name.split("_")[0], name)]),
                                           rtol=0, atol=1e-14)
            out = native_results(name, 3, [(1,x) for x in xyz]+[(0,xyz[0]), (2,xyz[0]), (1,np.zeros_like(xyz[0]))])
            for row, record in zip(out, records):
                with self.subTest(model=name, region=record["region"]):
                    self.assertEqual(row[0], 0)
                    self.assertEqual(row[-1], 0)
                    self.assertAlmostEqual(row[1], record["energy_ev"], delta=e_tol)
                    np.testing.assert_allclose(row[2:-1].reshape(3,3), record["gradient_ev_per_angstrom"], rtol=0, atol=g_tol)
            np.testing.assert_array_equal(out[-3:,0], [0, 1, 2])
            self.assertAlmostEqual(out[-3,1], records[0]["energy_ev"], delta=e_tol)
            np.testing.assert_array_equal(out[-3,2:], 0)

    def test_python_label_order(self):
        for name, (fixture, symbols, e_tol, g_tol) in MODELS.items():
            system = name.split("_")[0]
            with self.subTest(model=name):
                if importlib.util.find_spec(f"chempeslib.{system}.{name}") is None:
                    self.skipTest(f"Build {name} to exercise its Python extension")
                for r in json.loads((DATA / (fixture+".json")).read_text()):
                    perm = [2, 0, 1]
                    geom = [[symbols[i], *r["xyz_angstrom"][i]] for i in perm]
                    e, g = chempeslib.pg(system, name, geom)
                    self.assertAlmostEqual(e[0], r["energy_ev"], delta=e_tol)
                    np.testing.assert_allclose(g[0], np.asarray(r["gradient_ev_per_angstrom"])[perm], rtol=0, atol=g_tol)
