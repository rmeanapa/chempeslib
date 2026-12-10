"""Validate both ANT photodissociation and unimolecular decay imports against the authors' Fortran."""
import importlib.util
import json
import unittest

import numpy as np

import chempeslib
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates
from tests.test_chloride_ammonia_originals import native_results
from tests.verify_ant_dissociation import FIXTURE

REFERENCES = json.loads(FIXTURE.read_text())
SYMBOLS = {"HN2": ["H", "N", "N"], "HBr": ["H", "Br"]}


class ANTReferenceTests(unittest.TestCase):
    def test_compiled_energies_and_gradients(self):
        catalog = json.loads(FIXTURE.with_name("all_surface_references.json").read_text())["surfaces"]
        for model, rows in REFERENCES.items():
            system = model.split("_")[0]
            n, ns = len(SYMBOLS[system]), len(rows[0]["energy"])
            geometries = np.asarray([r["xyz"] for r in rows])
            energies = np.asarray([r["energy"] for r in rows])
            slopes = np.asarray([r["gradient"] for r in rows])
            calls = [(1, x) for x in geometries]+[(0, geometries[0]), (2, geometries[0]), (1, np.zeros((n,3)))]
            if system == "HBr":
                calls += [(1, [[0,0,0],[r,0,0]]) for r in (0.84,9.01)]
            table = native_results(model, n, calls, nstates=ns)
            with self.subTest(model=model):
                count = len(rows)
                np.testing.assert_array_equal(table[:count+1,0], 0)
                np.testing.assert_array_equal(table[:,-1], 0)
                for i, row in enumerate(rows):
                    outer_hbr = system == "HBr" and row["region"] == "outer fitting limit"
                    e_tol, g_tol = (1e-9, 3e-9) if outer_hbr else (2e-10, 2e-9)
                    with self.subTest(region=row["region"]):
                        np.testing.assert_allclose(table[i,1:1+ns], energies[i], atol=e_tol, rtol=0)
                        np.testing.assert_allclose(table[i,1+ns:-1].reshape(ns,n,3), slopes[i], atol=g_tol, rtol=0)
                np.testing.assert_allclose(table[count,1:1+ns], energies[0], atol=2e-10, rtol=0)
                np.testing.assert_array_equal(table[count,1+ns:-1], 0)
                self.assertTrue(np.all(table[count+1:,0] != 0))
                self.assertEqual([r["region"] for r in rows[:9]], list(REGRESSION_GEOMETRY_NAMES))
                xyz = [coordinates(n, i+1, system_name=system) for i in range(9)]
                np.testing.assert_allclose(geometries[:9], xyz, rtol=0, atol=1e-15)
                frozen = np.asarray(catalog[f"{system}/{model}"]["values"],dtype=float)
                np.testing.assert_allclose(frozen, energies[:9].ravel(), atol=2e-10, rtol=0)

    def test_python_energies_and_atom_order(self):
        for model, rows in REFERENCES.items():
            system = model.split("_")[0]
            with self.subTest(model=model):
                if importlib.util.find_spec(f"chempeslib.{system}.{model}") is None:
                    self.skipTest(f"Build {model} for the labeled-atom extension comparison")
                symbols = SYMBOLS[system]
                perm = list(reversed(range(len(symbols))))
                for r in rows:
                    geom = [[symbols[i], *r["xyz"][i]] for i in perm]
                    p,g = chempeslib.pg(system, model, geom)
                    e_tol = 1e-9 if r["region"] == "outer fitting limit" else 2e-10
                    np.testing.assert_allclose(p, r["energy"], atol=e_tol, rtol=0)
                    np.testing.assert_allclose(g, np.asarray(r["gradient"])[:,perm], atol=2e-8, rtol=0)
