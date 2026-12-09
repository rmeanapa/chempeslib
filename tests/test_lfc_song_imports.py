"""Compare the H3+ + CO and H + CO surfaces with their released Fortran evaluators."""

import json
import shutil
import subprocess
import tempfile
import unittest
from importlib import import_module
from pathlib import Path

import numpy as np

from scripts.build_pes import core_fortran_dependencies
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, coordinates


ROOT = Path(__file__).resolve().parents[1]
BOHR_ANGSTROM = 0.529177210544
HARTREE_EV = 27.211386245981
DRIVER = """program compare
    use SURFACE, only: evaluate
    use chempeslib_kinds, only: wp
    use chempeslib_status, only: chempeslib_status_t
    implicit none
    integer, parameter :: n = ATOM_COUNT
    real(wp) :: x(n,3), p(1), g(1,n,3), d(1,1,n,3)
    type(chempeslib_status_t) :: status
    integer :: ios, igrad
    do
        read(*,*,iostat=ios) igrad, x
        if (ios /= 0) exit
        call evaluate(x, igrad, p, g, d, status)
        write(*,'(i3,*(1x,es26.17e3))') status%code, p, g, maxval(abs(d))
    enddo
end program compare
"""


class ReleasedFortranTest(unittest.TestCase):
    def compare(self, system, surface, support_name, gradient_tolerance):
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is unavailable")
        fixture = json.loads((ROOT / "tests/data" / (surface.lower() + "_release.json")).read_text())
        points = fixture["points"]
        n = len(fixture["atoms"])
        for index, label in enumerate(REGRESSION_GEOMETRY_NAMES, 1):
            self.assertEqual(points[index - 1]["name"], "catalog:" + label)
            np.testing.assert_allclose(points[index - 1]["xyz_angstrom"], coordinates(n, index, system_name=system),
                                       rtol=0., atol=1.e-13)
        xyz = np.asarray([point["xyz_angstrom"] for point in points])
        source = ROOT / "chempeslib" / system / (surface + ".f90")
        support = [source.parent / (support_name + ".f90")]
        script = DRIVER.replace("SURFACE", "chempeslib_" + surface.lower() + "_pes").replace("ATOM_COUNT", str(n))
        samples = fixture.get("published_grid", [])
        if system == "HCO":
            self.assertEqual([point["row"] for point in samples], list(range(100, 4401, 100)))
        grid = []
        for point in samples:
            bond, radius, degrees = point["jacobi_bohr_degrees"]
            angle = np.deg2rad(degrees)
            # In Molpro.input, 12C and 16O lie respectively below and above their center of mass on z.
            geometry_bohr = np.array([[radius * np.sin(angle), 0., radius * np.cos(angle)],
                                      [0., 0., -bond * 15.9949146221 / 27.9949146221],
                                      [0., 0., bond * 12. / 27.9949146221]])
            grid.append((0, geometry_bohr * BOHR_ANGSTROM))
        inputs = [(1, x) for x in xyz] + grid + [(0, xyz[0]), (1, np.zeros((n, 3))), (2, xyz[0])]
        with tempfile.TemporaryDirectory(prefix=surface.lower()) as temp:
            work = Path(temp)
            driver = work / "driver.f90"
            driver.write_text(script)
            core = core_fortran_dependencies(source.read_text(), support)
            exe = work / "driver"
            subprocess.run([compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror", *map(str, core),
                            *map(str, support), str(source), str(driver), "-o", str(exe)], cwd=work, check=True)
            rows = [str(order) + " " + " ".join(map(str, geometry.T.ravel())) for order, geometry in inputs]
            output = subprocess.run([str(exe)], input="\n".join(rows) + "\n", text=True, capture_output=True,
                                    cwd=work, check=True).stdout
        rows = np.loadtxt(output.splitlines())
        energy = rows[:len(points), 1] / HARTREE_EV
        for row, point in zip(rows[len(points):-3], samples):
            energy_hartree = row[1] / HARTREE_EV
            self.assertAlmostEqual(energy_hartree, point["energy_hartree"], delta=3.e-11)
            rounded_sum = float(point["co_printed_hartree"]) + float(point["interaction_printed_hartree"])
            self.assertAlmostEqual(energy_hartree, rounded_sum, delta=point["printed_sum_atol"] + 3.e-11)
        gradient = rows[:len(points), 2:-1].reshape(-1, 3, n).transpose(0, 2, 1) * BOHR_ANGSTROM / HARTREE_EV
        np.testing.assert_array_equal(rows[:-2, 0], 0)
        np.testing.assert_allclose(energy, [p["energy_hartree"] for p in points], atol=3e-11, rtol=0.)
        np.testing.assert_allclose(gradient, [p["gradient_hartree_per_bohr"] for p in points],
                                   atol=gradient_tolerance, rtol=0.)
        np.testing.assert_allclose(gradient.sum(axis=1), 0., atol=gradient_tolerance * 3., rtol=0.)
        np.testing.assert_array_equal(rows[:, -1], 0.)
        np.testing.assert_array_equal(rows[-3, 2:-1], 0.)
        self.assertAlmostEqual(rows[-3, 1], rows[0, 1], places=10)
        self.assertNotEqual(rows[-2, 0], 0)
        self.assertTrue(np.all(np.isnan(rows[-2, 1:-1])))
        self.assertNotEqual(rows[-1, 0], 0)

    def test_h3cop_lfc(self):
        self.compare("H3COp", "H3COp_LFC_2010", "chempeslib_h3cop_lfc_parameters", 3.e-11)

    def test_hco_song(self):
        self.compare("HCO", "HCO_Song_2013", "chempeslib_hco_song_parameters", 2.e-7)

    def test_atom_order(self):
        for system, surface in [("H3COp", "H3COp_LFC_2010"), ("HCO", "HCO_Song_2013")]:
            module = import_module("chempeslib." + system)
            atoms = list(reversed(module.ATOM_SYMBOLS))
            xyz, rank = module.check(system, surface, [(s, i, 0., 0.) for i, s in enumerate(atoms)])
            self.assertEqual([atoms[int(i)] for i in xyz[:, 0]], list(module.ATOM_SYMBOLS))
            np.testing.assert_array_equal(xyz[:, 0], rank[:, 1].astype(int))


if __name__ == "__main__":
    unittest.main()
