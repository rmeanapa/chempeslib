import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib import C2H2O
from scripts.build_pes import core_fortran_dependencies
from scripts.capture_library_references import REGRESSION_GEOMETRY_NAMES, SURFACE_GEOMETRY_SYSTEMS, coordinates


ROOT = Path(__file__).resolve().parents[1]
HARTREE_EV = 27.211386245981
DRIVER = """program check_grb
    use SURFACE, only: evaluate
    use chempeslib_kinds, only: wp
    use chempeslib_status, only: chempeslib_status_t
    implicit none
    real(wp) :: xyz(5,3), p(1), g(1,5,3), d(1,1,5,3)
    integer :: ios, igrad
    type(chempeslib_status_t) :: status
    do
        read(*,*,iostat=ios) igrad, xyz
        if (ios /= 0) exit
        call evaluate(xyz, igrad, p, g, d, status)
        write(*,'(i3, 16es26.17e3)') status%code, p, g
    enddo
end program check_grb
"""


class GrbReleaseTest(unittest.TestCase):
    def compare_release(self, spin):
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is unavailable")
        fixture = json.loads((ROOT / "tests/data/c2h2o_grb_2013_release.json").read_text())
        surface = f"C2H2O_GRB_{spin.title()}_2013"
        model = ROOT / "chempeslib/C2H2O"
        source = model / (surface + ".f90")
        support = [model / f"chempeslib_c2h2o_grb_{spin}_parameters.f90", model / "chempeslib_c2h2o_grb.f90"]
        geometries = [(0, np.asarray(point[1])) for point in fixture["points"]]
        # Fail if any of the nine catalog inputs changes without updating the original-Fortran references.
        system = SURFACE_GEOMETRY_SYSTEMS.get(("C2H2O", surface), "C2H2O")
        for index, name in enumerate(REGRESSION_GEOMETRY_NAMES, 1):
            entry = next(point for point in fixture["points"] if point[0] == "catalog:" + name)
            np.testing.assert_allclose(entry[1], coordinates(5, index, system_name=system), atol=2e-15, rtol=0.)
        xyz = np.asarray(fixture["gradient"]["xyz_angstrom"])
        exchange = [1, 0, 3, 2, 4]
        geometries.extend([(1, xyz), (1, xyz[exchange]), (1, np.zeros_like(xyz))])
        with tempfile.TemporaryDirectory(prefix="grb-reference-") as directory:
            driver = Path(directory) / "driver.f90"
            driver.write_text(DRIVER.replace("SURFACE", f"chempeslib_{surface.lower()}_pes"))
            exe = Path(directory) / "driver"
            core = core_fortran_dependencies(source.read_text(), support)
            subprocess.run([compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror", *map(str, core),
                            *map(str, support), str(source), str(driver), "-o", str(exe)], cwd=directory, check=True)
            rows = [str(igrad) + " " + " ".join(map(str, point.T.ravel())) for igrad, point in geometries]
            output = subprocess.run([str(exe)], cwd=directory, input="\n".join(rows) + "\n", text=True,
                                    capture_output=True, check=True).stdout
        values = np.loadtxt(output.splitlines())
        np.testing.assert_array_equal(values[:-1, 0], 0)
        expected = [point[2 if spin == "singlet" else 3] for point in fixture["points"]]
        np.testing.assert_allclose(values[:-3, 1]/HARTREE_EV, expected, atol=3e-12, rtol=0.)
        gradient = values[-3, 2:].reshape(3, 5).T
        np.testing.assert_allclose(gradient, fixture["gradient"][spin+"_ev_per_angstrom"], atol=4e-6, rtol=0.)
        np.testing.assert_allclose(values[-3, 1], values[-2, 1], atol=2e-10, rtol=0.)
        np.testing.assert_allclose(values[-2, 2:].reshape(3, 5).T, gradient[exchange], atol=4e-6, rtol=0.)
        self.assertNotEqual(values[-1, 0], 0)
        self.assertTrue(np.all(np.isnan(values[-1, 1:])))

    def test_singlet(self):
        self.compare_release("singlet")

    def test_triplet(self):
        self.compare_release("triplet")

    def test_native_atom_order(self):
        geometry = [["C", 0., 0., 0.], ["H", 1., 0., 0.], ["O", 2., 0., 0.],
                    ["C", 3., 0., 0.], ["H", 4., 0., 0.]]
        for surface in ("C2H2O_GRB_Singlet_2013", "C2H2O_GRB_Triplet_2013"):
            xyz, rank = C2H2O.check("C2H2O", surface, geometry)
            np.testing.assert_array_equal(xyz[:, 0], [1., 4., 0., 3., 2.])
            self.assertEqual([int(r[1]) for r in rank], [1, 4, 0, 3, 2])


if __name__ == "__main__":
    unittest.main()
