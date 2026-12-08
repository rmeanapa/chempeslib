"""Compare the BeH2 and spin-free SiH2+ DPEMs against their original Fortran executables."""

import importlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

from chempeslib.core.units import BOHR_TO_ANGSTROM, EV_TO_HARTREE, EV_PER_ANGSTROM_TO_HARTREE_PER_BOHR
from scripts.export_standalone import combined_source, select_surface


SURFACES = {"BeH2": "BeH2_2state_NN_2025_DPEM", "SiH2p": "SiH2p_2state_NN_2024_DPEM"}
FIXTURE = Path(__file__).parent / "data" / "xh2_diabatic_release.json"


class XH2DiabaticImportTests(unittest.TestCase):
    """Exercise the standalone Fortran and Python atom-order interfaces."""

    @classmethod
    def setUpClass(cls):
        compiler = shutil.which("gfortran")
        if compiler is None:
            raise unittest.SkipTest("gfortran is unavailable")
        cls.temporary = tempfile.TemporaryDirectory(prefix="chempeslib-xh2-release-")
        cls.addClassCleanup(cls.temporary.cleanup)
        root = Path(cls.temporary.name)
        cls.records = json.loads(FIXTURE.read_text())["records"]
        cls.evaluators = {}
        for system, surface in SURFACES.items():
            work = root / system
            work.mkdir()
            (work / "surface.f90").write_text(combined_source(select_surface(surface)))
            (work / "driver.f90").write_text(f"""
program check_xh2
    use chempeslib_{surface.lower()}_pes, only: evaluate
    use chempeslib_kinds, only: wp
    use chempeslib_status, only: chempeslib_status_t
    implicit none
    real(wp) :: x(3,3), u(2,2), ug(2,2,3,3)
    type(chempeslib_status_t) :: status
    integer :: i, j, a, d, ios
    do
        read(*,*,iostat=ios) ((x(a,d),d=1,3),a=1,3)
        if (ios /= 0) exit
        call evaluate(x,1,u,ug,status)
        write(*,'(i0,1x,*(es25.16e3,1x))') status%code, ((u(i,j),j=1,2),i=1,2), &
            ((((ug(i,j,a,d),d=1,3),a=1,3),j=1,2),i=1,2)
    enddo
end program
""")
            cls.evaluators[system] = work / "probe"
            subprocess.run([compiler, "-std=f2018", "-Wall", "-Wextra", "-Werror", "-O2",
                            "surface.f90", "driver.f90", "-o", "probe"],
                           cwd=work, check=True, capture_output=True, text=True)

    def evaluate(self, system, geometries_bohr):
        """Run all geometries in one process and return status, matrices and gradients in atomic units."""
        geometries = np.asarray(geometries_bohr) * BOHR_TO_ANGSTROM
        rows = [" ".join(f"{component:.17e}" for component in geometry.flat) for geometry in geometries]
        run = subprocess.run([str(self.evaluators[system])], input="\n".join(rows) + "\n",
                             text=True, check=True, capture_output=True)
        result = np.asarray([np.fromstring(row, sep=" ") for row in run.stdout.splitlines()])
        self.assertEqual(result.shape, (len(geometries), 41))
        return (result[:, 0], result[:, 1:5].reshape(-1, 2, 2) * EV_TO_HARTREE,
                result[:, 5:].reshape(-1, 2, 2, 3, 3) * EV_PER_ANGSTROM_TO_HARTREE_PER_BOHR)

    def test_original_matrices_and_gradients(self):
        """Match nine full release matrices per model and differences of the release at 18 displacements."""
        for system in SURFACES:
            with self.subTest(system=system):
                status, matrix, gradient = self.evaluate(system, [r["coordinates_bohr"] for r in self.records])
                np.testing.assert_array_equal(status, 0)
                for i, record in enumerate(self.records):
                    with self.subTest(geometry=record["name"]):
                        np.testing.assert_allclose(matrix[i], record["matrix_hartree"][system], atol=1e-11, rtol=0)
                        if "gradient_hartree_per_bohr" in record:
                            np.testing.assert_allclose(gradient[i], record["gradient_hartree_per_bohr"][system],
                                                       atol=5e-9, rtol=0)
                # The first two structures differ only in their ordered hydrogen labels.
                phase = np.asarray([[1., -1.], [-1., 1.]])
                np.testing.assert_allclose(matrix[1], phase * matrix[0], atol=1e-13, rtol=0)
                np.testing.assert_allclose(gradient[1], phase[:, :, None, None] * gradient[0][:, :, [0, 2, 1]],
                                           atol=5e-9, rtol=0)

    def test_undefined_jacobi_orientation(self):
        """An exact H2 midpoint has no unique coupling limit, unlike the Si short-range cap."""
        near_perpendicular = [[0., 1.e-4, 0.], [-2.5, 0., 0.], [2.5, 0., 0.]]
        near_oblique = [[6.e-5, 8.e-5, 0.], [-2.5, 0., 0.], [2.5, 0., 0.]]
        exact = [[0., 0., 0.], [-2.5, 0., 0.], [2.5, 0., 0.]]
        for system in SURFACES:
            with self.subTest(system=system):
                status, matrix, gradient = self.evaluate(system, [near_perpendicular, near_oblique, exact])
                np.testing.assert_array_equal(status, [0, 0, 5])
                self.assertAlmostEqual(matrix[0, 0, 1], 0., places=13)
                self.assertGreater(abs(matrix[1, 0, 1]), 1e-7)
                self.assertTrue(np.isnan(matrix[2]).all())
                self.assertTrue(np.isnan(gradient[2]).all())
        capped = [[0., 0., 0.], [-0.8, 0., 0.], [0.8, 0., 0.]]
        status, matrix, gradient = self.evaluate("SiH2p", [capped])
        self.assertEqual(status[0], 0)
        np.testing.assert_allclose(matrix[0], np.eye(2), atol=2e-15, rtol=0)
        np.testing.assert_array_equal(gradient[0], 0.)

    def test_nonfinite_positions_do_not_activate_the_repulsive_cap(self):
        geometry = [[float("nan"), 2., 0.], [0., 0., 0.], [0.01, 0., 0.]]
        for system in SURFACES:
            status, matrix, gradient = self.evaluate(system, [geometry])
            self.assertEqual(status.item(), 2)
            self.assertTrue(np.isnan(matrix).all())
            self.assertTrue(np.isnan(gradient).all())

    def test_labeled_atom_order(self):
        """Python canonicalizes the heavy atom while retaining the ordered hydrogen labels."""
        for system, surface in SURFACES.items():
            adapter = importlib.import_module(f"chempeslib.{system}")
            heavy, _, _ = adapter.ATOM_SYMBOLS
            geom = [["H", 1., 0., 0.], [heavy, 2., 0., 0.], ["H", 3., 0., 0.]]
            x, rank = adapter.check(system, surface, geom)
            np.testing.assert_array_equal(x[:, 0], [2., 1., 3.])
            np.testing.assert_array_equal(rank[:, 1], [1, 0, 2])
            with self.assertRaises(ValueError):
                adapter.check(system, surface, geom[:2])


if __name__ == "__main__":
    unittest.main()
