"""Compare the He–CO and neutral H₂S Cartesian PESs against independent author releases."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from scripts.build_pes import core_fortran_dependencies


REPOSITORY = Path(__file__).resolve().parents[1]
HARTREE_TO_EV = 27.211386245981
INVERSE_CM_TO_EV = 6.62607015e-34 * 299792458.0 * 100.0 / 1.602176634e-19


class HeCOH2SImportTests(unittest.TestCase):
    """Check the public Cartesian adapter and the original model's energy convention."""

    def compare_release(self, system, name, energy_unit_ev, tolerance, gradient_tolerance):
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is unavailable")
        fixture = REPOSITORY / "tests/data" / (name.lower() + "_release.json")
        points = json.loads(fixture.read_text())["points"]
        source = REPOSITORY / "chempeslib" / system / (name + ".f90")
        driver_source = """
program check_release
    use chempeslib_kinds, only: wp
    use chempeslib_status, only: chempeslib_status_t
    use chempeslib_SURFACE_pes, only: evaluate
    implicit none
    real(wp) :: x(3,3), p(1), g(1,3,3), d(1,1,3,3)
    type(chempeslib_status_t) :: status
    integer :: ios
    do
        read(*,*,iostat=ios) x
        if( ios /= 0 ) exit
        call evaluate(x, 1, p, g, d, status)
        if( status%failed() ) error stop 1
        write(*,'(10ES26.17E3)') p, g
    enddo
end program check_release
""".replace("SURFACE", name.lower())
        with tempfile.TemporaryDirectory(prefix="chempeslib-release-") as temporary:
            directory = Path(temporary)
            driver = directory / "driver.f90"
            driver.write_text(driver_source)
            executable = directory / "driver"
            subprocess.run(
                [compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror", "-ffree-line-length-none",
                 *map(str, core_fortran_dependencies(source.read_text(), ())), str(source), str(driver), "-o", str(executable)],
                cwd=directory, check=True,
            )
            rows = [" ".join(map(str, np.asarray(p["xyz_angstrom"]).T.ravel())) for p in points]
            output = subprocess.run([str(executable)], cwd=directory, check=True, input="\n".join(rows) + "\n",
                                    text=True, capture_output=True).stdout
        results = np.fromstring(output, sep=" ").reshape(len(points), 10)
        actual = results[:, 0] / energy_unit_ev
        np.testing.assert_allclose(actual, [p["released_energy"] for p in points], atol=tolerance, rtol=0.0)
        self.assertTrue(np.isfinite(results[:, 1:]).all())
        for row, point in zip(results, points):
            if "released_cartesian_gradient_per_angstrom" in point:
                gradient = row[1:].reshape(3, 3).T / energy_unit_ev
                np.testing.assert_allclose(gradient, point["released_cartesian_gradient_per_angstrom"],
                                           atol=gradient_tolerance, rtol=0.0)

    def test_heco_flexible_bond_orientation_and_well(self):
        """Compare flexible CO, both linear orientations, the skew well and the tail in hartree."""
        self.compare_release("HeCO", "HeCO_SAPT_1997", HARTREE_TO_EV, 1e-13, 5e-11)

    def test_h2s_pes_y0125(self):
        """Compare the two-stretch fit, bent geometries and its quadratic continuation in cm⁻¹."""
        self.compare_release("H2S", "H2S_AYT2_2016", INVERSE_CM_TO_EV, 2e-9, 1e-4)


if __name__ == "__main__":
    unittest.main()
