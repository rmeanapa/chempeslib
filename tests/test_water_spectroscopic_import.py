"""Compare the H2-16O spectroscopic surfaces with the independently built release routines."""

import json
import math
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.python.units import BOHR_TO_ANGSTROM, HARTREE_TO_EV
from scripts.build_pes import SUPPORT_SOURCES, core_fortran_dependencies


REPOSITORY = Path(__file__).resolve().parents[1]
DRIVER = """
program compare_water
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
end program compare_water
"""


class SpectroscopicWaterTests(unittest.TestCase):
    """Exercise the fitted wells, large-stretch limits, and Cartesian gradients."""

    def compare_release(self, surface):
        """Compare the released bond-coordinate checkpoints and a nonplanar-frame gradient."""
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is unavailable")
        fixture = json.loads((REPOSITORY / "tests/data/water_spectroscopic_release.json").read_text())
        points = np.asarray(fixture["energies_hartree"])
        geometries = []
        for r1, r2, degrees in points[:, :3]:
            angle = math.radians(degrees)
            geometry = [[0., 0., 0.], [r1, 0., 0.], [r2*math.cos(angle), r2*math.sin(angle), 0.]]
            geometries.append(np.asarray(geometry)*BOHR_TO_ANGSTROM)
        gradient_point = fixture["gradient_ev_per_angstrom"]
        xyz = np.asarray(gradient_point["coordinates_angstrom"])
        geometries.extend([xyz, xyz[[0, 2, 1]]])
        source = REPOSITORY / "chempeslib/H2O" / (surface + ".f90")
        support = [source.parent / item for item in SUPPORT_SOURCES[("H2O", surface)]]
        with tempfile.TemporaryDirectory(prefix="water-release-") as directory:
            driver = Path(directory) / "driver.f90"
            driver.write_text(DRIVER.replace("SURFACE", surface.lower()))
            executable = Path(directory) / "driver"
            core = core_fortran_dependencies(source.read_text(), support)
            subprocess.run([compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror",
                            "-ffree-line-length-none", *map(str, core), *map(str, support),
                            str(source), str(driver), "-o", str(executable)], cwd=directory, check=True)
            rows = [" ".join(map(str, geometry.T.ravel())) for geometry in geometries]
            output = subprocess.run([str(executable)], input="\n".join(rows)+"\n", text=True,
                                    capture_output=True, cwd=directory, check=True).stdout
        values = np.fromstring(output, sep=" ").reshape(len(geometries), 10)
        expected = points[:, fixture["columns"].index(surface)]
        np.testing.assert_allclose(values[:-2, 0]/HARTREE_TO_EV, expected, rtol=0, atol=2e-13)
        gradient = values[-2, 1:].reshape(3, 3).T
        np.testing.assert_allclose(gradient, gradient_point[surface], rtol=0, atol=2e-7)
        np.testing.assert_allclose(values[-1, 0], values[-2, 0], rtol=0, atol=2e-12)
        np.testing.assert_allclose(values[-1, 1:].reshape(3, 3).T, gradient[[0, 2, 1]], rtol=0, atol=2e-7)

    def test_pes15k(self):
        self.compare_release("H2O_PES15K_2018")

    def test_hot_wat(self):
        self.compare_release("H2O_HOT_WAT_2020")


if __name__ == "__main__":
    unittest.main()
