"""Compare both ABC surfaces through the public Fortran ABI to the independent ABC v1.0 outputs."""

import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np

from scripts.capture_library_references import compile_dependencies, coordinates

ROOT = Path(__file__).resolve().parents[1]
DRIVER = """
program compare
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: x(3,3), p(1), g(1,3,3), d(1,1,3,3)
    integer :: ios
    do
        read(*,*,iostat=ios) x
        if (ios /= 0) exit
        call pes(x, 0, p, g, d)
        if (any(abs(g) > 0) .or. any(abs(d) > 0)) error stop 1
        write(*,'(es26.17e3)') p
        call pes(x, 1, p, g, d)
        if (any(abs(d) > 0)) error stop 2
        write(*,'(*(es26.17e3))') p, g
    enddo
end program
"""


@unittest.skipUnless(shutil.which("gfortran"), "requires GNU Fortran")
class ABCReactiveSurfaceTests(unittest.TestCase):
    def compare(self, system, surface, energy_atol, gradient_atol):
        fixture = json.loads((ROOT / "tests/data" / f"{surface.lower()}_release.json").read_text())
        points = fixture["points"]
        for i, point in enumerate(points[:9], 1):
            self.assertEqual(point["label"], f"catalog_{i}")
            np.testing.assert_array_equal(point["xyz_angstrom"], coordinates(3, i, system_name=f"ABC_{system}"))
        source = ROOT / "chempeslib" / system / f"{surface}.f90"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            driver = path / "driver.f90"
            driver.write_text(DRIVER)
            exe = path / "evaluate"
            subprocess.run(["gfortran", "-std=f2018", "-Wall", "-Wextra", "-Werror", "-O2", "-fcheck=all",
                            *compile_dependencies(source, source.read_text()), source, driver, "-o", exe],
                           cwd=path, check=True, capture_output=True)
            coords = [" ".join(map(str, np.array(point["xyz_angstrom"]).T.ravel())) for point in points]
            output = subprocess.run([exe], input="\n".join(coords)+"\n", text=True, check=True,
                                    capture_output=True, cwd=path).stdout
        actual = np.fromstring(output, sep=" ").reshape(len(points), 11)
        for row, point in zip(actual, points):
            with self.subTest(surface=surface, geometry=point["label"]):
                np.testing.assert_allclose(row[:2], point["energy_ev"], atol=energy_atol, rtol=0.)
                np.testing.assert_allclose(row[2:].reshape(3,3).T, point["gradient_ev_per_angstrom"],
                                           atol=gradient_atol, rtol=2.e-6)

    def test_stark_werner(self):
        self.compare("FH2", "FH2_SW_1996", 2.e-11, 2.e-5)

    def test_bian_werner(self):
        self.compare("ClH2", "ClH2_BW4_ABC_2000", 1.e-9, 5.e-5)
