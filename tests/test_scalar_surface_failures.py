"""Verify how the five scalar imports report undefined Cartesian geometries."""

import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from scripts.build_pes import select_surfaces
from scripts.export_standalone import export_surface


# Atom order for the standalone ABI. All coordinates in angstrom.
SURFACES = {
    "H2O_PES15K_2018": ("H2O", [0., 1., -1.], [0., 0., 1.]),
    "H2O_HOT_WAT_2020": ("H2O", [0., 1., -1.], [0., 0., 1.]),
    "H2S_AYT2_2016": ("H2S", [0., 1.3, -1.3], [0., 0., 1.3]),
    "HeCO_SAPT_1997": ("HeCO", [3., 0., 1.1], [3., 0., 0.]),
    "CNH_VQZANOplus_2001": ("CNH", [0., 1.15, -1.1], [0., 0., -1.1]),
}

DRIVER = """
program check_geometry
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_is_finite
    use chempeslib_kinds, only: wp
    use chempeslib_status, only: chempeslib_status_t
    use chempeslib_SURFACE_pes, only: evaluate
    implicit none
    integer :: ios, derivative
    real(wp) :: x(3,3), p(1), g(1,3,3), d(1,1,3,3)
    type(chempeslib_status_t) :: status
    do
        read(*,*,iostat=ios) derivative,x
        if(ios /= 0) exit
        call evaluate(x, derivative, p, g, d, status)
        write(*,'(I2,4L2)',advance='no') status%code, all(ieee_is_nan(p)), all(ieee_is_nan(g)), &
            all(ieee_is_finite(p)), all(ieee_is_finite(g))
        call pes(x, derivative, p, g, d)
        write(*,'(4L2)') all(ieee_is_nan(p)), all(ieee_is_nan(g)), all(ieee_is_finite(p)), all(ieee_is_finite(g))
    enddo
end program check_geometry
"""


@unittest.skipUnless(shutil.which("gfortran"), "gfortran is unavailable")
class ScalarFailureTests(unittest.TestCase):
    """Exercise the status-bearing evaluator and the public entry point inside an exported source."""

    def test_scalar_failure_outputs(self):
        for surface, (system, linear_axis, collapsed_axis) in SURFACES.items():
            with self.subTest(surface=surface), tempfile.TemporaryDirectory(prefix="scalar-failure-") as temporary:
                directory = Path(temporary)
                (source,) = select_surfaces(system, surface)
                (standalone,) = export_surface(source, directory, False, 1, 1e-5)
                driver = directory / "driver.f90"
                driver.write_text(DRIVER.replace("SURFACE", surface.lower()))
                binary = directory / "test"
                subprocess.run(["gfortran", "-std=f2018", "-O2",
                                str(standalone), str(driver), "-o", str(binary)], check=True, cwd=directory)
                cases = [(2, np.zeros((3, 3)))]
                linear = np.zeros((3, 3))
                linear[:, 0] = linear_axis
                collapsed = linear.copy()
                collapsed[:, 0] = collapsed_axis
                nonfinite = linear.copy()
                nonfinite[2, 2] = np.nan
                cases += [(2, collapsed), (2, nonfinite), (0, linear)]
                if system == "H2O":
                    overflow = linear.copy()
                    overflow[1, 0] = 1e80
                    cases.append((5, overflow))
                if system in ("HeCO", "CNH"):
                    # Place the third body exactly at the diatom's weighted center of mass.
                    masses = [12.0, 15.99491] if system == "HeCO" else [12.0, 14.003074002]
                    center = np.zeros((3, 3))
                    if system == "HeCO":
                        center[:, 0] = [0., -masses[1], masses[0]]
                    else:
                        center[:, 0] = [-masses[1], masses[0], 0.]
                    cases.append((2, center / 16.0))
                rows = []
                expected = []
                for status, geometry in cases:
                    for derivative in (0, 1):
                        rows.append(str(derivative) + " " + " ".join(map(str, geometry.T.ravel())))
                        flags = ["T", "T", "F", "F"] if status else ["F", "F", "T", "T"]
                        expected.append([str(status)] + flags + flags)
                output = subprocess.run([str(binary)], input="\n".join(rows)+"\n", text=True, cwd=directory,
                                        check=True, capture_output=True).stdout
                self.assertEqual([line.split() for line in output.splitlines()], expected)


if __name__ == "__main__":
    unittest.main()
