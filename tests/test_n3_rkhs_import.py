"""Independent release checks for the modern neutral N3 RKHS import."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.units import EV_TO_HARTREE


class N3RKHSImportTests(unittest.TestCase):
    """Verify the immutable parameters against the authors' evaluator."""

    def test_nine_release_energies(self) -> None:
        """Match nine Cartesian geometries evaluated by the released RKHS code."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "n3_4app_rkhs_2024_release.json").read_text()
        )
        driver_source = """
program test_n3_rkhs_import
    use chempeslib_n3_4app_rkhs_2024_pes, only: evaluate
    use chempeslib_kinds,                 only: wp
    implicit none
    real(wp) :: coupling(1,1,3,3), coordinates(3,3), energy(1), gradient(1,3,3)
    integer  :: atom, direction, input_status
    do
        read(*,*,iostat=input_status) ((coordinates(atom,direction), direction=1,3), atom=1,3)
        if( input_status /= 0 ) exit
        call evaluate(coordinates, 0, energy, gradient, coupling)
        write(*,'(ES26.17E3)') energy(1)
    enddo
end program test_n3_rkhs_import
"""
        core = repository / "chempeslib" / "core"
        surface_directory = repository / "chempeslib" / "N3"
        with tempfile.TemporaryDirectory(prefix="chempeslib-n3-rkhs-") as temporary:
            directory = Path(temporary)
            driver = directory / "driver.f90"
            executable = directory / "test_n3_rkhs"
            driver.write_text(driver_source)
            sources = [
                core / "chempeslib_kinds.f90",
                core / "chempeslib_status.f90",
                core / "chempeslib_constants.f90",
                core / "chempeslib_units.f90",
                core / "chempeslib_geometry.f90",
                core / "chempeslib_internal_coordinates.f90",
                core / "chempeslib_finite_difference.f90",
                core / "chempeslib_rkhs.f90",
                surface_directory / "chempeslib_n3_4app_rkhs_1_parameters.f90",
                surface_directory / "chempeslib_n3_4app_rkhs_2_parameters.f90",
                surface_directory / "chempeslib_n3_4app_rkhs_3_parameters.f90",
                surface_directory / "chempeslib_n3_4app_rkhs_runtime.f90",
                surface_directory / "N3_4App_RKHS_2024.f90",
                driver,
            ]
            compiled = subprocess.run(
                [
                    compiler,
                    "-std=f2018",
                    "-O2",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    "-Wno-unused-dummy-argument",
                    *map(str, sources),
                    "-o",
                    str(executable),
                ],
                capture_output=True,
                text=True,
                cwd=directory,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            input_rows = [
                " ".join("{:.17e}".format(value) for value in np.asarray(record["geometry_angstrom"]).flat)
                for record in fixture["records"]
            ]
            completed = subprocess.run(
                [str(executable)],
                input="\n".join(input_rows)+"\n",
                check=True,
                capture_output=True,
                text=True,
            )
        actual_hartree = np.fromstring(completed.stdout, sep=" ")*EV_TO_HARTREE
        expected_hartree = np.asarray([record["energy_hartree"] for record in fixture["records"]])
        np.testing.assert_allclose(actual_hartree, expected_hartree, atol=6.7e-7, rtol=0.0)


if __name__ == "__main__":
    unittest.main()
