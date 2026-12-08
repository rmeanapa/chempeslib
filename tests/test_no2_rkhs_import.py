"""Independent release checks for the modern reactive NO2 RKHS family."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.units import EV_TO_HARTREE
from scripts.capture_library_references import coordinates


class NO2RKHSImportTests(unittest.TestCase):
    """Compare all three immutable fits with the authors' evaluator."""

    def test_nine_release_energies(self) -> None:
        """Match nine physical OON geometries on all released surfaces."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "no2_rkhs_family_release.json").read_text()
        )
        surfaces = {
            "NO2_2Ap_RKHS_2020": "chempeslib_no2_2ap_rkhs_2020_pes",
            "NO2_2App_RKHS_2020": "chempeslib_no2_2app_rkhs_2020_pes",
            "NO2_4Ap_RKHS_2020": "chempeslib_no2_4ap_rkhs_2020_pes",
        }
        driver_template = """
program test_no2_rkhs_import
    use {module_name}, only: evaluate
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: coupling(1,1,3,3), coordinates(3,3), energy(1), gradient(1,3,3)
    integer  :: atom, direction, input_status
    do
        read(*,*,iostat=input_status) ((coordinates(atom,direction), direction=1,3), atom=1,3)
        if( input_status /= 0 ) exit
        call evaluate(coordinates, 0, energy, gradient, coupling)
        write(*,'(ES26.17E3)') energy(1)
    enddo
end program test_no2_rkhs_import
"""
        core = repository / "chempeslib" / "core"
        surface_directory = repository / "chempeslib" / "NO2"
        shared_sources = [
            core / "chempeslib_kinds.f90",
            core / "chempeslib_status.f90",
            core / "chempeslib_constants.f90",
            core / "chempeslib_units.f90",
            core / "chempeslib_geometry.f90",
            core / "chempeslib_internal_coordinates.f90",
            core / "chempeslib_finite_difference.f90",
            core / "chempeslib_rkhs.f90",
            surface_directory / "chempeslib_no2_2ap_o2_parameters.f90",
            surface_directory / "chempeslib_no2_2ap_no_parameters.f90",
            surface_directory / "chempeslib_no2_4ap_o2_parameters.f90",
            surface_directory / "chempeslib_no2_4ap_no_parameters.f90",
            surface_directory / "chempeslib_no2_2app_o2_parameters.f90",
            surface_directory / "chempeslib_no2_2app_no_parameters.f90",
            surface_directory / "chempeslib_no2_rkhs_runtime.f90",
        ]
        input_rows = [
            " ".join("{:.17e}".format(value) for value in np.asarray(coordinates(3, index, system_name="NO2_RKHS")).flat)
            for index in range(1, 10)
        ]
        for surface_name, module_name in surfaces.items():
            with self.subTest(surface=surface_name), tempfile.TemporaryDirectory(
                prefix="chempeslib-no2-rkhs-"
            ) as temporary:
                directory = Path(temporary)
                driver = directory / "driver.f90"
                executable = directory / "test_no2_rkhs"
                driver.write_text(driver_template.format(module_name=module_name))
                compiled = subprocess.run(
                    [
                        compiler,
                        "-std=f2018",
                        "-O2",
                        "-Wall",
                        "-Wextra",
                        "-Werror",
                        "-Wno-unused-dummy-argument",
                        *map(str, shared_sources),
                        str(surface_directory / (surface_name+".f90")),
                        str(driver),
                        "-o",
                        str(executable),
                    ],
                    capture_output=True,
                    text=True,
                    cwd=directory,
                )
                self.assertEqual(compiled.returncode, 0, compiled.stderr)
                completed = subprocess.run(
                    [str(executable)],
                    input="\n".join(input_rows)+"\n",
                    check=True,
                    capture_output=True,
                    text=True,
                )
                actual_hartree = np.fromstring(completed.stdout, sep=" ")*EV_TO_HARTREE
                np.testing.assert_allclose(
                    actual_hartree,
                    fixture["energies_hartree"][surface_name],
                    atol=fixture["absolute_tolerance_hartree"][surface_name],
                    rtol=0.0,
                )


if __name__ == "__main__":
    unittest.main()
