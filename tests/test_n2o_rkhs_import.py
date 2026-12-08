"""Independent release checks for the modern triplet N2O RKHS family."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.units import EV_TO_HARTREE
from scripts.capture_library_references import coordinates


class N2ORKHSImportTests(unittest.TestCase):
    """Compare both immutable triplet fits with the authors' evaluator."""

    def test_nine_release_energies(self) -> None:
        """Match nine physical NNO geometries on both triplet surfaces."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "n2o_rkhs_family_release.json").read_text()
        )
        surfaces = {
            "N2O_3Ap_RKHS_2020": "chempeslib_n2o_3ap_rkhs_2020_pes",
            "N2O_3App_RKHS_2020": "chempeslib_n2o_3app_rkhs_2020_pes",
        }
        driver_template = """
program test_n2o_rkhs_import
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
end program test_n2o_rkhs_import
"""
        core = repository / "chempeslib" / "core"
        surface_directory = repository / "chempeslib" / "N2O"
        shared_sources = [
            core / "chempeslib_kinds.f90",
            core / "chempeslib_status.f90",
            core / "chempeslib_constants.f90",
            core / "chempeslib_units.f90",
            core / "chempeslib_geometry.f90",
            core / "chempeslib_internal_coordinates.f90",
            core / "chempeslib_finite_difference.f90",
            core / "chempeslib_rkhs.f90",
            surface_directory / "chempeslib_n2o_3ap_n2_parameters.f90",
            surface_directory / "chempeslib_n2o_3ap_no_parameters.f90",
            surface_directory / "chempeslib_n2o_3app_n2_parameters.f90",
            surface_directory / "chempeslib_n2o_3app_no_parameters.f90",
            surface_directory / "chempeslib_n2o_rkhs_runtime.f90",
        ]
        input_rows = [
            " ".join("{:.17e}".format(value) for value in np.asarray(coordinates(3, index, system_name="N2O_RKHS")).flat)
            for index in range(1, 10)
        ]
        for surface_name, module_name in surfaces.items():
            with self.subTest(surface=surface_name), tempfile.TemporaryDirectory(
                prefix="chempeslib-n2o-rkhs-"
            ) as temporary:
                directory = Path(temporary)
                driver = directory / "driver.f90"
                executable = directory / "test_n2o_rkhs"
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
