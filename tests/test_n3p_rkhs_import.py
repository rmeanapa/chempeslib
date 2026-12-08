"""Independent release checks for the modern N3+ RKHS import."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.units import EV_TO_HARTREE


class N3pRKHSImportTests(unittest.TestCase):
    """Verify the immutable RKHS data and released fast-cache energies."""

    def test_nine_release_energies(self) -> None:
        """Match nine geometries evaluated by the authors' fast RKHS code."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (
                repository
                / "tests"
                / "data"
                / "n3p_ccsdt_f12b_avqz_2020_release.json"
            ).read_text()
        )
        family = json.loads(
            (
                repository
                / "tests"
                / "data"
                / "n3p_rkhs_family_release.json"
            ).read_text()
        )
        surfaces = {
            "N3p_CCSDT_F12b_aVQZ_2020": (
                "chempeslib_n3p_ccsdt_f12b_avqz_2020_pes",
                "chempeslib_n3p_ccsdt_f12b_avqz_parameters.f90",
            ),
            "N3p_CCSDT_F12b_aVTZ_2020": (
                "chempeslib_n3p_ccsdt_f12b_avtz_2020_pes",
                "chempeslib_n3p_ccsdt_f12b_avtz_parameters.f90",
            ),
            "N3p_MRCISD_F12_aVTZ_2020": (
                "chempeslib_n3p_mrcisd_f12_avtz_2020_pes",
                "chempeslib_n3p_mrcisd_f12_avtz_parameters.f90",
            ),
            "N3p_MRCISD_aVTZ_2020": (
                "chempeslib_n3p_mrcisd_avtz_2020_pes",
                "chempeslib_n3p_mrcisd_avtz_parameters.f90",
            ),
        }
        driver_template = """
program test_n3p_rkhs_import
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
end program test_n3p_rkhs_import
"""
        core = repository / "chempeslib" / "core"
        surface_directory = repository / "chempeslib" / "N3p"
        input_rows = [
            " ".join(
                "{:.17e}".format(value)
                for value in np.asarray(record["geometry_angstrom"]).flat
            )
            for record in fixture["records"]
        ]
        for surface_name, (module_name, parameter_name) in surfaces.items():
            with self.subTest(surface=surface_name), tempfile.TemporaryDirectory(
                prefix="chempeslib-n3p-rkhs-"
            ) as temporary:
                directory = Path(temporary)
                driver = directory / "driver.f90"
                executable = directory / "test_n3p_rkhs"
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
                        str(core / "chempeslib_kinds.f90"),
                        str(core / "chempeslib_status.f90"),
                        str(core / "chempeslib_constants.f90"),
                        str(core / "chempeslib_units.f90"),
                        str(core / "chempeslib_geometry.f90"),
                        str(core / "chempeslib_internal_coordinates.f90"),
                        str(core / "chempeslib_finite_difference.f90"),
                        str(core / "chempeslib_rkhs.f90"),
                        str(surface_directory / parameter_name),
                        str(surface_directory / "chempeslib_n3p_rkhs_runtime.f90"),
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
                expected_hartree = np.asarray(
                    family["energies_hartree"][surface_name]
                )
                np.testing.assert_allclose(
                    actual_hartree,
                    expected_hartree,
                    # Portable direct contractions replace the release's
                    # compiler-specific pre-summed caches.
                    atol=family["absolute_tolerance_hartree"][surface_name],
                    rtol=0.0,
                )


if __name__ == "__main__":
    unittest.main()
