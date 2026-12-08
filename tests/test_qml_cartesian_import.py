"""Independent regression checks for the Cartesian HONO and NO3 QML imports."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


class QuantumModelLibCartesianImportTests(unittest.TestCase):
    """Verify the full-dimensional QML batch against upstream release values."""

    def test_python_adapters_validate_and_reorder(self) -> None:
        """Expose deterministic O-N-H-O and N-O-O-O atom ordering."""

        from chempeslib.HNO2 import check as check_hno2
        from chempeslib.NO3 import check as check_no3

        hono, _ = check_hno2(
            "HNO2", "HNO2_Richter_2004",
            [["H", 2.0, 0.0, 0.0], ["O", 0.0, 0.0, 0.0],
             ["O", 3.0, 0.0, 0.0], ["N", 1.0, 0.0, 0.0]],
        )
        no3, _ = check_no3(
            "NO3", "NO3_2Epp_Viel_2017_DPEM",
            [["O", 1.0, 0.0, 0.0], ["N", 0.0, 0.0, 0.0],
             ["O", 2.0, 0.0, 0.0], ["O", 3.0, 0.0, 0.0]],
        )
        np.testing.assert_allclose(hono[:, 0], [0.0, 1.0, 2.0, 3.0])
        np.testing.assert_allclose(no3[:, 0], [0.0, 1.0, 2.0, 3.0])

    def test_upstream_release_values(self) -> None:
        """Match two HONO energies and two NO3 diabatic matrices from QML."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "qml_cartesian_release.json").read_text()
        )
        driver_source = """
program test_qml_cartesian_import
    use chempeslib_hono_polynomial, only: evaluate_hono_internal
    use chempeslib_kinds, only: wp
    use chempeslib_no3_jcp2017_kernel, only: evaluate_no3_diabatic_hartree
    implicit none
    real(wp) :: coordinates(0:3,3), energy, matrix(2,2), q(6)
    integer  :: point
    do point=1, 2
        read(*,*) q
        call evaluate_hono_internal(q, energy)
        write(*,'(ES26.17E3)') energy
    enddo
    do point=1, 2
        read(*,*) coordinates
        call evaluate_no3_diabatic_hartree(coordinates, matrix)
        write(*,'(4(ES26.17E3,1X))') matrix
    enddo
end program test_qml_cartesian_import
"""
        input_rows = []
        expected = []
        for coordinates, energy in fixture["hono"]:
            input_rows.append(" ".join(str(value) for value in coordinates))
            expected.append(energy)
        for record in fixture["no3"]:
            coordinates = np.asarray(record["coordinates_bohr"], dtype=float)
            input_rows.append(" ".join(str(value) for value in coordinates.ravel(order="F")))
            expected.extend(np.asarray(record["matrix_hartree"], dtype=float).ravel(order="F"))
        core = repository / "chempeslib" / "core"
        with tempfile.TemporaryDirectory(prefix="chempeslib-qml-cartesian-") as temporary:
            directory = Path(temporary)
            driver = directory / "driver.f90"
            executable = directory / "test_qml_cartesian_import"
            driver.write_text(driver_source)
            compiled = subprocess.run(
                [compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror",
                 str(core / "chempeslib_kinds.f90"),
                 str(core / "chempeslib_constants.f90"),
                 str(core / "chempeslib_dsyev.f90"),
                 str(core / "chempeslib_linear_algebra.f90"),
                 str(repository / "chempeslib" / "HNO2" / "chempeslib_hono_polynomial.f90"),
                 str(repository / "chempeslib" / "NO3" / "chempeslib_no3_jcp2017_kernel.f90"),
                 str(driver), "-o", str(executable)],
                capture_output=True, text=True, cwd=directory,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            completed = subprocess.run(
                [str(executable)], input="\n".join(input_rows)+"\n",
                check=True, capture_output=True, text=True,
            )
        actual = np.fromstring(completed.stdout, sep=" ")
        np.testing.assert_allclose(actual, expected, atol=2.0e-14, rtol=0.0)


if __name__ == "__main__":
    unittest.main()
