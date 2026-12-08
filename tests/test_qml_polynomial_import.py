"""Independent regression checks for embedded QuantumModelLib polynomials."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


class QuantumModelLibPolynomialImportTests(unittest.TestCase):
    """Verify four file-backed QML models after embedding their coefficients."""

    def test_python_adapters_validate_each_composition(self) -> None:
        """Order the three new tetratomic systems deterministically."""

        from chempeslib.H2NSi import check as check_h2nsi
        from chempeslib.H2SiN import check as check_h2sin
        from chempeslib.HNNHp import check as check_hnnhp

        h2sin, _ = check_h2sin(
            "H2SiN", "H2SiN_RCCSDT_F12a_2011",
            [["H", 3, 0, 0], ["N", 2, 0, 0], ["Si", 1, 0, 0], ["H", 4, 0, 0]],
        )
        h2nsi, _ = check_h2nsi(
            "H2NSi", "H2NSi_RCCSDT_F12a_2011",
            [["H", 3, 0, 0], ["Si", 2, 0, 0], ["N", 1, 0, 0], ["H", 4, 0, 0]],
        )
        hnnhp, _ = check_hnnhp(
            "HNNHp", "HNNHp_CC5_2009",
            [["H", -1, 0, 0], ["N", 0, 0, 0], ["H", 3, 0, 0], ["N", 2, 0, 0]],
        )
        np.testing.assert_allclose(h2sin[:, 0], [1, 2, 3, 4])
        np.testing.assert_allclose(h2nsi[:, 0], [1, 2, 3, 4])
        np.testing.assert_allclose(hnnhp[:, 0], [0, 2, -1, 3])

    def test_embedded_models_match_release_coefficients(self) -> None:
        """Match independently evaluated QML coefficient-table energies."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "qml_polynomial_release.json").read_text()
        )
        core = repository / "chempeslib" / "core"
        common_sources = [
            core / "chempeslib_kinds.f90", core / "chempeslib_constants.f90",
            core / "chempeslib_units.f90", core / "chempeslib_status.f90",
            core / "chempeslib_geometry.f90", core / "chempeslib_internal_coordinates.f90",
            core / "chempeslib_finite_difference.f90", core / "chempeslib_polynomials.f90",
        ]
        driver_template = """
program test_qml_polynomial
    use {module},        only: evaluate
    use chempeslib_kinds, only: wp
    use chempeslib_units, only: hartree_to_electronvolt
    implicit none
    real(wp) :: coupling(1,1,{natoms},3), gradient(1,{natoms},3)
    real(wp) :: potential(1), coordinates({natoms},3)
    integer  :: atom
    do atom=1, {natoms}
        read(*,*) coordinates(atom,:)
    enddo
    call evaluate(coordinates, 0, potential, gradient, coupling)
    write(*,'(ES26.17E3)') potential(1)/hartree_to_electronvolt
end program test_qml_polynomial
"""
        with tempfile.TemporaryDirectory(prefix="chempeslib-qml-polynomial-") as temporary:
            directory = Path(temporary)
            for case in fixture["cases"]:
                with self.subTest(surface=case["surface"]):
                    natoms = len(case["coordinates"])
                    driver = directory / "driver.f90"
                    executable = directory / "test_qml_polynomial"
                    driver.write_text(driver_template.format(module=case["module"], natoms=natoms))
                    system_directory = repository / "chempeslib" / case["system"]
                    compiled = subprocess.run(
                        [compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror",
                         "-Wno-unused-dummy-argument", *(str(path) for path in common_sources),
                         str(system_directory / case["parameters"]),
                         str(system_directory / (case["surface"]+".f90")),
                         str(driver), "-o", str(executable)],
                        capture_output=True, text=True, cwd=directory,
                    )
                    self.assertEqual(compiled.returncode, 0, compiled.stderr)
                    input_values = "\n".join(
                        " ".join(str(value) for value in row) for row in case["coordinates"]
                    )+"\n"
                    completed = subprocess.run(
                        [str(executable)], input=input_values, check=True,
                        capture_output=True, text=True,
                    )
                    self.assertAlmostEqual(float(completed.stdout), case["energy"], delta=2.0e-12)


if __name__ == "__main__":
    unittest.main()
