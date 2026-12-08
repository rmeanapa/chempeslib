"""Independent checks for the Cartesian adapter to the QML phenol model."""

import importlib
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


class QuantumModelLibPhenolImportTests(unittest.TestCase):
    """Verify the two-coordinate model without treating it as full-dimensional."""

    @classmethod
    def setUpClass(cls) -> None:
        """Load the upstream reference values retained with the tests."""

        cls.repository = Path(__file__).resolve().parents[1]
        fixture = cls.repository/"tests/data/qml_phenol_release.json"
        cls.reference = json.loads(fixture.read_text())

    @staticmethod
    def _geometry(distance: float, dihedral: float) -> np.ndarray:
        """Construct ordered phenol coordinates with the requested active coordinates."""

        coordinates = np.zeros((13, 3), dtype=float)
        coordinates[0] = [0.0, 0.0, 0.0]
        coordinates[1] = [0.0, 1.0, 0.0]
        coordinates[2:6] = [
            [-1.0, 1.0, 0.0], [-1.5, 0.0, 0.0], [-1.0, -1.0, 0.0], [0.0, -1.0, 0.0]
        ]
        coordinates[6] = [1.0, 0.0, 0.0]
        coordinates[7:12] = coordinates[1:6]+[0.0, 0.0, 1.0]
        coordinates[12] = coordinates[6]+distance*np.array([0.0, np.cos(dihedral), np.sin(dihedral)])
        return coordinates

    def test_python_adapter_preserves_required_atom_order(self) -> None:
        """Pass the full C6H6O geometry through the historical Python boundary."""

        module = importlib.import_module("chempeslib.C6H6O")
        geometry = [
            [symbol, *point]
            for symbol, point in zip("CCCCCCOHHHHHH", self._geometry(1.2, 0.2))
        ]
        coordinates, rank = module.check("C6H6O", "C6H6O_Phenol_Lan_2005_DPEM", geometry)
        np.testing.assert_allclose(coordinates, self._geometry(1.2, 0.2))
        self.assertEqual([int(item[1]) for item in rank], list(range(13)))

    def test_release_matrix_and_adiabatic_energies(self) -> None:
        """Reproduce the matrix and eigenvalues printed by the pinned QML release."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        driver_source = """
program test_qml_phenol_import
    use chempeslib_c6h6o_phenol_lan_2005_dpem_pes, only: evaluate_diabatic => evaluate
    use chempeslib_c6h6o_phenol_lan_2005_pes,      only: evaluate_adiabatic => evaluate
    use chempeslib_kinds,                           only: wp
    implicit none
    real(wp) :: coupling(3,3,13,3), coordinates(13,3), diabatic_gradient(3,3,13,3)
    real(wp) :: energies(3), gradient(3,13,3), matrix(3,3)
    read(*,*) coordinates
    call evaluate_diabatic(coordinates, 0, matrix, diabatic_gradient)
    call evaluate_adiabatic(coordinates, 0, energies, gradient, coupling)
    write(*,'(12(ES26.17E3,1X))') matrix, energies
end program test_qml_phenol_import
"""
        core = self.repository/"chempeslib/core"
        system = self.repository/"chempeslib/C6H6O"
        with tempfile.TemporaryDirectory(prefix="chempeslib-qml-phenol-") as temporary:
            directory = Path(temporary)
            driver = directory/"driver.f90"
            executable = directory/"test_qml_phenol_import"
            driver.write_text(driver_source)
            sources = [
                core/"chempeslib_kinds.f90", core/"chempeslib_constants.f90",
                core/"chempeslib_status.f90", core/"chempeslib_geometry.f90",
                core/"chempeslib_finite_difference.f90", core/"chempeslib_dsyev.f90",
                core/"chempeslib_linear_algebra.f90", system/"chempeslib_phenol_lan_2005.f90",
                system/"C6H6O_Phenol_Lan_2005_DPEM.f90", system/"C6H6O_Phenol_Lan_2005.f90",
                driver,
            ]
            compiled = subprocess.run(
                [compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror", *map(str, sources),
                 "-o", str(executable)],
                capture_output=True, text=True, cwd=directory,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            geometry = self._geometry(
                self.reference["distance_angstrom"], self.reference["dihedral_radian"]
            )
            completed = subprocess.run(
                [str(executable)], input=" ".join(map(str, geometry.ravel(order="F")))+"\n",
                check=True, capture_output=True, text=True,
            )
        values = np.fromstring(completed.stdout, sep=" ")
        matrix = values[:9].reshape((3, 3), order="F")
        np.testing.assert_allclose(matrix, self.reference["diabatic_matrix_ev"], atol=5.0e-7, rtol=0.0)
        np.testing.assert_allclose(values[9:], self.reference["adiabatic_energies_ev"], atol=5.0e-7, rtol=0.0)

    def test_cartesian_construction_preserves_bond_under_periodic_rotation(self) -> None:
        """Keep the active O--H bond fixed while rotating its dihedral branch."""

        first = self._geometry(1.2, 0.2)
        second = self._geometry(1.2, np.pi+0.2)
        first_distance = np.linalg.norm(first[6]-first[12])
        second_distance = np.linalg.norm(second[6]-second[12])
        self.assertAlmostEqual(first_distance, second_distance)
        self.assertAlmostEqual(first_distance, 1.2)


if __name__ == "__main__":
    unittest.main()
