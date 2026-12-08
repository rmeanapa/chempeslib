"""Independent checks for the QML argon Buckingham potential import."""

import importlib
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


class QuantumModelLibArgonImportTests(unittest.TestCase):
    """Verify the Cartesian evaluator against QML value and derivative checkpoints."""

    @classmethod
    def setUpClass(cls) -> None:
        """Load the retained upstream checkpoint."""

        cls.repository = Path(__file__).resolve().parents[1]
        fixture = cls.repository/"tests/data/qml_ar2_buckingham_release.json"
        cls.reference = json.loads(fixture.read_text())

    def test_python_adapter_requires_two_argon_atoms(self) -> None:
        """Accept Ar2 without reordering and reject a different composition."""

        module = importlib.import_module("chempeslib.Ar2")
        coordinates, rank = module.check(
            "Ar2", "Ar2_Buckingham_1938", [["Ar", 0.0, 0.0, 0.0], ["Ar", 3.7, 0.0, 0.0]]
        )
        np.testing.assert_allclose(coordinates, [[0.0, 0.0, 0.0], [3.7, 0.0, 0.0]])
        self.assertEqual([int(item[1]) for item in rank], [0, 1])
        with self.assertRaises(ValueError):
            module.check("Ar2", "Ar2_Buckingham_1938", [["Ar", 0.0, 0.0, 0.0], ["Ne", 3.7, 0.0, 0.0]])

    def test_release_energy_and_radial_derivatives(self) -> None:
        """Match the QML energy and first two radial derivatives at seven bohr."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        driver_source = """
program test_qml_ar2_buckingham_import
    use chempeslib_ar2_buckingham_1938_pes, only: evaluate
    use chempeslib_kinds,                       only: wp
    use chempeslib_units,                       only: bohr_to_angstrom, hartree_to_electronvolt
    implicit none
    real(wp), parameter :: step_bohr = 1.0e-4_wp
    real(wp) :: coupling(1,1,2,3), coordinates(2,3), energy(1), gradient(1,2,3)
    real(wp) :: backward_derivative, forward_derivative
    coordinates      = 0.0_wp
    coordinates(2,1) = 7.0_wp*bohr_to_angstrom
    call evaluate(coordinates, 1, energy, gradient, coupling)
    coordinates(2,1) = (7.0_wp-step_bohr)*bohr_to_angstrom
    call evaluate(coordinates, 1, energy, gradient, coupling)
    backward_derivative = gradient(1,2,1)*bohr_to_angstrom/hartree_to_electronvolt
    coordinates(2,1) = (7.0_wp+step_bohr)*bohr_to_angstrom
    call evaluate(coordinates, 1, energy, gradient, coupling)
    forward_derivative = gradient(1,2,1)*bohr_to_angstrom/hartree_to_electronvolt
    coordinates(2,1) = 7.0_wp*bohr_to_angstrom
    call evaluate(coordinates, 1, energy, gradient, coupling)
    write(*,'(3(ES26.17E3,1X))') energy(1)/hartree_to_electronvolt, &
        & gradient(1,2,1)*bohr_to_angstrom/hartree_to_electronvolt, &
        & (forward_derivative-backward_derivative)/(2.0_wp*step_bohr)
end program test_qml_ar2_buckingham_import
"""
        core = self.repository/"chempeslib/core"
        source = self.repository/"chempeslib/Ar2/Ar2_Buckingham_1938.f90"
        with tempfile.TemporaryDirectory(prefix="chempeslib-qml-ar2-") as temporary:
            directory = Path(temporary)
            driver = directory/"driver.f90"
            executable = directory/"test_qml_ar2"
            driver.write_text(driver_source)
            compiled = subprocess.run(
                [compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror",
                 str(core/"chempeslib_kinds.f90"), str(core/"chempeslib_constants.f90"),
                 str(core/"chempeslib_units.f90"), str(core/"chempeslib_geometry.f90"),
                 str(source), str(driver), "-o", str(executable)],
                capture_output=True, text=True, cwd=directory,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            completed = subprocess.run([str(executable)], check=True, capture_output=True, text=True)
        energy, derivative, second_derivative = np.fromstring(completed.stdout, sep=" ")
        self.assertAlmostEqual(energy, self.reference["energy_hartree"], places=15)
        self.assertAlmostEqual(
            derivative, self.reference["derivative_hartree_per_bohr"], places=15
        )
        np.testing.assert_allclose(
            second_derivative,
            self.reference["second_derivative_hartree_per_bohr2"],
            atol=2.0e-11,
            rtol=0.0,
        )


if __name__ == "__main__":
    unittest.main()
