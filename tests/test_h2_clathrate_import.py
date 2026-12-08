"""Independent regression checks for the fixed-cage H2 clathrate import."""

import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np


class HydrogenClathrateImportTests(unittest.TestCase):
    """Verify the embedded cage and SPC/E interaction against the QML release."""

    @classmethod
    def setUpClass(cls) -> None:
        """Extract the author cage independently from its retained source."""

        cls.repository = Path(__file__).resolve().parents[1]
        source = cls.repository/"tests/data/external_parameters/H2_H2O20/H2_H2On_m.f90"
        assignment = re.compile(
            r"smallc\(\s*([1-3])\s*,\s*([0-9]+)\s*\)\s*=\s*([-+0-9.]+)_Rkind",
            re.IGNORECASE,
        )
        cls.cage = np.empty((3, 60))
        for coordinate, atom, value in assignment.findall(source.read_text()):
            cls.cage[int(coordinate)-1, int(atom)-1] = float(value)

    @classmethod
    def _energy(cls, coordinates_angstrom: np.ndarray) -> float:
        """Evaluate the released equations using shared CODATA conversions."""

        bohr_to_angstrom = 0.529177210544
        hartree_to_inverse_centimeter = 2.0*10973731.568157/100.0
        electronvolt_to_inverse_centimeter = 8065.543937349211
        electronvolt_to_kilojoule_per_mole = 96.48533212331002
        h2 = coordinates_angstrom/bohr_to_angstrom
        center = h2.mean(axis=0)
        energy = 0.0
        for water in range(20):
            oxygen = cls.cage[:, water]
            hydrogen_1 = cls.cage[:, 20+2*water]
            hydrogen_2 = cls.cage[:, 20+2*water+1]
            distance = lambda first, second: np.linalg.norm(first-second)
            distances = np.array([
                distance(oxygen, h2[0]), distance(oxygen, h2[1]), distance(oxygen, center),
                distance(hydrogen_1, h2[0]), distance(hydrogen_1, h2[1]), distance(hydrogen_1, center),
                distance(hydrogen_2, h2[0]), distance(hydrogen_2, h2[1]), distance(hydrogen_2, center),
            ])
            ratio = 3.10134/(distances[2]*0.529177)
            lennard_jones = 4.0*0.430624*(ratio**12-ratio**6)
            coulomb = (
                -0.8476*0.4932/distances[0]+0.4932*-0.8476/distances[1]
                + -0.9864*-0.8476/distances[2]+0.4238*0.4932/distances[3]
                + 0.4238*0.4932/distances[4]+0.4238*-0.9864/distances[5]
                + 0.4238*0.4932/distances[6]+0.4238*0.4932/distances[7]
                + 0.4238*-0.9864/distances[8]
            )
            energy += lennard_jones/electronvolt_to_kilojoule_per_mole*electronvolt_to_inverse_centimeter
            energy += coulomb*hartree_to_inverse_centimeter
        return energy/electronvolt_to_inverse_centimeter

    def test_python_adapter_validates_two_active_hydrogens(self) -> None:
        """Keep the public geometry limited to the two active H2 atoms."""

        from chempeslib.H2_H2O20 import check

        coordinates, _ = check(
            "H2_H2O20", "H2_H2O20_SPCE_2005",
            [["H", 1.0, 2.0, 3.0], ["H", -1.0, -2.0, -3.0]],
        )
        np.testing.assert_allclose(coordinates, [[1.0, 2.0, 3.0], [-1.0, -2.0, -3.0]])

    def test_three_cartesian_release_reconstructions(self) -> None:
        """Match an independent evaluation at centered, translated, and rotated H2 geometries."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        bohr_to_angstrom = 0.529177210544
        bond_bohr = 0.750902458653675/0.529177
        points = [
            np.array([[0.0, 0.0, -bond_bohr/2], [0.0, 0.0, bond_bohr/2]])*bohr_to_angstrom,
            np.array([[0.15, -0.08, -0.3254513788], [0.15, -0.08, 0.4254513788]]),
            np.array([[-0.31, -0.20, 0.11], [0.37, 0.08, -0.05]]),
        ]
        driver_source = """
program test_h2_clathrate_import
    use chempeslib_h2_h2o20_spce_2005_pes, only: evaluate
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: coupling(1,1,2,3), coordinates(2,3), gradient(1,2,3), potential(1)
    integer  :: point
    do point=1, 3
        read(*,*) coordinates
        call evaluate(coordinates, 0, potential, gradient, coupling)
        write(*,'(ES26.17E3)') potential
    enddo
end program test_h2_clathrate_import
"""
        core = self.repository/"chempeslib/core"
        with tempfile.TemporaryDirectory(prefix="chempeslib-h2-clathrate-") as temporary:
            directory = Path(temporary)
            driver = directory/"driver.f90"
            executable = directory/"test_h2_clathrate_import"
            driver.write_text(driver_source)
            compiled = subprocess.run(
                [compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror",
                 str(core/"chempeslib_kinds.f90"), str(core/"chempeslib_constants.f90"),
                 str(core/"chempeslib_units.f90"), str(core/"chempeslib_status.f90"),
                 str(core/"chempeslib_geometry.f90"), str(core/"chempeslib_finite_difference.f90"),
                 str(self.repository/"chempeslib/H2_H2O20/chempeslib_h2_h2o20_parameters.f90"),
                 str(self.repository/"chempeslib/H2_H2O20/H2_H2O20_SPCE_2005.f90"),
                 str(driver), "-o", str(executable)],
                capture_output=True, text=True, cwd=directory,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            completed = subprocess.run(
                [str(executable)],
                input="\n".join(" ".join(str(value) for value in point.ravel(order="F")) for point in points)+"\n",
                check=True, capture_output=True, text=True,
            )
        actual = np.fromstring(completed.stdout, sep=" ")
        np.testing.assert_allclose(actual, [self._energy(point) for point in points], atol=2.0e-13, rtol=0.0)

    def test_generated_cage_is_current(self) -> None:
        """Keep the surface-owned module synchronized with the QML source."""

        completed = subprocess.run(
            [sys.executable, str(self.repository/"scripts/generate_h2_h2o20_parameters.py"), "--check"],
            capture_output=True, text=True,
        )
        self.assertEqual(completed.returncode, 0, completed.stdout+completed.stderr)


if __name__ == "__main__":
    unittest.main()
