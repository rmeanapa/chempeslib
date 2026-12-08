"""Independent release checks for the NaH2p, AgAuHm, N2O, and CS2 batch."""

import json
import math
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from scripts.build_pes import SUPPORT_SOURCES, core_fortran_dependencies


BOHR_TO_ANGSTROM = 0.529177210544
HARTREE_TO_ELECTRONVOLT = 27.211386245981
HARTREE_TO_INVERSE_CENTIMETER = 219474.63136314


class SpectroscopicBatchImportTests(unittest.TestCase):
    """Compile isolated evaluators and compare them with rebuilt releases."""

    @classmethod
    def setUpClass(cls) -> None:
        """Load reviewed checkpoints and create an isolated build directory."""

        cls.repository = Path(__file__).resolve().parents[1]
        fixture = cls.repository/"tests/data/spectroscopic_batch_release.json"
        cls.reference = json.loads(fixture.read_text())
        cls.temporary = tempfile.TemporaryDirectory(prefix="chempeslib-spectroscopic-batch-")
        cls.executables = {}

    @classmethod
    def tearDownClass(cls) -> None:
        """Remove isolated compiler products."""

        cls.temporary.cleanup()

    def _evaluate(self, system, surface, module_name, coordinates):
        """Compile one evaluator on first use and return its energy in eV."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        source = self.repository/"chempeslib"/system/(surface+".f90")
        support = tuple(
            source.parent/name
            for name in SUPPORT_SOURCES[(system, surface)]
        )
        executable = self.executables.get(surface)
        temporary = Path(self.temporary.name)
        if executable is None:
            driver = temporary/(surface+"_driver.f90")
            driver.write_text(
                """
program test_spectroscopic_batch
    use {module_name}, only: evaluate
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: x(3,3), p(1), g(1,3,3), d(1,1,3,3)
    integer  :: ios
    read(*,*,iostat=ios) x
    if( ios /= 0 ) error stop 1
    call evaluate(x, 0, p, g, d)
    write(*,'(ES26.17E3)') p(1)
end program test_spectroscopic_batch
""".format(module_name=module_name)
            )
            executable = temporary/("test_"+surface.lower())
            source_text = source.read_text()
            core_sources = core_fortran_dependencies(source_text, support)
            compiled = subprocess.run(
                [
                    compiler,
                    "-std=f2018",
                    "-O2",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    *map(str, core_sources),
                    *map(str, support),
                    str(source),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                capture_output=True,
                text=True,
                cwd=temporary,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            self.executables[surface] = executable
        coordinate_input = " ".join(
            "{:.17e}".format(value)
            for value in np.asarray(coordinates, dtype=float).T.reshape(-1)
        )+"\n"
        completed = subprocess.run(
            [str(executable)],
            input=coordinate_input,
            check=True,
            capture_output=True,
            text=True,
        )
        return float(completed.stdout)

    @staticmethod
    def _triatomic_geometry(first_distance, second_distance, angle_degrees):
        """Return a central-atom triatomic geometry from two bonds and an angle."""

        angle = math.radians(angle_degrees)
        return np.asarray([
            [0.0, 0.0, 0.0],
            [0.0, 0.0, first_distance],
            [second_distance*math.sin(angle), 0.0, second_distance*math.cos(angle)],
        ])

    def test_nah2p_matches_rebuilt_release(self) -> None:
        """Match the released RKHS and spline after the documented CODATA update."""

        for point in self.reference["NaH2p_3D_RKHS_2008"]["points"]:
            bond = point["diatomic_distance_bohr"]*BOHR_TO_ANGSTROM
            radius = point["jacobi_distance_bohr"]*BOHR_TO_ANGSTROM
            angle = math.radians(point["angle_degrees"])
            coordinates = np.asarray([
                [0.0, 0.0, -0.5*bond],
                [0.0, 0.0, 0.5*bond],
                [-radius*math.sin(angle), 0.0, -radius*math.cos(angle)],
            ])
            actual_ev = self._evaluate(
                "NaH2p", "NaH2p_3D_RKHS_2008",
                "chempeslib_nah2p_3d_rkhs_2008_pes", coordinates,
            )
            actual_inverse_cm = actual_ev/HARTREE_TO_ELECTRONVOLT*HARTREE_TO_INVERSE_CENTIMETER
            self.assertAlmostEqual(
                actual_inverse_cm,
                point["energy_inverse_centimeter_release"],
                delta=1.1e-2,
            )

    def test_agauhm_matches_rebuilt_network(self) -> None:
        """Match the released AgAuH- network at two triangular geometries."""

        for point in self.reference["AgAuHm_NN_2024"]["points"]:
            hydrogen_silver, silver_gold, gold_hydrogen = point["distances_angstrom"]
            gold_x = (
                hydrogen_silver**2+gold_hydrogen**2-silver_gold**2
            )/(2.0*hydrogen_silver)
            gold_y = math.sqrt(gold_hydrogen**2-gold_x**2)
            coordinates = np.asarray([
                [0.0, 0.0, 0.0],
                [hydrogen_silver, 0.0, 0.0],
                [gold_x, gold_y, 0.0],
            ])
            actual = self._evaluate(
                "AgAuHm", "AgAuHm_NN_2024",
                "chempeslib_agauhm_nn_2024_pes", coordinates,
            )
            self.assertAlmostEqual(actual, point["energy_electronvolt_release"], delta=2.0e-12)

    def test_n2o_ames1_matches_rebuilt_release(self) -> None:
        """Match the released asymmetric Ames-1 evaluator at two geometries."""

        for point in self.reference["N2O_Ames1_2023"]["points"]:
            coordinates = self._triatomic_geometry(
                *point["distances_angstrom"], point["angle_degrees"]
            )
            actual_ev = self._evaluate(
                "N2O", "N2O_Ames1_2023",
                "chempeslib_n2o_ames1_2023_pes", coordinates,
            )
            self.assertAlmostEqual(
                actual_ev/HARTREE_TO_ELECTRONVOLT,
                point["energy_hartree_release"],
                delta=3.0e-11,
            )

    def test_cs2_ames1_matches_rebuilt_release(self) -> None:
        """Match the released exchange-symmetric Ames-1 evaluator at two geometries."""

        for point in self.reference["CS2_Ames1_2024"]["points"]:
            coordinates = self._triatomic_geometry(
                *point["distances_angstrom"], point["angle_degrees"]
            )
            actual_ev = self._evaluate(
                "CS2", "CS2_Ames1_2024",
                "chempeslib_cs2_ames1_2024_pes", coordinates,
            )
            self.assertAlmostEqual(
                actual_ev/HARTREE_TO_ELECTRONVOLT,
                point["energy_hartree_release"],
                delta=3.0e-11,
            )

    def test_generated_parameter_modules_are_current(self) -> None:
        """Keep all four generated parameter modules synchronized with provenance."""

        completed = subprocess.run(
            [
                __import__("sys").executable,
                str(self.repository/"scripts/generate_spectroscopic_batch_parameters.py"),
                "--check",
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(completed.returncode, 0, completed.stdout+completed.stderr)


if __name__ == "__main__":
    unittest.main()
