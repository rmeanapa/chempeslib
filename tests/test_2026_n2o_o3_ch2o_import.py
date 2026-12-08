"""Independent release checks for the refined N2O, O3, and CH2O batch."""

import json
import math
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from scripts.build_pes import SUPPORT_SOURCES, core_fortran_dependencies


HARTREE_TO_ELECTRONVOLT = 27.211386245981


class N2OO3CH2OImportTests(unittest.TestCase):
    """Compile isolated modern evaluators and compare released checkpoints."""

    @classmethod
    def setUpClass(cls) -> None:
        """Load the reviewed reference values and create an isolated build."""

        cls.repository = Path(__file__).resolve().parents[1]
        fixture = cls.repository/"tests/data/2026_n2o_o3_ch2o_release.json"
        cls.reference = json.loads(fixture.read_text())
        cls.temporary = tempfile.TemporaryDirectory(prefix="chempeslib-2026-batch-")
        cls.executables = {}

    @classmethod
    def tearDownClass(cls) -> None:
        """Remove isolated compiler products."""

        cls.temporary.cleanup()

    def _evaluate(self, system, surface, module_name, coordinates, gradient=False):
        """Compile one evaluator on first use and return energy and gradient."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        coordinates = np.asarray(coordinates, dtype=float)
        natoms = coordinates.shape[0]
        source = self.repository/"chempeslib"/system/(surface+".f90")
        support = tuple(source.parent/name for name in SUPPORT_SOURCES[(system, surface)])
        executable = self.executables.get(surface)
        temporary = Path(self.temporary.name)
        if executable is None:
            driver = temporary/(surface+"_driver.f90")
            driver.write_text(
                """
program test_2026_batch
    use {module_name}, only: evaluate
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: x({natoms},3), p(1), g(1,{natoms},3), d(1,1,{natoms},3)
    integer  :: ios
    read(*,*,iostat=ios) x
    if( ios /= 0 ) error stop 1
    call evaluate(x, 1, p, g, d)
    write(*,'(*(ES26.17E3,1X))') p(1), g(1,:,:)
end program test_2026_batch
""".format(module_name=module_name, natoms=natoms)
            )
            executable = temporary/("test_"+surface.lower())
            core_sources = core_fortran_dependencies(source.read_text(), support)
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
            "{:.17e}".format(value) for value in coordinates.T.reshape(-1)
        )+"\n"
        completed = subprocess.run(
            [str(executable)], input=coordinate_input, check=True,
            capture_output=True, text=True,
        )
        values = np.fromstring(completed.stdout, sep=" ")
        energy = values[0]
        cartesian_gradient = values[1:].reshape((3, natoms)).T
        return (energy, cartesian_gradient) if gradient else energy

    @staticmethod
    def _triatomic_geometry(first_distance, second_distance, angle_degrees):
        """Return a central-atom triatomic geometry from bonds and angle."""

        angle = math.radians(angle_degrees)
        return np.asarray([
            [0.0, 0.0, 0.0],
            [0.0, 0.0, first_distance],
            [second_distance*math.sin(angle), 0.0, second_distance*math.cos(angle)],
        ])

    def test_refined_n2o_surfaces_match_rebuilt_releases(self) -> None:
        """Match both linear and bent checkpoints for all three N2O fits."""

        modules = {
            "N2O_Ames_B1b_2025": "chempeslib_n2o_ames_b1b_2025_pes",
            "N2O_D2n_2026": "chempeslib_n2o_d2n_2026_pes",
            "N2O_D2nB_2026": "chempeslib_n2o_d2nb_2026_pes",
        }
        for surface, module_name in modules.items():
            for point in self.reference[surface]["points"]:
                coordinates = self._triatomic_geometry(
                    point["rnn_angstrom"], point["rno_angstrom"],
                    point["angle_degrees"],
                )
                actual = self._evaluate("N2O", surface, module_name, coordinates)
                self.assertAlmostEqual(
                    actual/HARTREE_TO_ELECTRONVOLT,
                    point["energy_hartree_release"],
                    delta=3.0e-11,
                )

    def test_o3_matches_released_fast_rkhs(self) -> None:
        """Match equilateral and scalene checkpoints from the author release."""

        for point in self.reference["O3_1Ap_RKHS"]["points"]:
            r12, r23, r31 = point["distances_angstrom"]
            third_x = (r31**2+r12**2-r23**2)/(2.0*r12)
            third_y = math.sqrt(r31**2-third_x**2)
            coordinates = [[0.0, 0.0, 0.0], [r12, 0.0, 0.0], [third_x, third_y, 0.0]]
            actual = self._evaluate(
                "O3", "O3_1Ap_RKHS", "chempeslib_o3_1ap_rkhs_pes", coordinates,
            )
            self.assertAlmostEqual(
                actual, point["energy_electronvolt_release"], delta=1.0e-9,
            )

    def test_ch2o_matches_rebuilt_release_energy_and_gradient(self) -> None:
        """Match the released RKHS at training and distributed geometries."""

        for point in self.reference["CH2O_RKHS"]["points"]:
            energy, gradient = self._evaluate(
                "CH2O", "CH2O_RKHS", "chempeslib_ch2o_rkhs_pes",
                point["coordinates_angstrom"], gradient=True,
            )
            self.assertAlmostEqual(
                energy, point["energy_electronvolt_release"], delta=2.0e-6,
            )
            np.testing.assert_allclose(
                gradient,
                point["gradient_electronvolt_per_angstrom_release"],
                atol=1.5e-6,
                rtol=0.0,
            )

    def test_generated_parameter_modules_are_current(self) -> None:
        """Keep all five generated parameter modules synchronized with provenance."""

        completed = subprocess.run(
            [
                __import__("sys").executable,
                str(self.repository/"scripts/generate_2026_n2o_o3_ch2o_parameters.py"),
                "--check",
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(completed.returncode, 0, completed.stdout+completed.stderr)


if __name__ == "__main__":
    unittest.main()
