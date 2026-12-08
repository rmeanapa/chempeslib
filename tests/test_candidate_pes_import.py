"""Independent release checks for the CO2--CO and OH3-CXZ imports."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


BOHR_TO_ANGSTROM = 0.529177210544


class CandidatePotentialImportTests(unittest.TestCase):
    """Compare modern self-contained evaluators with their released programs."""

    @classmethod
    def setUpClass(cls) -> None:
        """Load immutable release checkpoints and locate the repository."""

        cls.repository = Path(__file__).resolve().parents[1]
        fixture = cls.repository/"tests/data/candidate_pes_release.json"
        cls.reference = json.loads(fixture.read_text())
        cls.build_directory = tempfile.TemporaryDirectory(
            prefix="chempeslib-candidate-pes-"
        )
        cls.executables = {}

    @classmethod
    def tearDownClass(cls) -> None:
        """Remove the isolated evaluator build products."""

        cls.build_directory.cleanup()

    def _evaluate(self, system, surface, module_name, coordinates, gradient=False):
        """Compile an isolated evaluator and return one energy and gradient."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        atom_count = len(coordinates)
        driver_source = """
program test_candidate_pes
    use {module_name}, only: evaluate
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: x({atom_count},3), p(1), g(1,{atom_count},3), d(1,1,{atom_count},3)
    integer  :: atom, ios
    read(*,*,iostat=ios) x
    if( ios /= 0 ) error stop 1
    call evaluate(x, {igrad}, p, g, d)
    write(*,'(ES26.17E3)') p(1)
    do atom=1, {atom_count}
        write(*,'(3(ES26.17E3,1X))') g(1,atom,:)
    enddo
end program test_candidate_pes
""".format(
            module_name=module_name,
            atom_count=atom_count,
            igrad=1 if gradient else 0,
        )
        core = self.repository/"chempeslib/core"
        system_directory = self.repository/"chempeslib"/system
        parameter_source = {
            "CO2CO_FINN_2025": "chempeslib_co2co_finn_2025_parameters.f90",
            "OH3_CXZ_2013": "chempeslib_oh3_cxz_2013_parameters.f90",
        }[surface]
        sources = [
            core/"chempeslib_kinds.f90",
            core/"chempeslib_constants.f90",
            core/"chempeslib_units.f90",
            core/"chempeslib_status.f90",
            core/"chempeslib_geometry.f90",
            core/"chempeslib_neural_network.f90",
        ]
        if surface == "OH3_CXZ_2013":
            sources.append(core/"chempeslib_finite_difference.f90")
        sources.extend([
            system_directory/parameter_source,
            system_directory/(surface+".f90"),
        ])
        executable_key = (surface, gradient)
        temporary_path = Path(self.build_directory.name)
        executable = self.executables.get(executable_key)
        if executable is None:
            driver = temporary_path/"driver.f90"
            executable = temporary_path/("test_"+surface.lower())
            driver.write_text(driver_source)
            compiled = subprocess.run(
                [
                    compiler,
                    "-std=f2018",
                    "-O2",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    *map(str, sources),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                capture_output=True,
                text=True,
                cwd=temporary_path,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            self.executables[executable_key] = executable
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
        values = np.fromstring(completed.stdout, sep=" ")
        return values[0], values[1:].reshape((atom_count, 3))

    def test_co2co_matches_nine_released_geometries(self) -> None:
        """Match the released evaluator after the documented CODATA update."""

        for point in self.reference["CO2CO_FINN_2025"]["points"]:
            energy, gradient = self._evaluate(
                "CO2CO",
                "CO2CO_FINN_2025",
                "chempeslib_co2co_finn_2025_pes",
                point["coordinates_angstrom"],
                gradient=True,
            )
            self.assertAlmostEqual(
                energy,
                point["energy_electronvolt_release"],
                delta=4.0e-6,
            )
            np.testing.assert_allclose(
                gradient,
                point["gradient_electronvolt_per_angstrom_release"],
                atol=4.0e-5,
                rtol=0.0,
            )

    def test_oh3_matches_ten_released_reaction_path_points(self) -> None:
        """Match the complete released network algebra with canonical output units."""

        for point in self.reference["OH3_CXZ_2013"]["points"]:
            coordinates = np.asarray(point["coordinates_bohr"])*BOHR_TO_ANGSTROM
            energy, _ = self._evaluate(
                "OH3",
                "OH3_CXZ_2013",
                "chempeslib_oh3_cxz_2013_pes",
                coordinates,
            )
            expected = point["energy_hartree_release"]*27.2116
            self.assertAlmostEqual(energy, expected, delta=8.0e-13)

    def test_parameter_modules_are_reproducible(self) -> None:
        """Keep embedded parameters synchronized with the released files."""

        completed = subprocess.run(
            [
                __import__("sys").executable,
                str(self.repository/"scripts/generate_embedded_network_parameters.py"),
                "--check",
            ],
            capture_output=True,
            text=True,
        )
        self.assertEqual(completed.returncode, 0, completed.stdout+completed.stderr)

    def test_cn2_release_records_the_missing_arrangements(self) -> None:
        """Prevent an incomplete CN2 release from being represented as a global PES."""

        record = self.reference["CN2_RKHS_2021"]
        self.assertEqual(record["status"], "blocked_incomplete_release")
        self.assertEqual(len(record["missing_files"]), 6)


if __name__ == "__main__":
    unittest.main()
