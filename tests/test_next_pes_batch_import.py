"""Independent release checks for the H4, H2S+, NaH2, and HOSi batch."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


BOHR_TO_ANGSTROM = 0.529177210544
HARTREE_TO_ELECTRONVOLT = 27.211386245981


class NextPotentialBatchImportTests(unittest.TestCase):
    """Rebuild each modern evaluator and compare it with independent evidence."""

    @classmethod
    def setUpClass(cls) -> None:
        """Load the reviewed release checkpoints and locate the repository."""

        cls.repository = Path(__file__).resolve().parents[1]
        fixture = cls.repository/"tests/data/next_pes_batch_release.json"
        cls.reference = json.loads(fixture.read_text())

    def _evaluate(self, system, surface, module_name, coordinates, state_count=1):
        """Compile one isolated evaluator and return its energy or diabatic matrix."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        atom_count = len(coordinates)
        if state_count == 1:
            result_declaration = (
                "real(wp) :: p(1), g(1,{0},3), d(1,1,{0},3)".format(atom_count)
            )
            evaluation = "call evaluate(x, 0, p, g, d)"
            output = "write(*,'(ES26.17E3)') p"
        else:
            result_declaration = (
                "real(wp) :: u({0},{0}), ug({0},{0},{1},3)".format(
                    state_count, atom_count
                )
            )
            evaluation = "call evaluate(x, 0, u, ug)"
            output = "write(*,'(*(ES26.17E3,1X))') u"
        assignments = "\n".join(
            "    x({0},:) = [{1:.17e}_wp, {2:.17e}_wp, {3:.17e}_wp]".format(
                index, *point
            )
            for index, point in enumerate(coordinates, 1)
        )
        driver_source = """
program test_next_pes_batch
    use {module_name}, only: evaluate
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: x({atom_count},3)
    {result_declaration}
{assignments}
    {evaluation}
    {output}
end program test_next_pes_batch
""".format(
            module_name=module_name,
            atom_count=atom_count,
            result_declaration=result_declaration,
            assignments=assignments,
            evaluation=evaluation,
            output=output,
        )
        core = self.repository/"chempeslib/core"
        directory = self.repository/"chempeslib"/system
        parameter_name = "chempeslib_{}_parameters.f90".format(
            {
                "H4_PIPNN_2024": "h4_pipnn_2024",
                "H2Sp_2QApp_NN_2025_DPEM": "h2sp_2qapp_nn_2025",
                "NaH2_NN_2024": "nah2_nn_2024",
                "HOSi_MBE_2024": "hosi_mbe_2024",
            }[surface]
        )
        with tempfile.TemporaryDirectory(prefix="chempeslib-next-pes-batch-") as temporary:
            temporary_path = Path(temporary)
            driver = temporary_path/"driver.f90"
            executable = temporary_path/"test_next_pes_batch"
            driver.write_text(driver_source)
            sources = [
                core/"chempeslib_kinds.f90",
                core/"chempeslib_constants.f90",
                core/"chempeslib_units.f90",
                core/"chempeslib_status.f90",
                core/"chempeslib_geometry.f90",
                core/"chempeslib_finite_difference.f90",
                directory/parameter_name,
                directory/(surface+".f90"),
                driver,
            ]
            compiled = subprocess.run(
                [compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror",
                 *map(str, sources), "-o", str(executable)],
                capture_output=True, text=True, cwd=temporary_path,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            completed = subprocess.run(
                [str(executable)], check=True, capture_output=True, text=True,
            )
        values = np.fromstring(completed.stdout, sep=" ")
        if state_count == 1:
            return values[0]
        return values.reshape((state_count, state_count), order="F")

    def test_h4_release_transition_state(self) -> None:
        """Reproduce the transition-state checkpoint from the released H4 program."""

        record = self.reference["H4_PIPNN_2024"]
        coordinates = np.asarray(record["coordinates_bohr"])*BOHR_TO_ANGSTROM
        actual = self._evaluate(
            "H4", "H4_PIPNN_2024", "chempeslib_h4_pipnn_2024_pes", coordinates
        )
        expected = record["energy_hartree"]*HARTREE_TO_ELECTRONVOLT
        self.assertAlmostEqual(actual, expected, delta=5.0e-8)

    def test_h2sp_released_diabatic_network(self) -> None:
        """Reproduce a nonsymmetric matrix from an independent network contraction."""

        record = self.reference["H2Sp_2QApp_NN_2025_DPEM"]
        actual = self._evaluate(
            "H2Sp", "H2Sp_2QApp_NN_2025_DPEM",
            "chempeslib_h2sp_2qapp_nn_2025_dpem_pes",
            record["coordinates_angstrom"], state_count=2,
        )
        np.testing.assert_allclose(actual, record["matrix_electronvolt"], atol=2.0e-12, rtol=0.0)

    def test_nah2_modern_precision_network(self) -> None:
        """Match the release formula after replacing default-real constants with wp."""

        record = self.reference["NaH2_NN_2024"]
        sodium_hydrogen_1, hydrogen_hydrogen, sodium_hydrogen_2 = record["distances_bohr"]
        coordinates = np.asarray([
            [0.0, 0.0, 0.0],
            [sodium_hydrogen_1, 0.0, 0.0],
            [sodium_hydrogen_2, 0.0, 0.0],
        ])*BOHR_TO_ANGSTROM
        self.assertAlmostEqual(sodium_hydrogen_2-sodium_hydrogen_1, hydrogen_hydrogen)
        actual = self._evaluate(
            "NaH2", "NaH2_NN_2024", "chempeslib_nah2_nn_2024_pes", coordinates
        )
        expected = record["energy_hartree_modern_precision"]*HARTREE_TO_ELECTRONVOLT
        self.assertAlmostEqual(actual, expected, delta=2.0e-12)

    def test_hosi_released_mbe_coefficients(self) -> None:
        """Reproduce an independent contraction of the published HOSi expansion."""

        record = self.reference["HOSi_MBE_2024"]
        actual = self._evaluate(
            "SiOH", "HOSi_MBE_2024", "chempeslib_hosi_mbe_2024_pes",
            record["coordinates_angstrom"],
        )
        self.assertAlmostEqual(actual, record["energy_electronvolt"], delta=5.0e-11)

    def test_generated_parameter_modules_are_current(self) -> None:
        """Keep all four immutable modules synchronized with their release data."""

        for script in (
            "scripts/generate_embedded_network_parameters.py",
            "scripts/generate_embedded_pes_parameters.py",
        ):
            completed = subprocess.run(
                [__import__("sys").executable, str(self.repository/script), "--check"],
                capture_output=True, text=True,
            )
            self.assertEqual(completed.returncode, 0, completed.stdout+completed.stderr)


if __name__ == "__main__":
    unittest.main()
