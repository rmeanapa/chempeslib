"""Independent checks for the Cartesian H2O and uracil QML imports."""

import math
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np


class QuantumModelLibVibronicImportTests(unittest.TestCase):
    """Verify the QML water and uracil models against their released data."""

    @classmethod
    def setUpClass(cls) -> None:
        """Load the immutable uracil release files for an independent oracle."""

        cls.repository = Path(__file__).resolve().parents[1]
        source = cls.repository / "tests/data/external_parameters/Uracil"
        geometry_records = [line.split() for line in (source/"R0.txt").read_text().splitlines()]
        cls.reference_bohr = np.array([float(record[0]) for record in geometry_records])
        cls.masses = np.array([float(record[1]) for record in geometry_records])
        cls.transformation = np.loadtxt(source/"V0.txt")
        cls.model = cls._read_uracil_model(source/"param_VCM.dat")

    @staticmethod
    def _read_uracil_model(path: Path) -> dict[str, np.ndarray]:
        """Read the sparse QML model independently from the Fortran generator."""

        lines = iter(path.read_text().splitlines())
        model = {
            "energy": np.zeros(4), "linear": np.zeros((4, 36)),
            "quartic": np.zeros((4, 36)), "coupling": np.zeros((4, 4, 36)),
            "quadratic": np.zeros((4, 36)), "depth": np.zeros((4, 36)),
            "exponent": np.zeros((4, 36)), "center": np.zeros((4, 36)),
            "offset": np.zeros((4, 36)), "frequency": np.zeros(36),
        }

        def records(label: str) -> list[list[str]]:
            if next(lines).strip() != label:
                raise ValueError("unexpected uracil parameter section")
            return [next(lines).split() for _ in range(int(next(lines)))]

        for state, value in records("epsilon"):
            model["energy"][int(state)] = float(value)
        for state, mode, value in records("kappa_LVC"):
            model["linear"][int(state), int(mode)-1] = float(value)
        for state, mode, value in records("k_quartic"):
            model["quartic"][int(state), int(mode)-1] = float(value)
        for first, second, mode, value in records("lambda"):
            i, j, k = int(first), int(second), int(mode)-1
            model["coupling"][i, j, k] = float(value)
            model["coupling"][j, i, k] = float(value)
        for state, mode, value in records("gamma"):
            model["quadratic"][int(state), int(mode)-1] = float(value)
        for state, mode, depth, exponent, center, offset in records("morse_param"):
            i, k = int(state), int(mode)-1
            model["depth"][i, k] = float(depth)
            model["exponent"][i, k] = float(exponent)
            model["center"][i, k] = float(center)
            model["offset"][i, k] = float(offset)
        for mode, value in records("Freq"):
            model["frequency"][int(mode)-1] = float(value)
        return model

    @classmethod
    def _uracil_matrix(cls, coordinates_angstrom: np.ndarray) -> np.ndarray:
        """Evaluate the published uracil equations independently in Python."""

        bohr_to_angstrom = 0.529177210544
        hartree_to_electronvolt = 27.211386245981
        displacement = coordinates_angstrom.ravel()/bohr_to_angstrom-cls.reference_bohr
        weighted = np.sqrt(cls.masses)*displacement
        frequency = cls.model["frequency"]
        modes = np.sqrt(frequency)*(cls.transformation.T@weighted)
        matrix = np.zeros((4, 4))
        for state in range(4):
            matrix[state, state] = cls.model["energy"][state]
            matrix[state, state] += np.sum(0.5*frequency[28:33]*modes[28:33]**2)/0.03674931
            matrix[state, state] += np.sum(
                cls.model["depth"][state, 33:36]*(
                    np.exp(cls.model["exponent"][state, 33:36]*(
                        modes[33:36]-cls.model["center"][state, 33:36]
                    ))-1.0
                )**2+cls.model["offset"][state, 33:36]
            )
            matrix[state, state] += cls.model["linear"][state]@modes
            matrix[state, state] += 0.5*cls.model["quadratic"][state]@(modes**2)
            matrix[state, state] += cls.model["quartic"][state]@(modes**4)/24.0
            for other in range(state+1, 4):
                matrix[state, other] = cls.model["coupling"][state, other]@modes
                matrix[other, state] = matrix[state, other]
        return matrix*0.03674931*hartree_to_electronvolt

    def test_python_adapters_validate_and_reorder(self) -> None:
        """Expose deterministic O-H-H and released uracil atom ordering."""

        from chempeslib.C4H4N2O2 import check as check_uracil
        from chempeslib.H2O import check as check_water

        water, _ = check_water(
            "H2O", "H2O_PJT_1996",
            [["H", 2.0, 0.0, 0.0], ["O", 0.0, 0.0, 0.0], ["H", 1.0, 0.0, 0.0]],
        )
        symbols = ["H", "O", "C", "N", "H", "C", "O", "N", "C", "H", "C", "H"]
        uracil, _ = check_uracil(
            "C4H4N2O2", "C4H4N2O2_Uracil_VCM_2015_DPEM",
            [[symbol, float(index), 0.0, 0.0] for index, symbol in enumerate(symbols)],
        )
        np.testing.assert_allclose(water[:, 0], [0.0, 2.0, 1.0])
        np.testing.assert_allclose(uracil[:, 0], [2.0, 5.0, 3.0, 8.0, 7.0, 10.0, 1.0, 6.0, 0.0, 4.0, 9.0, 11.0])

    def test_released_water_and_uracil_values(self) -> None:
        """Match the H2O checkpoint and three independently evaluated uracil matrices."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        bohr_to_angstrom = 0.529177210544
        water = np.array([
            [0.0, 0.0, 0.0],
            [1.8*bohr_to_angstrom, 0.0, 0.0],
            [1.7*bohr_to_angstrom*math.cos(1.8), 1.7*bohr_to_angstrom*math.sin(1.8), 0.0],
        ])
        uracil_points = []
        reference = self.reference_bohr.reshape(12, 3)*bohr_to_angstrom
        uracil_points.append(reference)
        displaced = reference.copy(); displaced[8, 2] += 0.01; displaced[0, 0] -= 0.005
        uracil_points.append(displaced)
        displaced = reference.copy(); displaced[8, 2] -= 0.015; displaced[0, 0] += 0.0075
        uracil_points.append(displaced)
        driver_source = """
program test_qml_vibronic_import
    use chempeslib_c4h4n2o2_uracil_vcm_2015_dpem_pes, only: evaluate_uracil => evaluate
    use chempeslib_h2o_pjt_1996_pes, only: evaluate_water => evaluate
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: coupling(1,1,3,3), gradient(1,3,3), matrix(4,4), matrix_gradient(4,4,12,3)
    real(wp) :: potential(1), uracil(12,3), water(3,3)
    integer  :: point
    read(*,*) water
    call evaluate_water(water, 0, potential, gradient, coupling)
    write(*,'(ES26.17E3)') potential
    do point=1, 3
        read(*,*) uracil
        call evaluate_uracil(uracil, 0, matrix, matrix_gradient)
        write(*,'(16(ES26.17E3,1X))') matrix
    enddo
end program test_qml_vibronic_import
"""
        input_rows = [" ".join(str(value) for value in water.ravel(order="F"))]
        input_rows.extend(" ".join(str(value) for value in point.ravel(order="F")) for point in uracil_points)
        core = self.repository/"chempeslib"/"core"
        with tempfile.TemporaryDirectory(prefix="chempeslib-qml-vibronic-") as temporary:
            directory = Path(temporary)
            driver = directory/"driver.f90"
            executable = directory/"test_qml_vibronic_import"
            driver.write_text(driver_source)
            compiled = subprocess.run(
                [compiler, "-std=f2018", "-O2", "-Wall", "-Wextra", "-Werror",
                 str(core/"chempeslib_kinds.f90"), str(core/"chempeslib_constants.f90"),
                 str(core/"chempeslib_units.f90"), str(core/"chempeslib_status.f90"),
                 str(core/"chempeslib_geometry.f90"), str(core/"chempeslib_finite_difference.f90"),
                 str(self.repository/"chempeslib/C4H4N2O2/chempeslib_uracil_vcm_parameters.f90"),
                 str(self.repository/"chempeslib/H2O/H2O_PJT_1996.f90"),
                 str(self.repository/"chempeslib/C4H4N2O2/C4H4N2O2_Uracil_VCM_2015_DPEM.f90"),
                 str(driver), "-o", str(executable)],
                capture_output=True, text=True, cwd=directory,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            completed = subprocess.run(
                [str(executable)], input="\n".join(input_rows)+"\n",
                check=True, capture_output=True, text=True,
            )
        actual = np.fromstring(completed.stdout, sep=" ")
        published_hartree = 3.9241223130162426e-3
        expected_water = published_hartree*(219474.624/(2.0*10973731.568157/100.0))*27.211386245981
        expected = [expected_water]
        for point in uracil_points:
            expected.extend(self._uracil_matrix(point).ravel(order="F"))
        np.testing.assert_allclose(actual, expected, atol=2.0e-12, rtol=0.0)

    def test_generated_parameters_are_current(self) -> None:
        """Keep the immutable Fortran module synchronized with release files."""

        completed = subprocess.run(
            [sys.executable, str(self.repository/"scripts/generate_uracil_parameters.py"), "--check"],
            capture_output=True, text=True,
        )
        self.assertEqual(completed.returncode, 0, completed.stdout+completed.stderr)


if __name__ == "__main__":
    unittest.main()
