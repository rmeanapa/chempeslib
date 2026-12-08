"""Independent release checks for the N2O, OCS, and He--CO2 batch."""

import math
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.units import (
    BOHR_TO_ANGSTROM,
    ELECTRONVOLT_TO_INVERSE_CENTIMETER,
    ELECTRONVOLT_TO_KILOCALORIE_PER_MOLE,
    HARTREE_TO_EV,
)
from scripts.build_pes import SUPPORT_SOURCES, core_fortran_dependencies


class CandidateBatchImportTests(unittest.TestCase):
    """Compile isolated evaluators and compare authoritative release data."""

    @classmethod
    def setUpClass(cls):
        """Create one temporary build directory shared by the test class."""

        cls.repository = Path(__file__).resolve().parents[1]
        cls.temporary = tempfile.TemporaryDirectory(prefix="chempeslib-candidate-batch-")
        cls.executables = {}

    @classmethod
    def tearDownClass(cls):
        """Remove isolated compiler products."""

        cls.temporary.cleanup()

    def _evaluate(self, system, surface, module_name, coordinates):
        """Compile one evaluator on first use and return its energy in eV."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        coordinates = np.asarray(coordinates, dtype=float)
        natoms = coordinates.shape[-2]
        source = self.repository/"chempeslib"/system/(surface+".f90")
        support = tuple(source.parent/name for name in SUPPORT_SOURCES[(system, surface)])
        executable = self.executables.get(surface)
        temporary = Path(self.temporary.name)
        if executable is None:
            driver = temporary/(surface+"_driver.f90")
            driver.write_text(
                """
program test_candidate_batch
    use {module_name}, only: evaluate
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: x({natoms},3), p(1), g(1,{natoms},3), d(1,1,{natoms},3)
    integer  :: ios
    do
        read(*,*,iostat=ios) x
        if( ios /= 0 ) exit
        call evaluate(x, 0, p, g, d)
        write(*,'(ES26.17E3)') p(1)
    enddo
end program test_candidate_batch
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
        rows = [
            " ".join("{:.17e}".format(value) for value in point.T.reshape(-1))
            for point in coordinates.reshape((-1, natoms, 3))
        ]
        completed = subprocess.run(
            [str(executable)],
            input="\n".join(rows)+"\n",
            check=True,
            capture_output=True,
            text=True,
        )
        return np.fromstring(completed.stdout, sep=" ")

    @staticmethod
    def _n2o_geometry(radius_bohr, bond_bohr, angle_degrees):
        """Return an N-N-O geometry from the released Jacobi coordinates."""

        angle = math.radians(angle_degrees)
        return BOHR_TO_ANGSTROM*np.asarray([
            [-0.5*bond_bohr, 0.0, 0.0],
            [0.5*bond_bohr, 0.0, 0.0],
            [radius_bohr*math.cos(angle), radius_bohr*math.sin(angle), 0.0],
        ])

    def test_n2o_singlet_matches_released_kernel_at_nine_points(self):
        """Match nine values evaluated by the authors' released RKHS code."""
        jacobi_points = (
            (3.50, 2.20, 179.0),
            (3.35, 2.10, 175.0),
            (3.65, 2.30, 170.0),
            (3.10, 2.00, 165.0),
            (3.90, 2.40, 160.0),
            (2.80, 1.95, 150.0),
            (4.20, 2.55, 145.0),
            (2.50, 1.85, 135.0),
            (4.50, 2.70, 125.0),
        )
        coordinates = np.asarray([
            self._n2o_geometry(radius, bond, angle)
            for radius, bond, angle in jacobi_points
        ])
        actual = self._evaluate(
            "N2O", "N2O_1Ap_RKHS_2020", "chempeslib_n2o_1ap_rkhs_2020_pes", coordinates,
        )
        expected_hartree = np.asarray([
            -4.16869267409036182e-1,
            -4.24820544358579077e-1,
            -3.87895328717587196e-1,
            -3.95746817539566309e-1,
            -3.25659559502630369e-1,
            -2.89037761362984869e-1,
            -2.32357744219546053e-1,
            -7.11556743701211580e-2,
            -1.56315035998336932e-1,
        ])
        # The released fast contraction contains large cancelling lookup sums;
        # its own -O0 and -O2 builds differ by about 2 micro-eV on this set.
        np.testing.assert_allclose(actual, expected_hartree*HARTREE_TO_EV, atol=6.0e-6, rtol=0.0)

    def test_ocs_matches_both_published_checkpoints(self):
        """Match the two energies printed by the authors' checkpes program."""

        angle = math.radians(180.0-159.552804)
        coordinates = np.asarray([
            [[0.0, 0.0, -1.162], [0.0, 0.0, 0.0], [0.0, 0.0, 1.572]],
            [
                [0.0, 0.0, -1.039555],
                [0.0, 0.0, 0.0],
                [1.675137*math.sin(angle), 0.0, 1.675137*math.cos(angle)],
            ],
        ])
        actual = self._evaluate(
            "OCS", "OCS_Ames1_2025", "chempeslib_ocs_ames1_2025_pes", coordinates,
        )
        expected = np.asarray([35.34484, 10638.97459])/ELECTRONVOLT_TO_INVERSE_CENTIMETER
        np.testing.assert_allclose(actual, expected, atol=8.0e-10, rtol=0.0)

    @staticmethod
    def _cpp_array(source, name):
        """Read one released C++ coefficient array."""

        match = re.search(
            r"const\s+double\s+"+re.escape(name)+r"\s*\[[^]]+\]\s*=\s*\{(.*?)\};",
            source,
            flags=re.DOTALL,
        )
        return np.asarray([
            float(value)
            for value in re.findall(r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?", match.group(1))
        ])

    @staticmethod
    def _cpp_scalar(source, name):
        """Read one released C++ scalar initializer."""

        match = re.search(r"const\s+double\s+"+re.escape(name)+r"\s*=\s*([^;]+);", source)
        return float(match.group(1))

    @staticmethod
    def _cpp_basis(path, variables):
        """Evaluate released generated C++ polynomial assignments as arithmetic."""

        assignments = re.findall(r"p\[(\d+)\]\s*=\s*(.*?);", path.read_text(), flags=re.DOTALL)
        basis = np.zeros(len(assignments))
        namespace = {"x": variables}
        for index, expression in assignments:
            basis[int(index)] = eval(re.sub(r"\s+", " ", expression), {"__builtins__": {}}, namespace)
        return basis

    def test_heco2_matches_release_cpp_at_nine_points(self):
        """Match the first nine author test-set geometries without compiling C++."""

        release = self.repository/"tests/data/external_parameters/HeCO2_MB_PIP_2026"
        one_source = (release/"x1b.h").read_text()
        two_source = (release/"x2b.h").read_text()
        one_coefficients = self._cpp_array(one_source, "poly")
        two_coefficients = self._cpp_array(two_source, "poly")
        lines = (release/"HeCO2_test_set.xyz").read_text().splitlines()
        coordinates = []
        offset = 0
        while offset < len(lines) and len(coordinates) < 9:
            atom_count = int(lines[offset])
            coordinates.append([
                [float(value) for value in lines[offset+2+atom].split()[1:4]]
                for atom in range(atom_count)
            ])
            offset += atom_count+2
        coordinates = np.asarray(coordinates)
        actual = self._evaluate(
            "HeCO2", "HeCO2_MB_PIP_2026", "chempeslib_heco2_mb_pip_2026_pes", coordinates,
        )
        expected = []
        for point in coordinates:
            distance = lambda first, second: np.linalg.norm(point[first]-point[second])
            distances = np.asarray([
                distance(1, 2), distance(1, 3), distance(2, 3),
                distance(0, 1), distance(0, 2), distance(0, 3),
            ])
            one_variables = np.asarray([
                math.exp(self._cpp_scalar(one_source, "m_k_CO_intra")*(
                    self._cpp_scalar(one_source, "d0_intra_CO")-distances[0]
                )),
                math.exp(self._cpp_scalar(one_source, "m_k_CO_intra")*(
                    self._cpp_scalar(one_source, "d0_intra_CO")-distances[1]
                )),
                math.exp(self._cpp_scalar(one_source, "m_k_OO_intra")*(
                    self._cpp_scalar(one_source, "d0_intra_OO")-distances[2]
                )),
            ])
            two_variables = np.asarray([
                math.exp(self._cpp_scalar(two_source, "m_k_CO_intra")*(
                    self._cpp_scalar(two_source, "d0_intra_CO")-distances[0]
                )),
                math.exp(self._cpp_scalar(two_source, "m_k_CO_intra")*(
                    self._cpp_scalar(two_source, "d0_intra_CO")-distances[1]
                )),
                math.exp(self._cpp_scalar(two_source, "m_k_OO_intra")*(
                    self._cpp_scalar(two_source, "d0_intra_OO")-distances[2]
                )),
                math.exp(self._cpp_scalar(two_source, "m_k_RC_inter")*(
                    self._cpp_scalar(two_source, "d0_inter_RC")-distances[3]
                ))/distances[3],
                math.exp(self._cpp_scalar(two_source, "m_k_RO_inter")*(
                    self._cpp_scalar(two_source, "d0_inter_RO")-distances[4]
                ))/distances[4],
                math.exp(self._cpp_scalar(two_source, "m_k_RO_inter")*(
                    self._cpp_scalar(two_source, "d0_inter_RO")-distances[5]
                ))/distances[5],
            ])
            energy_kcal = np.dot(one_coefficients, self._cpp_basis(release/"poly-1b.cpp", one_variables))
            energy_kcal += np.dot(two_coefficients, self._cpp_basis(release/"poly-2b.cpp", two_variables))
            expected.append(energy_kcal/ELECTRONVOLT_TO_KILOCALORIE_PER_MOLE)
        np.testing.assert_allclose(actual, expected, atol=2.0e-12, rtol=0.0)

    def test_generated_parameter_modules_are_current(self):
        """Keep all generated parameter modules synchronized with provenance."""

        for script in (
            "scripts/generate_candidate_batch_parameters.py",
            "scripts/generate_spectroscopic_batch_parameters.py",
        ):
            completed = subprocess.run(
                [__import__("sys").executable, str(self.repository/script), "--check"],
                capture_output=True,
                text=True,
            )
            self.assertEqual(completed.returncode, 0, completed.stdout+completed.stderr)


if __name__ == "__main__":
    unittest.main()
