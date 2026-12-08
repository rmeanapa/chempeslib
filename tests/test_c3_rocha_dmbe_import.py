"""Independent release checks for the Rocha--Varandas C3 DMBE batch."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


class C3RochaDMBEImportTests(unittest.TestCase):
    """Verify the three modern C3 evaluators against rebuilt release values."""

    def test_python_adapter_accepts_three_carbon_atoms(self) -> None:
        """Retain caller order for the three equivalent carbon atoms."""

        from chempeslib.C3 import check

        geometry = [
            ["C", 0.0, 0.0, 0.0],
            ["C", 1.2, 0.0, 0.0],
            ["C", -0.6, 1.0, 0.0],
        ]
        coordinates, rank = check("C3", "C3_1Ap_DMBEII_2018", geometry)
        np.testing.assert_allclose(coordinates, np.asarray([atom[1:] for atom in geometry]))
        self.assertEqual(rank[:, 1].tolist(), [0, 1, 2])

    def test_nine_release_energies_for_all_three_surfaces(self) -> None:
        """Match 27 energies produced by the independently rebuilt author code."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "c3_rocha_dmbe_2018_release.json").read_text()
        )
        driver_source = """
program test_c3_rocha_dmbe_import
    use chempeslib_c3_rocha_dmbe_support, only: evaluate_dmbe_internal, evaluate_switched_internal
    use chempeslib_kinds,                 only: wp
    implicit none
    real(wp) :: distances(3), ground, beta10, beta50
    integer  :: input_status
    do
        read(*,*,iostat=input_status) distances
        if( input_status /= 0 ) exit
        call evaluate_dmbe_internal(distances, ground)
        call evaluate_switched_internal(distances, 10.0_wp, beta10)
        call evaluate_switched_internal(distances, 50.0_wp, beta50)
        write(*,'(3(ES26.17E3,1X))') ground, beta10, beta50
    enddo
end program test_c3_rocha_dmbe_import
"""
        core = repository / "chempeslib" / "core"
        support = repository / "chempeslib" / "C3" / "chempeslib_c3_rocha_dmbe_support.f90"
        with tempfile.TemporaryDirectory(prefix="chempeslib-c3-dmbe-") as temporary:
            directory = Path(temporary)
            driver = directory / "driver.f90"
            executable = directory / "test_c3_dmbe"
            driver.write_text(driver_source)
            compiled = subprocess.run(
                [
                    compiler,
                    "-std=f2018",
                    "-O2",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    "-Wno-unused-dummy-argument",
                    str(core / "chempeslib_kinds.f90"),
                    str(core / "chempeslib_status.f90"),
                    str(core / "chempeslib_constants.f90"),
                    str(core / "chempeslib_units.f90"),
                    str(core / "chempeslib_geometry.f90"),
                    str(core / "chempeslib_internal_coordinates.f90"),
                    str(support),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                capture_output=True,
                text=True,
                cwd=directory,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            input_rows = [
                " ".join("{:.17e}".format(value) for value in record["distances_bohr"])
                for record in fixture["records"]
            ]
            completed = subprocess.run(
                [str(executable)],
                input="\n".join(input_rows) + "\n",
                check=True,
                capture_output=True,
                text=True,
            )
        actual = np.fromstring(completed.stdout, sep=" ").reshape(-1, 3)
        expected = np.asarray(
            [
                [
                    record["energies_hartree"]["ground"],
                    record["energies_hartree"]["beta10"],
                    record["energies_hartree"]["beta50"],
                ]
                for record in fixture["records"]
            ]
        )
        np.testing.assert_allclose(actual, expected, atol=1.0e-14, rtol=0.0)

    def test_cartesian_gradient_matches_independent_finite_difference(self) -> None:
        """Check the shared distance Jacobian and chain rule for a switched fit."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "c3_rocha_dmbe_2018_release.json").read_text()
        )
        geometry = np.asarray(fixture["records"][4]["geometry_angstrom"])
        driver_source = """
program test_c3_rocha_gradient
    use chempeslib_c3_rocha_dmbe_support, only: evaluate_switched_cartesian
    use chempeslib_kinds,                 only: wp
    implicit none
    real(wp), parameter :: step = 1.0e-5_wp
    real(wp) :: coupling(1,1,3,3), coordinates(3,3), displaced(3,3)
    real(wp) :: energy(1), backward(1), forward(1), gradient(1,3,3)
    real(wp) :: scratch_gradient(1,3,3), scratch_coupling(1,1,3,3)
    integer  :: atom, direction
    read(*,*) ((coordinates(atom,direction), direction=1,3), atom=1,3)
    call evaluate_switched_cartesian(coordinates, 1, 10.0_wp, energy, gradient, coupling)
    do atom=1, 3
        do direction=1, 3
            displaced                 = coordinates
            displaced(atom,direction) = displaced(atom,direction)+step
            call evaluate_switched_cartesian(displaced, 0, 10.0_wp, forward, scratch_gradient, scratch_coupling)
            displaced(atom,direction) = displaced(atom,direction)-2.0_wp*step
            call evaluate_switched_cartesian(displaced, 0, 10.0_wp, backward, scratch_gradient, scratch_coupling)
            write(*,'(2(ES26.17E3,1X))') gradient(1,atom,direction), (forward(1)-backward(1))/(2.0_wp*step)
        enddo
    enddo
end program test_c3_rocha_gradient
"""
        core = repository / "chempeslib" / "core"
        support = repository / "chempeslib" / "C3" / "chempeslib_c3_rocha_dmbe_support.f90"
        with tempfile.TemporaryDirectory(prefix="chempeslib-c3-gradient-") as temporary:
            directory = Path(temporary)
            driver = directory / "driver.f90"
            executable = directory / "test_c3_gradient"
            driver.write_text(driver_source)
            compiled = subprocess.run(
                [
                    compiler,
                    "-std=f2018",
                    "-O2",
                    str(core / "chempeslib_kinds.f90"),
                    str(core / "chempeslib_status.f90"),
                    str(core / "chempeslib_constants.f90"),
                    str(core / "chempeslib_units.f90"),
                    str(core / "chempeslib_geometry.f90"),
                    str(core / "chempeslib_internal_coordinates.f90"),
                    str(support),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                capture_output=True,
                text=True,
                cwd=directory,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            completed = subprocess.run(
                [str(executable)],
                input=" ".join("{:.17e}".format(value) for value in geometry.flat) + "\n",
                check=True,
                capture_output=True,
                text=True,
            )
        compared = np.fromstring(completed.stdout, sep=" ").reshape(-1, 2)
        np.testing.assert_allclose(compared[:, 0], compared[:, 1], atol=2.0e-7, rtol=0.0)


if __name__ == "__main__":
    unittest.main()
