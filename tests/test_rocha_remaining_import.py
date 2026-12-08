"""Independent release checks for the remaining Rocha potential surfaces."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


class RochaRemainingImportTests(unittest.TestCase):
    """Verify five modern evaluators against independently rebuilt author code."""

    def test_python_adapters_validate_and_reorder_each_system(self) -> None:
        """Expose deterministic atom ordering for C3H, C4, and SiC2 callers."""

        from chempeslib.C3H import check as check_c3h
        from chempeslib.C4 import check as check_c4
        from chempeslib.SiC2 import check as check_sic2

        c3h = [["C", 1.0, 0.0, 0.0], ["H", 0.0, 0.0, 0.0],
               ["C", 2.0, 0.0, 0.0], ["C", 3.0, 0.0, 0.0]]
        c4 = [["C", float(index), 0.0, 0.0] for index in range(4)]
        sic2 = [["Si", 0.0, 1.0, 0.0], ["C", -1.0, 0.0, 0.0],
                ["C", 1.0, 0.0, 0.0]]
        c3h_coordinates, _ = check_c3h("C3H", "C3H_2Ap_CHIPR_2019", c3h)
        c4_coordinates, _ = check_c4("C4", "C4_3Ag_DMBE_2018", c4)
        sic2_coordinates, _ = check_sic2("SiC2", "SiC2_1Ap_CHIPR_2022", sic2)
        np.testing.assert_allclose(c3h_coordinates[:, 0], [0.0, 1.0, 2.0, 3.0])
        np.testing.assert_allclose(c4_coordinates[:, 0], [0.0, 1.0, 2.0, 3.0])
        np.testing.assert_allclose(sic2_coordinates[:, :2], [[-1.0, 0.0], [1.0, 0.0], [0.0, 1.0]])

    def test_release_energies_and_sic2_gradient(self) -> None:
        """Match 45 release energies and independently difference the SiC2 gradient."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "rocha_remaining_release.json").read_text()
        )
        driver_source = """
program test_rocha_remaining_import
    use chempeslib_c3_rocha_chipr_support,  only: evaluate_triplet_internal
    use chempeslib_c3h_rocha_chipr_support, only: evaluate_c3h => evaluate_internal
    use chempeslib_c4_rocha_dmbe_support,   only: evaluate_c4 => evaluate_internal
    use chempeslib_kinds,                   only: wp
    use chempeslib_sic2_rocha_chipr_support, only: evaluate_sic2 => evaluate_internal
    implicit none
    real(wp), parameter :: step = 1.0e-5_wp
    real(wp) :: backward, derivative(3), distance3(3), distance6(6), energy, forward
    integer  :: coordinate, point
    do point=1, 9
        read(*,*) distance3
        call evaluate_triplet_internal(distance3, .false., energy)
        write(*,'(ES26.17E3)') energy
        call evaluate_triplet_internal(distance3, .true., energy)
        write(*,'(ES26.17E3)') energy
    enddo
    do point=1, 9
        read(*,*) distance3
        call evaluate_sic2(distance3, energy, .false., derivative)
        write(*,'(ES26.17E3)') energy
    enddo
    do point=1, 9
        read(*,*) distance6
        call evaluate_c4(distance6, energy)
        write(*,'(ES26.17E3)') energy
    enddo
    do point=1, 9
        read(*,*) distance6
        call evaluate_c3h(distance6, energy)
        write(*,'(ES26.17E3)') energy
    enddo
    read(*,*) distance3
    call evaluate_sic2(distance3, energy, .true., derivative)
    do coordinate=1, 3
        distance3(coordinate) = distance3(coordinate)+step
        call evaluate_sic2(distance3, forward, .false., derivative)
        distance3(coordinate) = distance3(coordinate)-2.0_wp*step
        call evaluate_sic2(distance3, backward, .false., derivative)
        distance3(coordinate) = distance3(coordinate)+step
        call evaluate_sic2(distance3, energy, .true., derivative)
        write(*,'(2(ES26.17E3,1X))') derivative(coordinate), (forward-backward)/(2.0_wp*step)
    enddo
end program test_rocha_remaining_import
"""
        core = repository / "chempeslib" / "core"
        support_sources = [
            repository / "chempeslib" / "C3" / "chempeslib_c3_rocha_chipr_support.f90",
            repository / "chempeslib" / "SiC2" / "chempeslib_sic2_rocha_chipr_support.f90",
            repository / "chempeslib" / "C4" / "chempeslib_c4_rocha_dmbe_support.f90",
            repository / "chempeslib" / "C3H" / "chempeslib_c3h_rocha_chipr_support.f90",
        ]
        with tempfile.TemporaryDirectory(prefix="chempeslib-rocha-remaining-") as temporary:
            directory = Path(temporary)
            driver = directory / "driver.f90"
            executable = directory / "test_rocha_remaining"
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
                    str(core / "chempeslib_constants.f90"),
                    str(core / "chempeslib_dsyev.f90"),
                    str(core / "chempeslib_linear_algebra.f90"),
                    *(str(source) for source in support_sources),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                capture_output=True,
                text=True,
                cwd=directory,
            )
            self.assertEqual(compiled.returncode, 0, compiled.stderr)
            input_rows = []
            expected = {"C3": []}
            for distances, ab_initio, experimental in fixture["surfaces"]["C3"]:
                input_rows.append(" ".join("{:.17e}".format(value) for value in distances))
                expected["C3"].extend([ab_initio, experimental])
            for system in ("SiC2", "C4", "C3H"):
                expected[system] = []
                for distances, energy in fixture["surfaces"][system]:
                    input_rows.append(" ".join("{:.17e}".format(value) for value in distances))
                    expected[system].append(energy)
            sic2_gradient_point = fixture["surfaces"]["SiC2"][2][0]
            input_rows.append(" ".join("{:.17e}".format(value) for value in sic2_gradient_point))
            completed = subprocess.run(
                [str(executable)],
                input="\n".join(input_rows) + "\n",
                check=True,
                capture_output=True,
                text=True,
            )
        actual = np.fromstring(completed.stdout, sep=" ")
        # Absolute energy tolerances in hartree reflect the variation measured
        # when rebuilding the pinned release on different platforms.
        energy_atol = {"C3": 2.0e-12, "SiC2": 3.0e-12, "C4": 2.0e-12, "C3H": 4.0e-12}
        start = 0
        for system, energies in expected.items():
            stop = start + len(energies)
            with self.subTest(system=system):
                np.testing.assert_allclose(actual[start:stop], energies, atol=energy_atol[system], rtol=0.0)
            start = stop
        gradient_comparison = actual[start:].reshape(3, 2)
        np.testing.assert_allclose(
            gradient_comparison[:, 0], gradient_comparison[:, 1], atol=2.0e-8, rtol=0.0
        )


if __name__ == "__main__":
    unittest.main()
