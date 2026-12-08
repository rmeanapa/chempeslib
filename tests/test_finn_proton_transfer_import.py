"""Independent release checks for the proton-transfer FI-NN surfaces."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


HARTREE_TO_EV = 27.211386245981


class ProtonTransferFINNImportTests(unittest.TestCase):
    """Verify both embedded FI-NN fits against the authors' release."""

    def test_python_adapters_validate_and_order_compositions(self) -> None:
        """Place equivalent hydrogens before the distinct heavy atoms."""

        from chempeslib.ClH4N import check as check_binary
        from chempeslib.ClH6NO import check as check_hydrated

        binary, binary_rank = check_binary(
            "ClH4N",
            "NH3_HCl_FI_NN_2026",
            [["Cl", 6, 0, 0], ["H", 1, 0, 0], ["N", 5, 0, 0],
             ["H", 2, 0, 0], ["H", 3, 0, 0], ["H", 4, 0, 0]],
        )
        hydrated, hydrated_rank = check_hydrated(
            "ClH6NO",
            "NH3_HCl_H2O_FI_NN_2026",
            [["O", 9, 0, 0], ["H", 1, 0, 0], ["Cl", 8, 0, 0],
             ["H", 2, 0, 0], ["N", 7, 0, 0], ["H", 3, 0, 0],
             ["H", 4, 0, 0], ["H", 5, 0, 0], ["H", 6, 0, 0]],
        )
        np.testing.assert_allclose(binary[:, 0], [1, 2, 3, 4, 5, 6])
        np.testing.assert_array_equal(binary_rank[:, 0], ["H", "H", "H", "H", "N", "Cl"])
        np.testing.assert_allclose(hydrated[:, 0], [1, 2, 3, 4, 5, 6, 7, 8, 9])
        np.testing.assert_array_equal(
            hydrated_rank[:, 0], ["H", "H", "H", "H", "H", "H", "N", "Cl", "O"]
        )

    def test_nine_release_energies_per_surface(self) -> None:
        """Match nine distributed release geometries for both FI-NN fits."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "finn_proton_transfer_release.json").read_text()
        )
        core = repository / "chempeslib" / "core"
        core_sources = [
            core / "chempeslib_kinds.f90",
            core / "chempeslib_constants.f90",
            core / "chempeslib_units.f90",
            core / "chempeslib_status.f90",
            core / "chempeslib_geometry.f90",
            core / "chempeslib_finite_difference.f90",
            core / "chempeslib_neural_network.f90",
        ]
        support = {
            "NH3_HCl_FI_NN_2026": (
                "chempeslib_nh3_hcl_fi_nn_parameters.f90",
                "chempeslib_nh3_hcl_fi_basis.f90",
            ),
            "NH3_HCl_H2O_FI_NN_2026": (
                "chempeslib_nh3_hcl_h2o_fi_nn_parameters.f90",
                "chempeslib_nh3_hcl_h2o_fi_basis.f90",
            ),
        }
        driver_template = """
program test_finn_import
    use {module_name}, only: evaluate
    use chempeslib_kinds, only: wp
    implicit none
    integer, parameter :: natoms = {atom_count}
    real(wp)           :: coupling(1,1,natoms,3), coordinates(natoms,3)
    real(wp)           :: energy(1), gradient(1,natoms,3)
    integer            :: atom, direction, input_status
    do
        read(*,*,iostat=input_status) ((coordinates(atom,direction), direction=1,3), atom=1,natoms)
        if( input_status /= 0 ) exit
        call evaluate(coordinates, 0, energy, gradient, coupling)
        write(*,'(ES26.17E3)') energy(1)
    enddo
end program test_finn_import
"""
        for surface, reference in fixture["surfaces"].items():
            system = reference["system"]
            atom_count = len(reference["geometries_angstrom"][0])
            input_rows = [
                " ".join(str(value) for atom in geometry for value in atom)
                for geometry in reference["geometries_angstrom"]
            ]
            with self.subTest(surface=surface), tempfile.TemporaryDirectory(
                prefix="chempeslib-finn-"
            ) as temporary:
                directory = Path(temporary)
                driver = directory / "driver.f90"
                executable = directory / "test_finn"
                driver.write_text(driver_template.format(
                    module_name=reference["module"], atom_count=atom_count
                ))
                system_directory = repository / "chempeslib" / system
                compiled = subprocess.run(
                    [compiler, "-std=f2018", "-O0", "-Wall", "-Wextra", "-Werror",
                     "-Wno-unused-dummy-argument", *map(str, core_sources),
                     *(str(system_directory / name) for name in support[surface]),
                     str(system_directory / (surface+".f90")), str(driver), "-o", str(executable)],
                    capture_output=True, text=True, cwd=directory,
                )
                self.assertEqual(compiled.returncode, 0, compiled.stderr)
                completed = subprocess.run(
                    [str(executable)], input="\n".join(input_rows)+"\n",
                    check=True, capture_output=True, text=True,
                )
                actual_hartree = [float(value)/HARTREE_TO_EV for value in completed.stdout.split()]
                self.assertEqual(len(actual_hartree), len(reference["energies_hartree"]))
                for actual, expected in zip(actual_hartree, reference["energies_hartree"]):
                    self.assertAlmostEqual(
                        actual, expected, delta=reference["absolute_tolerance_hartree"]
                    )


if __name__ == "__main__":
    unittest.main()
