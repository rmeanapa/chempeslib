"""Independent release checks for the remaining CQPES model batch."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


class CQPESRemainingImportTests(unittest.TestCase):
    """Check two imports and two independently identified duplicates."""

    def test_nine_release_energies(self) -> None:
        """Match nine physical geometries for every reviewed CQPES model."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (
                repository
                / "tests"
                / "data"
                / "cqpes_remaining_batch_release.json"
            ).read_text()
        )
        surfaces = {
            "CH4_MRCI_PIPNN_2015": (
                "CH4",
                "chempeslib_ch4_mrci_pipnn_2015_pes",
                (
                    "chempeslib_ch4_mrci_pipnn_2015_parameters.f90",
                    "chempeslib_ch4_mrci_pipnn_2015_basis.f90",
                    "CH4_MRCI_PIPNN_2015.f90",
                ),
            ),
            "H4SiCl_CC_PIPNN_2022": (
                "H4SiCl",
                "chempeslib_h4sicl_cc_pipnn_2022_pes",
                (
                    "chempeslib_h4sicl_cc_pipnn_2022_parameters.f90",
                    "chempeslib_h4sicl_cc_pipnn_2022_basis.f90",
                    "H4SiCl_CC_PIPNN_2022.f90",
                ),
            ),
            "CH4OCl_PIPNN": (
                "CH4OCl",
                "chempeslib_ch4ocl_pipnn_pes",
                (
                    "chempeslib_ch4ocl_pipnn_parameters.f90",
                    "CH4OCl_PIPNN.f90",
                ),
            ),
            "CH4OF_PIPNN": (
                "CH4OF",
                "chempeslib_ch4of_pipnn_pes",
                (
                    "chempeslib_ch4of_pipnn_parameters.f90",
                    "CH4OF_PIPNN.f90",
                ),
            ),
        }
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
        driver_template = """
program test_cqpes_remaining_import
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
end program test_cqpes_remaining_import
"""
        for surface_name, configuration in surfaces.items():
            system_name, module_name, source_names = configuration
            reference = fixture["surfaces"][surface_name]
            atom_count = len(reference["geometries_angstrom"][0])
            input_rows = [
                " ".join(
                    "{:.17e}".format(value)
                    for atom in geometry
                    for value in atom
                )
                for geometry in reference["geometries_angstrom"]
            ]
            with self.subTest(surface=surface_name), tempfile.TemporaryDirectory(
                prefix="chempeslib-cqpes-remaining-"
            ) as temporary:
                directory = Path(temporary)
                driver = directory / "driver.f90"
                executable = directory / "test_cqpes_remaining"
                driver.write_text(
                    driver_template.format(
                        module_name=module_name,
                        atom_count=atom_count,
                    )
                )
                surface_directory = repository / "chempeslib" / system_name
                compiled = subprocess.run(
                    [
                        compiler,
                        "-std=f2018",
                        "-O2",
                        "-Wall",
                        "-Wextra",
                        "-Werror",
                        "-Wno-unused-dummy-argument",
                        *map(str, core_sources),
                        *(str(surface_directory / name) for name in source_names),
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
                    input="\n".join(input_rows)+"\n",
                    check=True,
                    capture_output=True,
                    text=True,
                )
                actual = [float(value) for value in completed.stdout.split()]
                expected = reference["energies_electronvolt"]
                self.assertEqual(len(actual), len(expected))
                for actual_energy, expected_energy in zip(actual, expected):
                    self.assertAlmostEqual(
                        actual_energy,
                        expected_energy,
                        delta=reference["absolute_tolerance_electronvolt"],
                    )


if __name__ == "__main__":
    unittest.main()
