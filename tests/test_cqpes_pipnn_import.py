"""Independent release checks for the imported CQPES PIP-NN batch."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

HARTREE_TO_EV = 27.211386245981


class CQPESPIPNNImportTests(unittest.TestCase):
    """Compare five immutable PIP-NN fits with the authors' evaluators."""

    def test_nine_release_energies(self) -> None:
        """Match nine physical geometries on every imported surface."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "cqpes_pipnn_batch_release.json").read_text()
        )
        surfaces = {
            "CH3CN_CC_PIPNN_2025": (
                "CH3CN",
                "chempeslib_ch3cn_cc_pipnn_2025_pes",
                "chempeslib_ch3cn_cc_pipnn_2025_parameters.f90",
                "chempeslib_ch3cn_cc_pipnn_2025_basis.f90",
            ),
            "H4O_CC_MRCI_PIPNN_2022": (
                "H4O",
                "chempeslib_h4o_cc_mrci_pipnn_2022_pes",
                "chempeslib_h4o_cc_mrci_pipnn_2022_parameters.f90",
                "chempeslib_h4o_cc_mrci_pipnn_2022_basis.f90",
            ),
            "H4S2_CC_PIPNN_2024": (
                "H4S2",
                "chempeslib_h4s2_cc_pipnn_2024_pes",
                "chempeslib_h4s2_cc_pipnn_2024_parameters.f90",
                "chempeslib_h4s2_cc_pipnn_2024_basis.f90",
            ),
            "CH5O_CC_PIPNN_2020": (
                "CH5O",
                "chempeslib_ch5o_cc_pipnn_2020_pes",
                "chempeslib_ch5o_cc_pipnn_2020_parameters.f90",
                "chempeslib_ch5o_cc_pipnn_2020_basis.f90",
            ),
            "NH4m_CC_PIPNN_2022": (
                "NH4m",
                "chempeslib_nh4m_cc_pipnn_2022_pes",
                "chempeslib_nh4m_cc_pipnn_2022_parameters.f90",
                "chempeslib_nh4m_cc_pipnn_2022_basis.f90",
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
program test_cqpes_pipnn_import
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
end program test_cqpes_pipnn_import
"""
        for surface_name, configuration in surfaces.items():
            system_name, module_name, parameter_name, basis_name = configuration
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
                prefix="chempeslib-cqpes-pipnn-"
            ) as temporary:
                directory = Path(temporary)
                driver = directory / "driver.f90"
                executable = directory / "test_cqpes_pipnn"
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
                        str(surface_directory / parameter_name),
                        str(surface_directory / basis_name),
                        str(surface_directory / (surface_name+".f90")),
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
                actual_hartree = [
                    float(value)/HARTREE_TO_EV
                    for value in completed.stdout.split()
                ]
                self.assertEqual(len(actual_hartree), len(reference["energies_hartree"]))
                for actual, expected in zip(
                    actual_hartree, reference["energies_hartree"]
                ):
                    self.assertAlmostEqual(
                        actual,
                        expected,
                        delta=reference["absolute_tolerance_hartree"],
                    )


if __name__ == "__main__":
    unittest.main()
