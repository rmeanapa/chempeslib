"""Independent release checks for the modern rare-gas--H2+ RKHS family."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.units import EV_TO_HARTREE
from scripts.capture_library_references import coordinates


class RareGasH2pRKHSImportTests(unittest.TestCase):
    """Compare four immutable fits with their authors' evaluators."""

    def test_release_energies(self) -> None:
        """Match nine physical geometries on every released surface."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixtures = {
            "HeH2p": json.loads(
                (repository / "tests" / "data" / "heh2p_rkhs_family_release.json").read_text()
            ),
            "NeH2p": json.loads(
                (repository / "tests" / "data" / "neh2p_ccsdt_rkhs_2023_release.json").read_text()
            ),
        }
        surfaces = {
            "HeH2p_FCI_RKHS_2019": ("HeH2p", "chempeslib_heh2p_fci_rkhs_2019_pes"),
            "HeH2p_MRCIQ_LR_RKHS_2019": ("HeH2p", "chempeslib_heh2p_mrciq_lr_rkhs_2019_pes"),
            "HeH2p_MP2_RKHS_2023": ("HeH2p", "chempeslib_heh2p_mp2_rkhs_2023_pes"),
            "NeH2p_CCSDT_RKHS_2023": ("NeH2p", "chempeslib_neh2p_ccsdt_rkhs_2023_pes"),
        }
        driver_template = """
program test_rgh2p_rkhs_import
    use {module_name}, only: evaluate
    use chempeslib_kinds, only: wp
    implicit none
    real(wp) :: coupling(1,1,3,3), coordinates(3,3), energy(1), gradient(1,3,3)
    integer  :: atom, direction, input_status
    do
        read(*,*,iostat=input_status) ((coordinates(atom,direction), direction=1,3), atom=1,3)
        if( input_status /= 0 ) exit
        call evaluate(coordinates, 0, energy, gradient, coupling)
        write(*,'(ES26.17E3)') energy(1)
    enddo
end program test_rgh2p_rkhs_import
"""
        core = repository / "chempeslib" / "core"
        core_sources = [
            core / "chempeslib_kinds.f90",
            core / "chempeslib_status.f90",
            core / "chempeslib_constants.f90",
            core / "chempeslib_units.f90",
            core / "chempeslib_geometry.f90",
            core / "chempeslib_internal_coordinates.f90",
            core / "chempeslib_finite_difference.f90",
            core / "chempeslib_rkhs.f90",
        ]
        support_sources = {
            "HeH2p": [
                "chempeslib_heh2p_fci_rkhs_parameters.f90",
                "chempeslib_heh2p_mrciq_lr_rkhs_parameters.f90",
                "chempeslib_heh2p_mp2_rkhs_parameters.f90",
                "chempeslib_heh2p_rkhs_runtime.f90",
            ],
            "NeH2p": [
                "chempeslib_neh2p_ccsdt_rkhs_parameters.f90",
                "chempeslib_neh2p_rkhs_runtime.f90",
            ],
        }
        for surface_name, (system_name, module_name) in surfaces.items():
            surface_directory = repository / "chempeslib" / system_name
            geometry_system_name = "HeH2p_RKHS" if system_name == "HeH2p" else system_name
            input_rows = [
                " ".join(
                    "{:.17e}".format(value)
                    for value in np.asarray(coordinates(3, index, system_name=geometry_system_name)).flat
                )
                for index in range(1, 10)
            ]
            with self.subTest(surface=surface_name), tempfile.TemporaryDirectory(
                prefix="chempeslib-rgh2p-rkhs-"
            ) as temporary:
                directory = Path(temporary)
                driver = directory / "driver.f90"
                executable = directory / "test_rgh2p_rkhs"
                driver.write_text(driver_template.format(module_name=module_name))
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
                        *(str(surface_directory / name) for name in support_sources[system_name]),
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
                actual_hartree = np.fromstring(completed.stdout, sep=" ")*EV_TO_HARTREE
                fixture = fixtures[system_name]
                np.testing.assert_allclose(
                    actual_hartree,
                    fixture["energies_hartree"][surface_name],
                    atol=fixture["absolute_tolerance_hartree"][surface_name],
                    rtol=0.0,
                )


if __name__ == "__main__":
    unittest.main()
