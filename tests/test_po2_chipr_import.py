"""Independent release checks for the modern PO2 CHIPR import."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.units import EV_TO_HARTREE


class PO2CHIPRImportTests(unittest.TestCase):
    """Verify atom ordering and energies from the released evaluator."""

    def test_python_adapter_orders_phosphorus_then_oxygen(self) -> None:
        """Place phosphorus first while retaining equivalent-oxygen order."""

        from chempeslib.PO2 import check

        geometry = [
            ["O", 1.0, 0.0, 0.0],
            ["P", 0.0, 0.0, 0.0],
            ["O", -1.0, 0.0, 0.0],
        ]
        coordinates, rank = check("PO2", "PO2_CHIPR_2023", geometry)
        self.assertEqual(rank[:, 0].tolist(), ["P", "O", "O"])
        self.assertEqual(rank[:, 1].tolist(), [1, 0, 2])
        np.testing.assert_allclose(
            coordinates,
            np.asarray([geometry[1][1:], geometry[0][1:], geometry[2][1:]]),
        )

    def test_nine_release_energies(self) -> None:
        """Match nine geometries evaluated by the released fixed-form code."""

        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        repository = Path(__file__).resolve().parents[1]
        fixture = json.loads(
            (repository / "tests" / "data" / "po2_chipr_2023_release.json").read_text()
        )
        driver_source = """
program test_po2_chipr_import
    use chempeslib_po2_chipr_2023_pes, only: evaluate
    use chempeslib_kinds,              only: wp
    implicit none
    real(wp) :: coupling(1,1,3,3), coordinates(3,3), energy(1), gradient(1,3,3)
    integer  :: atom, direction, input_status
    do
        read(*,*,iostat=input_status) ((coordinates(atom,direction), direction=1,3), atom=1,3)
        if( input_status /= 0 ) exit
        call evaluate(coordinates, 0, energy, gradient, coupling)
        write(*,'(ES26.17E3)') energy(1)
    enddo
end program test_po2_chipr_import
"""
        core = repository / "chempeslib" / "core"
        source = repository / "chempeslib" / "PO2" / "PO2_CHIPR_2023.f90"
        with tempfile.TemporaryDirectory(prefix="chempeslib-po2-chipr-") as temporary:
            directory = Path(temporary)
            driver = directory / "driver.f90"
            executable = directory / "test_po2_chipr"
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
                    str(core / "chempeslib_finite_difference.f90"),
                    str(source),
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
                " ".join(
                    "{:.17e}".format(value)
                    for value in np.asarray(record["geometry_angstrom"]).flat
                )
                for record in fixture["records"]
            ]
            completed = subprocess.run(
                [str(executable)],
                input="\n".join(input_rows) + "\n",
                check=True,
                capture_output=True,
                text=True,
            )
        actual_hartree = np.fromstring(completed.stdout, sep=" ") * EV_TO_HARTREE
        expected_hartree = np.asarray(
            [record["energy_hartree"] for record in fixture["records"]]
        )
        np.testing.assert_allclose(
            actual_hartree,
            expected_hartree,
            # The modern evaluator changes the summation order of the 227-term
            # CHIPR polynomial.  The measured release-to-modernization bound
            # across this fixture is 1.22e-11 hartree.
            atol=1.3e-11,
            rtol=0.0,
        )


if __name__ == "__main__":
    unittest.main()
