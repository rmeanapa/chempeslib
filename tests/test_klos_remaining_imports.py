"""Independent release checks for the ArN2, HeCH, and HeCrH Klos imports."""

import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np


class RemainingKlosImportTests(unittest.TestCase):
    """Verify released checkpoints and Python geometry ordering."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.repository = Path(__file__).resolve().parents[1]
        cls.compiler = shutil.which("gfortran")

    def compile_and_evaluate(self, source, module_name, evaluator, records):
        """Compile one internal-coordinate evaluator and return its output rows."""

        if self.compiler is None:
            self.skipTest("gfortran is not available")
        component_declarations = (
            "real(wp) :: first_value, second_value"
            if evaluator == "evaluate_components"
            else "real(wp) :: first_value"
        )
        call = (
            "call evaluate_components(distance_bohr, cosine_theta, "
            "first_value, second_value)\n"
            "        write(*,'(2(ES26.17E3,1X))') first_value, second_value"
            if evaluator == "evaluate_components"
            else "call evaluate_fit(distance_bohr, cosine_theta, first_value)\n"
            "        write(*,'(ES26.17E3)') first_value"
        )
        driver_source = """
program test_klos_import
    use chempeslib_kinds, only: wp
    use {module_name},   only: {evaluator}
    implicit none
    real(wp) :: angle_degree, cosine_theta, distance_bohr
    {component_declarations}
    integer :: input_status
    do
        read(*,*,iostat=input_status) distance_bohr, angle_degree
        if( input_status /= 0 ) exit
        cosine_theta = cos(angle_degree*acos(-1.0_wp)/180.0_wp)
        {call}
    enddo
end program test_klos_import
""".format(
            module_name=module_name,
            evaluator=evaluator,
            component_declarations=component_declarations,
            call=call,
        )
        core = self.repository / "chempeslib" / "core"
        with tempfile.TemporaryDirectory(prefix="chempeslib-klos-import-") as temporary:
            directory = Path(temporary)
            driver = directory / "driver.f90"
            executable = directory / "test_klos_import"
            driver.write_text(driver_source)
            subprocess.run(
                [
                    self.compiler,
                    "-std=f2018",
                    "-O2",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    "-Wno-unused-dummy-argument",
                    "-ffree-line-length-none",
                    str(core / "chempeslib_kinds.f90"),
                    str(core / "chempeslib_constants.f90"),
                    str(core / "chempeslib_units.f90"),
                    str(core / "chempeslib_atomic_elements.f90"),
                    str(core / "chempeslib_geometry.f90"),
                    str(core / "chempeslib_internal_coordinates.f90"),
                    str(core / "chempeslib_rkhs.f90"),
                    str(core / "chempeslib_special_functions.f90"),
                    str(source),
                    str(driver),
                    "-o",
                    str(executable),
                ],
                check=True,
                capture_output=True,
                text=True,
                cwd=directory,
            )
            input_rows = [
                "{:.17e} {:.17e}".format(
                    record["distance_bohr"], record["angle_degree"]
                )
                for record in records
            ]
            completed = subprocess.run(
                [str(executable)],
                input="\n".join(input_rows)+"\n",
                check=True,
                capture_output=True,
                text=True,
            )
        return np.vstack(
            [np.fromstring(line, sep=" ") for line in completed.stdout.splitlines()]
        )

    def release_records(self, name):
        """Load one immutable fixture captured from a released evaluator."""

        path = self.repository / "tests" / "data" / name
        return json.loads(path.read_text())["records"]

    def test_python_adapters_order_published_atoms(self) -> None:
        """Place each rare gas first and preserve the published diatom direction."""

        from chempeslib.ArN2 import check as check_arn2
        from chempeslib.HeCH import check as check_hech
        from chempeslib.HeCrH import check as check_hecrh

        cases = (
            (
                check_arn2,
                "ArN2",
                "ArN2_Klos_2019",
                ("Ar", "N", "N"),
                [1, 0, 2],
            ),
            (
                check_hech,
                "HeCH",
                "HeCH_Klos_2015",
                ("He", "C", "H"),
                [1, 2, 0],
            ),
            (
                check_hecrh,
                "HeCrH",
                "HeCrH_Klos_2016_RCCSDT",
                ("He", "H", "Cr"),
                [1, 2, 0],
            ),
        )
        for checker, system, surface, expected, expected_indices in cases:
            geometry = [
                [expected[2], 0.0, 0.0, 0.7],
                [expected[0], -3.0, 0.0, 0.0],
                [expected[1], 0.0, 0.0, -0.7],
            ]
            with self.subTest(surface=surface):
                _, rank = checker(system, surface, geometry)
                self.assertEqual(rank[:, 0].tolist(), list(expected))
                self.assertEqual(rank[:, 1].tolist(), expected_indices)

    def test_arn2_release_grid(self) -> None:
        """Match 63 points sampled across the released Ar--N2 output grid."""

        records = self.release_records("arn2_klos_2019_release.json")
        actual = self.compile_and_evaluate(
            self.repository / "chempeslib" / "ArN2" / "ArN2_Klos_2019.f90",
            "chempeslib_arn2_klos_2019_pes",
            "evaluate_fit",
            records,
        )[:, 0]
        expected = np.asarray(
            [record["energy_inverse_centimeter"] for record in records]
        )
        np.testing.assert_allclose(actual, expected, atol=5.1e-4, rtol=2.0e-10)

    def test_hech_release_grid(self) -> None:
        """Match 63 released He--CH Vsum and Vdif checkpoints."""

        records = self.release_records("hech_klos_2015_release.json")
        actual = self.compile_and_evaluate(
            self.repository / "chempeslib" / "HeCH" / "HeCH_Klos_2015.f90",
            "chempeslib_hech_klos_2015_pes",
            "evaluate_components",
            records,
        )
        expected = np.asarray(
            [
                [
                    record["vsum_inverse_centimeter"],
                    record["vdif_inverse_centimeter"],
                ]
                for record in records
            ]
        )
        np.testing.assert_allclose(actual, expected, atol=5.1e-4, rtol=2.0e-10)

    def test_hecrh_rccsdt_release_grid(self) -> None:
        """Match 63 points evaluated by the released RCCSD(T) source."""

        records = self.release_records("hecrh_klos_2016_rccsdt_release.json")
        actual = self.compile_and_evaluate(
            self.repository
            / "chempeslib"
            / "HeCrH"
            / "HeCrH_Klos_2016_RCCSDT.f90",
            "chempeslib_hecrh_klos_2016_rccsdt_pes",
            "evaluate_fit",
            records,
        )[:, 0]
        expected = np.asarray(
            [record["energy_inverse_centimeter"] for record in records]
        )
        np.testing.assert_allclose(actual, expected, atol=5.0e-8, rtol=2.0e-12)

    def test_hecrh_mrcisdq_release_grid(self) -> None:
        """Match 63 points evaluated by the released MRCISD+Q source."""

        records = self.release_records("hecrh_klos_2016_mrcisdq_release.json")
        actual = self.compile_and_evaluate(
            self.repository
            / "chempeslib"
            / "HeCrH"
            / "HeCrH_Klos_2016_MRCISDQ.f90",
            "chempeslib_hecrh_klos_2016_mrcisdq_pes",
            "evaluate_fit",
            records,
        )[:, 0]
        expected = np.asarray(
            [record["energy_inverse_centimeter"] for record in records]
        )
        np.testing.assert_allclose(actual, expected, atol=5.0e-8, rtol=2.0e-12)


if __name__ == "__main__":
    unittest.main()
