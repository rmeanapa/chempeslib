"""Tests for dependency-complete standalone PES exports."""

import json
import shutil
import socket
import subprocess
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from chempeslib.core.contract import PESRequest
from chempeslib.core.socket_transport import SocketPESClient
from chempeslib.core.units import ANGSTROM_TO_BOHR, EV_TO_HARTREE
from chempeslib.core.registry import discover_surface_sources
from scripts.export_standalone import (
    combined_source,
    example_driver,
    export_notices,
    export_surface,
    native_provider_registry,
    select_surface,
    surface_interface,
)


class ExportStandaloneTests(unittest.TestCase):
    def assert_notice_embedded(self, generated: str, path: Path) -> None:
        comments = "\n".join(
            line[2:] for line in generated.splitlines()
            if line.startswith("! ") or line == "!"
        )
        self.assertIn(path.read_text(encoding="utf-8").rstrip("\n"), comments)

    def test_identical_notices_and_shared_license_text_are_embedded_once(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            (root / "LICENSES").mkdir()
            (root / "NOTICE").write_text("Project notice")
            (root / "LICENSE").write_text("Project license")
            (root / "LICENSES/Apache-2.0.txt").write_text("Inherited terms")
            shared = root / "LICENSES/shared.txt"
            shared.write_text("  Original conditions\n\n    Original disclaimer\n")
            sources = [root / name for name in ("dependency.f90", "surface.f90")]
            notice = "Crédit original\nLicense-File: LICENSES/shared.txt\n"
            for source in sources:
                source.with_suffix(".license").write_text(notice, encoding="utf-8")
            with patch("scripts.export_standalone.REPOSITORY_ROOT", root):
                generated = export_notices(sources)
            self.assertIn("! Notice from dependency.license", generated)
            self.assertIn("! Notice from surface.license", generated)
            self.assertEqual(generated.count("Crédit original"), 1)
            self.assertEqual(generated.count("Original conditions"), 1)
            self.assert_notice_embedded(generated, shared)

    def test_all_recorded_notices_have_fortran_sources_and_complete_texts(self) -> None:
        root = Path(__file__).resolve().parents[1]
        records = sorted((root / "chempeslib").rglob("*.license"))
        self.assertTrue(records)
        for record in records:
            with self.subTest(record=record.relative_to(root)):
                source = record.with_suffix(".f90")
                self.assertTrue(source.is_file(), str(source))
                generated = export_notices((source,))
                self.assert_notice_embedded(generated, record)
                for line in record.read_text(encoding="utf-8").splitlines():
                    if line.startswith("License-File:"):
                        path = root / line.split(":", 1)[1].strip()
                        self.assert_notice_embedded(generated, path)

    def test_every_callable_surface_can_generate_an_example(self) -> None:
        sources = tuple(
            source for source in discover_surface_sources() if source.is_surface
        )
        fixture = json.loads(
            (
                Path(__file__).resolve().parent
                / "data"
                / "all_surface_references.json"
            ).read_text()
        )["surfaces"]
        self.assertEqual(len(sources), len(fixture))
        for source in sources:
            with self.subTest(
                surface="{}/{}".format(
                    source.system_name, source.surface_name
                )
            ):
                driver = example_driver(
                    source, geometry_count=1, difference_step=1.0e-3
                )
                self.assertIn("program chempeslib_standalone_example", driver)

    def test_every_callable_surface_can_generate_a_native_registry(self) -> None:
        for source in discover_surface_sources():
            if not source.is_surface:
                continue
            atoms = None
            if source.system_name == "Aln":
                _, _, atom_count, _ = surface_interface(source)
                atoms = ("Al",) * atom_count
            elif source.system_name == "AlmHn":
                _, _, atom_count, _ = surface_interface(source)
                atoms = ("Al",) + ("H",) * (atom_count - 1)
            elif source.system_name == "SiOH":
                atoms = ("Si", "O", "H")
            with self.subTest(
                surface="{}/{}".format(
                    source.system_name,
                    source.surface_name,
                )
            ):
                registry = native_provider_registry(source, atoms)
                self.assertIn(
                    "module chempeslib_generated_provider_registry",
                    registry,
                )

    def test_combined_source_contains_core_before_surface(self) -> None:
        source = select_surface("H3/H3_GEN_A2_2002")
        combined = combined_source(source)
        self.assertEqual(
            "! No separate license record is on file for this evaluator." in combined,
            not source.path.with_suffix(".license").is_file(),
        )
        self.assertIn("module chempeslib_legacy_coordinates", combined)
        self.assertIn("module chempeslib_h3_2002_basis", combined)
        self.assertIn("module chempeslib_h3_gen_a2_2002_pes", combined)
        self.assertLess(
            combined.index("module chempeslib_legacy_coordinates"),
            combined.index("module chempeslib_h3_2002_basis"),
        )
        self.assertLess(
            combined.index("module chempeslib_h3_2002_basis"),
            combined.index("module chempeslib_h3_gen_a2_2002_pes"),
        )

    def test_co2_export_orders_rkhs_dependencies(self) -> None:
        source = select_surface("CO2/CO2_1Ap_RKHS")
        combined = combined_source(source)
        self.assertLess(
            combined.index("module chempeslib_rkhs"),
            combined.index("module chempeslib_co2_rkhs_runtime"),
        )
        self.assertLess(
            combined.index("module chempeslib_co2_rkhs_runtime"),
            combined.index("module chempeslib_co2_1ap_rkhs_pes"),
        )

    def test_formic_acid_dimer_export_orders_invariant_dependencies(self) -> None:
        source = select_surface("C2H4O4/C2H4O4_FAD_PIP")
        combined = combined_source(source)
        self.assertLess(
            combined.index("module chempeslib_c2h4o4_parameters"),
            combined.index("module chempeslib_c2h4o4_fad_pip_pes"),
        )
        self.assertLess(
            combined.index("module chempeslib_c2h4o4_invariants"),
            combined.index("module chempeslib_c2h4o4_fad_pip_pes"),
        )

    def test_h5o2p_export_orders_pip_dependencies(self) -> None:
        combined = combined_source(select_surface("H5O2p/H5O2p_PIP_2005"))
        owner = combined.index("module chempeslib_h5o2p_pip_2005_pes")
        self.assertLess(
            combined.index("module chempeslib_h5o2p_pip_parameters"),
            owner,
        )
        self.assertLess(
            combined.index("module chempeslib_h5o2p_pip_basis"),
            owner,
        )

    def test_malonaldehyde_export_orders_parameter_dependency(self) -> None:
        source = select_surface(
            "malonaldehyde/malonaldehyde_MHT_2014"
        )
        combined = combined_source(source)
        self.assertLess(
            combined.index(
                "module chempeslib_malonaldehyde_mht_parameters"
            ),
            combined.index(
                "module chempeslib_malonaldehyde_mht_2014_pes"
            ),
        )

    def test_hni_export_orders_fixed_environment_dependency(self) -> None:
        source = select_surface("HNi/HNi_EAM5_1995")
        combined = combined_source(source)
        self.assertLess(
            combined.index("module chempeslib_hni_eam5_parameters"),
            combined.index("module chempeslib_hni_eam5_1995_pes"),
        )
        self.assertLess(
            combined.index("module chempeslib_hni_ni111_parameters"),
            combined.index("module chempeslib_hni_eam5_1995_pes"),
        )

    def test_hni_eam67_exports_order_runtime_dependencies(self) -> None:
        for surface_name, module_name in (
            ("HNi/HNi_EAM6_1996", "chempeslib_hni_eam6_1996_pes"),
            ("HNi/HNi_EAM7_1998", "chempeslib_hni_eam7_1998_pes"),
        ):
            combined = combined_source(select_surface(surface_name))
            self.assertLess(
                combined.index("module chempeslib_hni_eam67_parameters"),
                combined.index("module chempeslib_hni_eam67_runtime"),
            )
            self.assertLess(
                combined.index("module chempeslib_hni_eam67_runtime"),
                combined.index("module {}".format(module_name)),
            )
            self.assertLess(
                combined.index("module chempeslib_hni_ni111_parameters"),
                combined.index("module {}".format(module_name)),
            )

    def test_ch4ni_export_orders_fixed_environment_and_runtime(self) -> None:
        combined = combined_source(select_surface(
            "CH4Ni/CH4Ni_EAM6_J1_1996"
        ))
        self.assertLess(
            combined.index("module chempeslib_ch4ni_ni111_parameters"),
            combined.index("module chempeslib_ch4ni_runtime"),
        )
        self.assertLess(
            combined.index("module chempeslib_ch4ni_runtime"),
            combined.index("module chempeslib_ch4ni_eam6_j1_1996_pes"),
        )
        self.assertLess(
            combined.index("module chempeslib_finite_difference"),
            combined.index("module chempeslib_ch4ni_eam6_j1_1996_pes"),
        )

    def test_example_reports_numerical_gradient_and_hessian(self) -> None:
        source = select_surface("H3_GEN_A2_2002")
        driver = example_driver(source, geometry_count=1, difference_step=1.0e-3)
        self.assertIn("interface", driver)
        self.assertIn("subroutine pes( x, igrad, energy, gradient, coupling )", driver)
        self.assertIn("call pes( coordinates, 0, energy, gradient, coupling )", driver)
        self.assertIn("call central_finite_difference", driver)
        self.assertIn("numerical_gradient", driver)
        self.assertIn("numerical_hessian", driver)
        self.assertNotIn("mixed_pp", driver)

    def test_example_uses_system_specific_regression_geometries(self) -> None:
        source = select_surface("BrNH3/BrNH3_VBMM_2026")
        driver = example_driver(source, geometry_count=1, difference_step=1.0e-3)
        self.assertIn("9.50999226250999974d-01", driver)
        self.assertIn("-2.27510306270600005d+00", driver)

    def test_export_writes_source_and_optional_driver(self) -> None:
        source = select_surface("HeBeO/HeBeO_Klos_2013")
        root = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as temporary_directory:
            outputs = export_surface(
                source,
                Path(temporary_directory),
                with_driver=True,
                geometry_count=1,
                difference_step=1.0e-3,
            )
            self.assertEqual(len(outputs), 2)
            self.assertTrue(all(path.is_file() for path in outputs))
            self.assertIn(
                "module chempeslib_finite_difference",
                outputs[0].read_text(),
            )
            for output in outputs:
                generated = output.read_text(encoding="utf-8")
                for path in (
                    root / "NOTICE", root / "LICENSE", root / "LICENSES/Apache-2.0.txt",
                    source.path.with_suffix(".license"), root / "LICENSES/CC-BY-4.0.txt",
                ):
                    self.assert_notice_embedded(generated, path)
                self.assertNotIn("! Notice from chempeslib/KrNO/", generated)
            self.assertIn(outputs[0].name, outputs[1].read_text())
            self.assertNotIn("! No separate license record is on file", outputs[0].read_text())

    def test_shared_dependency_notice_travels_with_bare_and_socket_source(self) -> None:
        source = select_surface("NeNO/NeNO_Klos_2016_v0")
        record = source.path.with_name("chempeslib_neno_parameters.license")
        mit_license = Path(__file__).resolve().parents[1] / "LICENSES/MIT.txt"
        for with_socket in (False, True):
            with self.subTest(socket_server=with_socket):
                generated = combined_source(source, include_socket_server=with_socket)
                self.assert_notice_embedded(generated, record)
                self.assert_notice_embedded(generated, mit_license)
                self.assertNotIn("! Notice from LICENSES/CC-BY-4.0.txt", generated)

    def test_native_socket_export_contains_registry_and_server(self) -> None:
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        source = select_surface("OH2/OH2_LEPS_JW1977")
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory = Path(temporary_directory)
            outputs = export_surface(
                source,
                directory,
                with_driver=False,
                geometry_count=1,
                difference_step=1.0e-3,
                with_socket_server=True,
            )
            generated = outputs[0].read_text()
            self.assertIn(
                "module chempeslib_generated_provider_registry",
                generated,
            )
            self.assertIn("program chempeslib_native_socket_server", generated)
            subprocess.run(
                [
                    compiler,
                    "-std=f2018",
                    "-pedantic",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    "-Wimplicit-interface",
                    "-fimplicit-none",
                    "-J",
                    str(directory),
                    str(outputs[0]),
                    "-o",
                    str(directory / "native-server"),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            probe = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
            probe.bind(("127.0.0.1", 0))
            port = probe.getsockname()[1]
            probe.close()
            server = subprocess.Popen(
                [
                    str(directory / "native-server"),
                    "127.0.0.1",
                    str(port),
                    "1",
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            client = None
            try:
                for _ in range(100):
                    try:
                        client = SocketPESClient.connect_tcp(
                            "127.0.0.1",
                            port,
                        )
                        break
                    except ConnectionRefusedError:
                        time.sleep(0.01)
                self.assertIsNotNone(client)
                coordinates_angstrom = np.asarray([
                    [0.00, 0.00, 0.13],
                    [0.93, 0.11, 0.39],
                    [1.86, 0.22, 0.00],
                ])
                result = client.evaluate(
                    coordinates_angstrom * ANGSTROM_TO_BOHR,
                    PESRequest(),
                )
                np.testing.assert_allclose(
                    result.energy,
                    [0.737493160996366970 * EV_TO_HARTREE],
                    rtol=1.0e-13,
                    atol=1.0e-14,
                )
                client.close()
                client = None
                stdout, stderr = server.communicate(timeout=5.0)
                self.assertEqual(server.returncode, 0, stdout + stderr)
            finally:
                if client is not None:
                    client.close()
                if server.poll() is None:
                    server.terminate()
                    server.wait(timeout=5.0)

    def test_exported_example_compiles_and_runs( self ) -> None:
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        source = select_surface("HeH2p/HeH2p_DIM_1976")
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory = Path(temporary_directory)
            source_output, driver_output = export_surface(
                source,
                directory,
                with_driver=True,
                geometry_count=1,
                difference_step=1.0e-3,
            )
            executable = directory / "example"
            subprocess.run(
                [
                    compiler,
                    "-std=f2018",
                    "-pedantic",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    "-Wimplicit-interface",
                    "-fimplicit-none",
                    "-J",
                    str(directory),
                    str(source_output),
                    str(driver_output),
                    "-o",
                    str(executable),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            completed = subprocess.run(
                [str(executable)],
                check=True,
                capture_output=True,
                text=True,
            )
        self.assertIn("numerical_gradient", completed.stdout)
        self.assertIn("numerical_hessian", completed.stdout)


if __name__ == "__main__":
    unittest.main()
