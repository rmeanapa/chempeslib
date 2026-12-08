"""Compile and exercise the standalone Fortran socket client."""

import re
import shutil
import subprocess
import tempfile
import threading
import unittest
from pathlib import Path

from chempeslib.core.socket_transport import SocketPESServer
from tests.test_socket_transport import QuadraticSurface


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
FORTRAN_CLIENT = REPOSITORY_ROOT / "examples" / "chempeslib_socket_client.f90"
FORTRAN_CLIENT_SUPPORT = (
    REPOSITORY_ROOT
    / "examples"
    / "chempeslib_socket_client_support.f90"
)
FORTRAN_SOCKET_WIRE = (
    REPOSITORY_ROOT / "chempeslib" / "core" / "chempeslib_socket_wire.f90"
)


@unittest.skipUnless(shutil.which("gfortran"), "gfortran is unavailable")
class FortranSocketClientTests( unittest.TestCase ):
    @classmethod
    def setUpClass( cls ) -> None:
        cls.temporary_directory = tempfile.TemporaryDirectory()
        cls.executable = Path(cls.temporary_directory.name) / "socket_client"
        cls.geometry = Path(cls.temporary_directory.name) / "H2.xyz"
        cls.geometry.write_text(
            "2\nquadratic test geometry in bohr\n"
            "H 0.0 0.0 -0.7\nH 0.0 0.0 0.7\n"
        )
        subprocess.run(
            [
                "gfortran",
                "-std=f2008",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-fcheck=all",
                "-ffree-form",
                "-J",
                cls.temporary_directory.name,
                str(REPOSITORY_ROOT / "chempeslib" / "core" / "chempeslib_status.f90"),
                str(REPOSITORY_ROOT / "chempeslib" / "core" / "chempeslib_socket_wire.f90"),
                str(FORTRAN_CLIENT_SUPPORT),
                str(FORTRAN_CLIENT),
                "-o",
                str(cls.executable),
            ],
            check=True,
            capture_output=True,
            text=True,
        )

    @classmethod
    def tearDownClass( cls ) -> None:
        cls.temporary_directory.cleanup()

    def test_adiabatic_energy_derivatives_and_coupling( self ) -> None:
        output = self._run_client("adiabatic")
        self.assertIn("Representation: adiabatic", output)
        self.assertIn("ENERGY [hartree]", output)
        self.assertIn("9.7999999999999987E-01", output)
        self.assertIn("GRADIENT [state, atom, xyz; hartree/bohr]", output)
        self.assertIn("NONADIABATIC_COUPLING", output)
        self.assertIn("HESSIAN", output)
        self.assertIn("4.000000000000", output)

    def test_diabatic_matrix_derivatives_and_coupling( self ) -> None:
        output = self._run_client("diabatic")
        self.assertIn("Representation: diabatic", output)
        self.assertIn("DIABATIC_MATRIX", output)
        self.assertIn("DIABATIC_COUPLING", output)
        self.assertIn("4.8999999999999994E-01", output)
        self.assertIn("DIABATIC_GRADIENT", output)
        self.assertIn("HESSIAN", output)

    def test_source_follows_the_modern_fortran_format_manifest( self ) -> None:
        source = (
            FORTRAN_SOCKET_WIRE.read_text()
            + FORTRAN_CLIENT_SUPPORT.read_text()
            + FORTRAN_CLIENT.read_text()
        )
        self.assertNotIn("\t", source)
        self.assertNotIn("!> @brief Evaluate c_", source)
        self.assertNotIn("(:, :, :)", source)
        for constant in (
            "af_inet",
            "sock_stream",
            "max_message_bytes",
            "base64_table",
            "angstrom_to_bohr",
        ):
            self.assertRegex(source, r"\b{}\b".format(constant))
        default_assignments = [
            line
            for line in source.splitlines()
            if re.match(
                r"^ {4}(?:host|port|representation|units|hessian_step)\s+=",
                line,
            )
        ]
        self.assertEqual(len(default_assignments), 5)
        self.assertEqual(
            len({line.index("=") for line in default_assignments}),
            1,
        )
        procedures = re.finditer(
            r"(?m)^\s*(?:pure\s+)?(?:logical\s+)?(?:subroutine|function)\s+"
            r"[a-z][a-z0-9_]*\(.*\)",
            source,
        )
        lines = source.splitlines()
        for procedure in procedures:
            declaration = procedure.group(0)
            self.assertRegex(declaration, r"\( (?:.* )?\)")
            line_index = source[:procedure.start()].count("\n")
            self.assertTrue(lines[line_index-1].lstrip().startswith("!> @brief"))

    def _run_client( self, representation: str ) -> str:
        server = SocketPESServer.listen_tcp(QuadraticSurface())
        server_thread = threading.Thread(target=server.serve_once)
        server_thread.start()
        host, port = server.address
        try:
            process = subprocess.run(
                [
                    str(self.executable),
                    "H2",
                    "quadratic_test",
                    str(self.geometry),
                    host,
                    str(port),
                    representation,
                    "bohr",
                    "1e-4",
                ],
                check=True,
                capture_output=True,
                text=True,
                timeout=15.0,
            )
        finally:
            server.close()
            server_thread.join(timeout=2.0)
        self.assertFalse(server_thread.is_alive())
        return process.stdout


if __name__ == "__main__":
    unittest.main()
