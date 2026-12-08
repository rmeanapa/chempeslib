"""End-to-end tests for the standalone socket client program."""

import contextlib
import io
import json
import tempfile
import threading
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.socket_transport import SocketPESServer
from chempeslib.core.python.socket_client_cli import main, read_xyz
from tests.test_socket_transport import QuadraticSurface


class SocketClientCLITests( unittest.TestCase ):
    def test_read_xyz_preserves_symbols_and_coordinates( self ) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "geometry.xyz"
            path.write_text("2\nH2 in bohr\nH 0 0 -0.7\nH 0 0 0.7\n")
            symbols, coordinates = read_xyz(path)
        self.assertEqual(symbols, ("H", "H"))
        np.testing.assert_array_equal(
            coordinates,
            [[0.0, 0.0, -0.7], [0.0, 0.0, 0.7]],
        )

    def test_tcp_program_reports_all_adiabatic_quantities( self ) -> None:
        document = self._run_client("adiabatic")
        result = document["result"]
        self.assertEqual(document["protocol"]["transport"], "tcp")
        self.assertEqual(document["surface"]["system"], "H2")
        self.assertEqual(document["units"]["hessian"], "hartree/bohr^2")
        self.assertEqual(np.asarray(result["energy"]).shape, (2,))
        self.assertEqual(np.asarray(result["gradient"]).shape, (2, 2, 3))
        self.assertEqual(
            np.asarray(result["hessian"]).shape,
            (2, 2, 3, 2, 3),
        )
        self.assertEqual(
            np.asarray(result["nonadiabatic_coupling"]).shape,
            (2, 2, 2, 3),
        )

    def test_tcp_program_reports_all_diabatic_quantities( self ) -> None:
        document = self._run_client("diabatic")
        result = document["result"]
        self.assertEqual(
            np.asarray(result["diabatic_matrix"]).shape,
            (2, 2),
        )
        coupling = np.asarray(result["diabatic_coupling"])
        np.testing.assert_array_equal(np.diag(coupling), np.zeros(2))
        self.assertNotEqual(coupling[0, 1], 0.0)
        self.assertEqual(
            np.asarray(result["diabatic_gradient"]).shape,
            (2, 2, 2, 3),
        )
        self.assertEqual(
            np.asarray(result["diabatic_hessian"]).shape,
            (2, 2, 2, 3, 2, 3),
        )

    def _run_client( self, representation: str ) -> dict:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "geometry.xyz"
            path.write_text("2\nH2 in bohr\nH 0 0 -0.7\nH 0 0 0.7\n")
            server = SocketPESServer.listen_tcp(QuadraticSurface())
            server_thread = threading.Thread(target=server.serve_once)
            server_thread.start()
            host, port = server.address
            output = io.StringIO()
            try:
                with contextlib.redirect_stdout(output):
                    exit_status = main(
                        [
                            "H2",
                            "quadratic_test",
                            str(path),
                            "--host",
                            host,
                            "--port",
                            str(port),
                            "--units",
                            "bohr",
                            "--representation",
                            representation,
                            "--couplings",
                            "yes" if representation == "adiabatic" else "no",
                            "--hessian-step-bohr",
                            "1e-4",
                        ]
                    )
            finally:
                server.close()
                server_thread.join(timeout=2.0)
            self.assertFalse(server_thread.is_alive())
            self.assertEqual(exit_status, 0)
            return json.loads(output.getvalue())


if __name__ == "__main__":
    unittest.main()
