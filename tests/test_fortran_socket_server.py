"""Compile and exercise the native Fortran PES socket server."""

import shutil
import socket
import subprocess
import tempfile
import time
import unittest
from pathlib import Path

import numpy as np

from chempeslib.core.python.contract import PESRequest
from chempeslib.core.python.socket_transport import (
    PROTOCOL_NAME,
    PROTOCOL_VERSION,
    SocketPESClient,
    _receive_message,
    _send_message,
)


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
CORE = REPOSITORY_ROOT / "chempeslib" / "core"


DRIVER_SOURCE = r"""
program test_native_socket_server
    use chempeslib_contract, only: pes_metadata_t, pes_request_t, pes_result_t
    use chempeslib_kinds, only: wp
    use chempeslib_provider_registry, only: pes_provider_evaluator, pes_provider_t
    use chempeslib_socket_server, only: serve_native_provider
    use chempeslib_status, only: chempeslib_status_t
    implicit none
    type(pes_metadata_t)                   :: metadata
    type(pes_provider_t)                   :: provider
    type(chempeslib_status_t)               :: status
    procedure(pes_provider_evaluator), pointer :: evaluator
    character(len=32)                      :: argument
    integer                                :: port
    call get_command_argument(1, argument)
    read(argument, *) port
    metadata%system_name                         = 'H2'
    metadata%surface_name                        = 'native_quadratic'
    metadata%state_count                         = 1
    metadata%capabilities%gradient               = .true.
    metadata%capabilities%nonadiabatic_coupling  = .false.
    metadata%capabilities%diabatic_matrix        = .false.
    metadata%capabilities%diabatic_gradient      = .false.
    allocate(metadata%atom_symbols(2))
    metadata%atom_symbols = [character(len=3) :: 'H', 'H']
    evaluator => evaluate_quadratic
    call provider%bind(metadata, evaluator, status)
    call serve_native_provider(provider, '127.0.0.1', port, status, maximum_clients=1)
    if( status%failed() )then
        write(*, '(a)') trim(status%message)
        error stop 1
    endif

    contains

    !> @brief Evaluate a one-state quadratic surface in atomic units.
    subroutine evaluate_quadratic( coordinates, request, result, evaluation_status )
        real(wp), intent(in)                       :: coordinates(:,:)
        type(pes_request_t), intent(in)            :: request
        type(pes_result_t), intent(inout)          :: result
        type(chempeslib_status_t), intent(inout)    :: evaluation_status
        integer                                    :: atom, direction
        if( evaluation_status%failed() ) return
        allocate(result%energy(1))
        result%energy(1) = sum(coordinates*coordinates)
        if( request%gradient )then
            allocate(result%gradient(1,size(coordinates, 1),3))
            do atom = 1, size(coordinates, 1)
                do direction = 1, 3
                    result%gradient(1,atom,direction) = 2.0_wp*coordinates(atom,direction)
                enddo
            enddo
        endif
    end subroutine evaluate_quadratic
end program test_native_socket_server
"""


@unittest.skipUnless(shutil.which("gfortran"), "gfortran is unavailable")
class FortranSocketServerTests(unittest.TestCase):
    """Verify Python-to-Fortran protocol compatibility."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.temporary_directory = tempfile.TemporaryDirectory()
        directory = Path(cls.temporary_directory.name)
        driver = directory / "driver.f90"
        cls.executable = directory / "native_socket_server"
        driver.write_text(DRIVER_SOURCE)
        subprocess.run(
            [
                "gfortran",
                "-std=f2018",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-J",
                str(directory),
                str(CORE / "chempeslib_kinds.f90"),
                str(CORE / "chempeslib_status.f90"),
                str(CORE / "chempeslib_contract.f90"),
                str(CORE / "chempeslib_provider_registry.f90"),
                str(CORE / "chempeslib_socket_wire.f90"),
                str(CORE / "chempeslib_socket_server.f90"),
                str(driver),
                "-o",
                str(cls.executable),
            ],
            check=True,
            capture_output=True,
            text=True,
            cwd=directory,
        )

    @classmethod
    def tearDownClass(cls) -> None:
        cls.temporary_directory.cleanup()

    def test_python_client_evaluates_native_fortran_provider(self) -> None:
        """Exchange metadata, coordinates, energy, and gradient across languages."""

        probe = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
        probe.close()
        server = subprocess.Popen(
            [str(self.executable), str(port)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        client = None
        try:
            for _ in range(100):
                try:
                    client = SocketPESClient.connect_tcp("127.0.0.1", port)
                    break
                except ConnectionRefusedError:
                    time.sleep(0.01)
            self.assertIsNotNone(client, "native Fortran server did not start")
            self.assertEqual(client.metadata.system_name, "H2")
            self.assertEqual(client.metadata.surface_name, "native_quadratic")
            coordinates = np.asarray([
                [0.0, 0.0, -0.7],
                [0.0, 0.0, 0.7],
            ])
            result = client.evaluate(coordinates, PESRequest(gradient=True))
            np.testing.assert_allclose(result.energy, [0.98], rtol=0.0, atol=1.0e-14)
            np.testing.assert_allclose(
                result.gradient,
                2.0 * coordinates[np.newaxis, :, :],
                rtol=0.0,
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

    def test_native_server_rejects_an_incompatible_version(self) -> None:
        """Reject protocol v1 instead of accepting a shadowed version value."""

        probe = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
        probe.close()
        server = subprocess.Popen(
            [str(self.executable), str(port)],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        connection = None
        try:
            for _ in range(100):
                try:
                    connection = socket.create_connection(
                        ("127.0.0.1", port), timeout=1.0
                    )
                    break
                except ConnectionRefusedError:
                    time.sleep(0.01)
            self.assertIsNotNone(connection, "native Fortran server did not start")
            _send_message(connection, {
                "operation": "hello",
                "protocol": PROTOCOL_NAME,
                "version": PROTOCOL_VERSION-1,
            })
            response = _receive_message(connection)
            self.assertEqual(response["status"], "error")
            self.assertIn("incompatible", response["message"])
            connection.close()
            connection = None
            stdout, stderr = server.communicate(timeout=5.0)
            self.assertNotEqual(server.returncode, 0, stdout + stderr)
        finally:
            if connection is not None:
                connection.close()
            if server.poll() is None:
                server.terminate()
                server.wait(timeout=5.0)


if __name__ == "__main__":
    unittest.main()
