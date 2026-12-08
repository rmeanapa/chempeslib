"""Command-line client for complete CHEMPESLIB socket evaluations."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Optional, Sequence, Tuple

import numpy as np

from .contract import PESContractError, PESRequest, Representation
from .derivatives import evaluate_with_numerical_hessian
from .socket_transport import (
    PROTOCOL_NAME,
    PROTOCOL_VERSION,
    PESWireProtocolError,
    RemotePESError,
    SocketPESClient,
)
from .units import ANGSTROM_TO_BOHR


def read_xyz( path: Path ) -> Tuple[Tuple[str, ...], np.ndarray]:
    """Read one standard XYZ geometry without changing its atom order."""

    lines = path.read_text().splitlines()
    if len(lines) < 2:
        raise ValueError("XYZ file must contain an atom count and comment line")
    try:
        atom_count = int(lines[0].strip())
    except ValueError as error:
        raise ValueError("XYZ atom count is not an integer") from error
    if atom_count < 1:
        raise ValueError("XYZ atom count must be positive")
    if len(lines) < atom_count+2:
        raise ValueError("XYZ file contains fewer atom rows than declared")
    symbols = []
    coordinates = np.empty((atom_count, 3), dtype=np.float64)
    for atom_index, line in enumerate(lines[2:atom_count+2]):
        fields = line.split()
        if len(fields) < 4:
            raise ValueError(
                "XYZ atom row {} must contain a symbol and three coordinates".format(
                    atom_index+1
                )
            )
        symbols.append(fields[0])
        try:
            coordinates[atom_index] = [float(value) for value in fields[1:4]]
        except ValueError as error:
            raise ValueError(
                "XYZ atom row {} contains a nonnumeric coordinate".format(
                    atom_index+1
                )
            ) from error
    if not np.all(np.isfinite(coordinates)):
        raise ValueError("XYZ coordinates must all be finite")
    return tuple(symbols), coordinates


def build_parser() -> argparse.ArgumentParser:
    """Build the standalone socket-client argument parser."""

    parser = argparse.ArgumentParser(
        prog="chempeslib-socket-client",
        description=(
            "Request energies, gradients, numerical Hessians, and available "
            "electronic couplings from a CHEMPESLIB socket provider."
        ),
    )
    parser.add_argument("system", help="expected chemical-system name")
    parser.add_argument("surface", help="expected surface name")
    parser.add_argument("coordinates", type=Path, help="XYZ geometry file")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8021)
    parser.add_argument("--unix", help="UNIX-domain socket path instead of TCP")
    parser.add_argument(
        "--units",
        choices=("angstrom", "bohr"),
        default="angstrom",
        help="coordinate units in the XYZ file",
    )
    parser.add_argument(
        "--representation",
        choices=("auto", "adiabatic", "diabatic"),
        default="auto",
    )
    parser.add_argument(
        "--couplings",
        choices=("auto", "yes", "no"),
        default="auto",
        help=(
            "request nonadiabatic couplings when available; diabatic matrix "
            "off-diagonal couplings are always returned"
        ),
    )
    parser.add_argument(
        "--hessian-step-bohr",
        type=float,
        default=1.0e-3,
        help="central-difference displacement used for Hessians",
    )
    parser.add_argument("--timeout", type=float, default=30.0)
    parser.add_argument("--output", type=Path, help="write JSON to this file")
    return parser


def evaluate_remote( arguments: argparse.Namespace ) -> dict:
    """Connect, verify metadata, and return one complete evaluation document."""

    symbols, coordinates = read_xyz(arguments.coordinates)
    coordinates_bohr = (
        coordinates*ANGSTROM_TO_BOHR
        if arguments.units == "angstrom"
        else coordinates
    )
    if arguments.unix:
        client = SocketPESClient.connect_unix(
            arguments.unix,
            timeout=arguments.timeout,
        )
        endpoint = {"transport": "unix", "path": arguments.unix}
    else:
        client = SocketPESClient.connect_tcp(
            arguments.host,
            arguments.port,
            timeout=arguments.timeout,
        )
        endpoint = {
            "transport": "tcp",
            "host": arguments.host,
            "port": arguments.port,
        }
    with client:
        metadata = client.metadata
        if metadata.system_name != arguments.system:
            raise ValueError(
                "server exposes system {!r}, not {!r}".format(
                    metadata.system_name,
                    arguments.system,
                )
            )
        if metadata.surface_name != arguments.surface:
            raise ValueError(
                "server exposes surface {!r}, not {!r}".format(
                    metadata.surface_name,
                    arguments.surface,
                )
            )
        if symbols != metadata.atom_symbols:
            raise ValueError(
                "XYZ atom order {} does not match server order {}".format(
                    symbols,
                    metadata.atom_symbols,
                )
            )
        request = _request_for_metadata(metadata, arguments)
        evaluation = evaluate_with_numerical_hessian(
            client,
            coordinates_bohr,
            request,
            step_bohr=arguments.hessian_step_bohr,
        )
        return _evaluation_document(
            metadata,
            endpoint,
            symbols,
            coordinates_bohr,
            request,
            evaluation.result,
            evaluation.hessian,
            arguments.hessian_step_bohr,
        )


def _request_for_metadata( metadata, arguments ) -> PESRequest:
    """Resolve automatic representation and coupling choices from metadata."""

    capabilities = metadata.capabilities
    if arguments.representation == "auto":
        representation = (
            Representation.DIABATIC
            if capabilities.diabatic_matrix
            else Representation.ADIABATIC
        )
    else:
        representation = Representation(arguments.representation)
    if (
        representation is Representation.DIABATIC
        and not capabilities.diabatic_matrix
    ):
        raise PESContractError("surface does not expose a diabatic matrix")
    if representation is Representation.ADIABATIC and not capabilities.gradient:
        raise PESContractError("surface does not expose adiabatic energies")
    coupling = False
    if representation is Representation.ADIABATIC:
        coupling = (
            capabilities.nonadiabatic_coupling
            if arguments.couplings == "auto"
            else arguments.couplings == "yes"
        )
        if coupling and not capabilities.nonadiabatic_coupling:
            raise PESContractError(
                "surface does not provide nonadiabatic coupling"
            )
    return PESRequest(
        representation=representation,
        gradient=True,
        nonadiabatic_coupling=coupling,
    )


def _evaluation_document(
    metadata,
    endpoint: dict,
    symbols: Tuple[str, ...],
    coordinates_bohr: np.ndarray,
    request: PESRequest,
    result,
    hessian: np.ndarray,
    step_bohr: float,
) -> dict:
    """Convert one evaluation into a portable, explicitly unit-tagged document."""

    document = {
        "protocol": {
            "name": PROTOCOL_NAME,
            "version": PROTOCOL_VERSION,
            **endpoint,
        },
        "surface": {
            "system": metadata.system_name,
            "name": metadata.surface_name,
            "atom_symbols": list(symbols),
            "electronic_states": metadata.state_count,
            "representation": request.representation.value,
        },
        "input": {
            "coordinates_bohr": coordinates_bohr.tolist(),
            "hessian_step_bohr": step_bohr,
        },
        "units": {
            "coordinates": "bohr",
            "energy": "hartree",
            "gradient": "hartree/bohr",
            "hessian": "hartree/bohr^2",
            "nonadiabatic_coupling": "1/bohr",
        },
        "result": {},
    }
    output = document["result"]
    if request.representation is Representation.ADIABATIC:
        output["energy"] = result.energy.tolist()
        output["gradient"] = result.gradient.tolist()
        output["hessian"] = hessian.tolist()
        if result.nonadiabatic_coupling is not None:
            output["nonadiabatic_coupling"] = (
                result.nonadiabatic_coupling.tolist()
            )
    else:
        matrix = np.asarray(result.diabatic_matrix, dtype=np.float64)
        coupling = matrix.copy()
        np.fill_diagonal(coupling, 0.0)
        output["diabatic_matrix"] = matrix.tolist()
        output["diabatic_coupling"] = coupling.tolist()
        output["diabatic_gradient"] = result.diabatic_gradient.tolist()
        output["diabatic_hessian"] = hessian.tolist()
    return document


def main( argv: Optional[Sequence[str]] = None ) -> int:
    """Run the standalone socket client and emit one JSON result document."""

    parser = build_parser()
    arguments = parser.parse_args(argv)
    try:
        document = evaluate_remote(arguments)
    except (
        OSError,
        ValueError,
        PESContractError,
        PESWireProtocolError,
        RemotePESError,
    ) as error:
        parser.error(str(error))
    serialized = json.dumps(document, indent=2, sort_keys=True)+"\n"
    if arguments.output is None:
        print(serialized, end="")
    else:
        arguments.output.write_text(serialized)
        print(arguments.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
