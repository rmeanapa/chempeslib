#!/usr/bin/env python3
"""Convert one released MMunibas RKHS binary into immutable Fortran data."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import struct
from typing import Sequence


TAYLOR_SPLINE_N2_KERNEL = 16
RADIAL_DECAY_POWER = {
    0: 6,
    2: 5,
    4: 4,
}
PARAMETERIZED_KERNELS = {14, 15, 18}


class KernelReader:
    """Read the portable subset of the released gfortran stream format."""

    def __init__(self, payload: bytes) -> None:
        self.payload = payload
        self.offset = 0

    def integer(self) -> int:
        """Read one four-byte little-endian Fortran integer or logical."""

        value = struct.unpack_from("<i", self.payload, self.offset)[0]
        self.offset += 4
        return value

    def real_array(self, count: int) -> tuple[float, ...]:
        """Read binary64 values from the current stream position."""

        values = struct.unpack_from("<{}d".format(count), self.payload, self.offset)
        self.offset += 8*count
        return values

    def skip(self, byte_count: int) -> None:
        """Advance over an unused serialized component."""

        self.offset += byte_count
        if self.offset > len(self.payload):
            raise ValueError("truncated RKHS binary")


def read_kernel(path: Path) -> tuple[tuple[int, ...], tuple[tuple[float, ...], ...], tuple[float, ...]]:
    """Return kernel types, tensor grids, and interpolation coefficients."""

    reader = KernelReader(path.read_bytes())
    dimension_count = reader.integer()
    point_count = reader.integer()
    if dimension_count != 3:
        raise ValueError("only three-dimensional RKHS objects are supported")
    if not reader.integer():
        raise ValueError("RKHS binary does not contain kernel definitions")
    kernel_types = []
    for _ in range(dimension_count):
        kernel_type = reader.integer()
        kernel_types.append(kernel_type)
        if kernel_type in PARAMETERIZED_KERNELS:
            reader.skip(8)
    if not reader.integer():
        raise ValueError("RKHS binary does not contain tensor grids")
    grids = []
    for _ in range(dimension_count):
        if not reader.integer():
            raise ValueError("RKHS binary contains an empty tensor dimension")
        grid_size = reader.integer()
        grids.append(reader.real_array(grid_size))
    if point_count != len(grids[0])*len(grids[1])*len(grids[2]):
        raise ValueError("RKHS point count does not match the tensor-grid shape")
    if reader.integer():
        reader.skip(8*point_count)
    if reader.integer():
        reader.skip(4*point_count)
    if not reader.integer():
        raise ValueError("RKHS binary does not contain interpolation coefficients")
    coefficients = reader.real_array(point_count)
    if kernel_types[0] != TAYLOR_SPLINE_N2_KERNEL:
        raise ValueError("first RKHS dimension must use the order-two Taylor spline")
    for kernel_type in kernel_types[1:]:
        if kernel_type not in RADIAL_DECAY_POWER:
            raise ValueError("unsupported radial kernel type {}".format(kernel_type))
    return tuple(kernel_types), tuple(grids), coefficients


def read_asymptotic_data(
    path: Path,
    section: int = 1,
) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """Read one count-delimited coordinate/coefficient section."""

    lines = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if section < 1:
        raise ValueError("asymptotic section must be positive")
    offset = 0
    records = []
    for current_section in range(1, section+1):
        if offset >= len(lines):
            raise ValueError("asymptotic data does not contain section {}".format(section))
        count = int(lines[offset][0])
        offset += 1
        records = lines[offset:offset+count]
        if len(records) != count or any(len(record) < 2 for record in records):
            raise ValueError("asymptotic data count does not match its records")
        offset += count
    return (
        tuple(float(record[0]) for record in records),
        tuple(float(record[1]) for record in records),
    )


def read_pair_data(path: Path) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """Read the first two numeric columns of one released two-body fit."""

    records = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if not records or any(len(record) < 2 for record in records):
        raise ValueError("paired data must contain at least two numeric columns")
    return (
        tuple(float(record[0]) for record in records),
        tuple(float(record[1]) for record in records),
    )


def array_body(values: Sequence[float]) -> list[str]:
    """Render at most three literals per continuation line."""

    literals = ["{:.17e}_wp".format(value) for value in values]
    lines = []
    for start in range(0, len(literals), 3):
        stop = min(start+3, len(literals))
        suffix = ", &" if stop < len(literals) else " &"
        lines.append("        {}{}".format(", ".join(literals[start:stop]), suffix))
    return lines


def array_declaration(name: str, values: Sequence[float]) -> list[str]:
    """Render one immutable vector without exceeding 255 continuations."""

    chunk_size = 600
    if len(values) <= chunk_size:
        lines = [
            "    real(wp), parameter :: {}({}) = [ &".format(name, len(values)),
        ]
        lines.extend(array_body(values))
        lines.append("        ]")
        return lines
    chunks = [values[start:start+chunk_size] for start in range(0, len(values), chunk_size)]
    lines = []
    chunk_names = []
    for index, chunk in enumerate(chunks, 1):
        chunk_name = "{}_chunk_{:02d}".format(name, index)
        chunk_names.append(chunk_name)
        lines.append(
            "    real(wp), parameter, private :: {}({}) = [ &".format(
                chunk_name, len(chunk)
            )
        )
        lines.extend(array_body(chunk))
        lines.append("        ]")
    lines.append("    real(wp), parameter :: {}({}) = [ &".format(name, len(values)))
    for start in range(0, len(chunk_names), 4):
        stop = min(start+4, len(chunk_names))
        suffix = ", &" if stop < len(chunk_names) else " &"
        lines.append("        {}{}".format(", ".join(chunk_names[start:stop]), suffix))
    lines.append("        ]")
    return lines


def render_module(
    path: Path,
    module_name: str,
    source_label: str,
    asymptotic_path: Path | None = None,
    asymptotic_section: int = 1,
    pair_data: Sequence[tuple[str, Path]] = (),
) -> str:
    """Return a private generated module containing one RKHS fit."""

    kernel_types, grids, coefficients = read_kernel(path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    lines = [
        "! Generated from released model data; do not edit numeric values by hand.",
        "! Source: {}".format(source_label),
        "! SHA256: {}".format(digest),
        "!> @brief Own the immutable tensor grid and coefficients for a released RKHS fit.",
        "module {}".format(module_name),
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: angular_grid, coefficients, first_decay_power, first_radial_grid",
        "    public :: second_decay_power, second_radial_grid",
        "    integer, parameter :: first_decay_power  = {}".format(RADIAL_DECAY_POWER[kernel_types[1]]),
        "    integer, parameter :: second_decay_power = {}".format(RADIAL_DECAY_POWER[kernel_types[2]]),
    ]
    for name, pair_path in pair_data:
        lines.insert(10, "    public :: {}_coefficients, {}_grid".format(name, name))
        lines.insert(3, "! {} SHA256: {}".format(name, hashlib.sha256(pair_path.read_bytes()).hexdigest()))
    lines.extend(array_declaration("angular_grid", grids[0]))
    lines.extend(array_declaration("first_radial_grid", grids[1]))
    lines.extend(array_declaration("second_radial_grid", grids[2]))
    lines.extend(array_declaration("coefficients", coefficients))
    if asymptotic_path is not None:
        asymptotic_grid, asymptotic_coefficients = read_asymptotic_data(
            asymptotic_path,
            asymptotic_section,
        )
        lines.insert(
            10,
            "    public :: asymptotic_coefficients, asymptotic_grid",
        )
        lines.extend(array_declaration("asymptotic_grid", asymptotic_grid))
        lines.extend(array_declaration("asymptotic_coefficients", asymptotic_coefficients))
    for name, pair_path in pair_data:
        pair_grid, pair_coefficients = read_pair_data(pair_path)
        lines.extend(array_declaration("{}_grid".format(name), pair_grid))
        lines.extend(array_declaration("{}_coefficients".format(name), pair_coefficients))
    lines.append("end module {}".format(module_name))
    return "\n".join(lines)+"\n"


def main() -> int:
    """Generate one self-contained Fortran parameter module."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kernel", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--module", required=True)
    parser.add_argument("--source-label", required=True)
    parser.add_argument("--asymptotic", type=Path)
    parser.add_argument("--asymptotic-section", type=int, default=1)
    parser.add_argument(
        "--pair-data",
        action="append",
        default=[],
        metavar="NAME:PATH",
        help="embed the first two columns of a two-body coefficient table",
    )
    arguments = parser.parse_args()
    pair_data = []
    for specification in arguments.pair_data:
        name, separator, path_text = specification.partition(":")
        if not separator or not name.isidentifier():
            parser.error("--pair-data must use NAME:PATH with a valid NAME")
        pair_data.append((name, Path(path_text)))
    arguments.output.write_text(
        render_module(
            arguments.kernel,
            arguments.module,
            arguments.source_label,
            arguments.asymptotic,
            arguments.asymptotic_section,
            pair_data,
        )
    )
    print(arguments.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
