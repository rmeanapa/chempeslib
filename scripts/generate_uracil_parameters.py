#!/usr/bin/env python3
"""Generate immutable uracil vibronic-model parameters from the QML release."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "tests/data/external_parameters/Uracil"
OUTPUT = ROOT / "chempeslib/C4H4N2O2/chempeslib_uracil_vcm_parameters.f90"
STATE_COUNT = 4
MODE_COUNT = 36


def digest(path: Path) -> str:
    """Return the SHA-256 digest of one released parameter file."""

    return hashlib.sha256(path.read_bytes()).hexdigest()


def literal(value: float) -> str:
    """Return a round-trip-safe working-precision literal."""

    return "{:.17e}_wp".format(value)


def render_values(name: str, values: list[float]) -> list[str]:
    """Render one one-dimensional real parameter array."""

    lines = ["    real(wp), parameter :: {}({}) = [ &".format(name, len(values))]
    for start in range(0, len(values), 3):
        record = ", ".join(literal(value) for value in values[start:start+3])
        lines.append("        & "+record+(", &" if start+3 < len(values) else " &"))
    lines.append("        ]")
    return lines


def render_array(name: str, shape: tuple[int, ...], values: list[float]) -> list[str]:
    """Render one immutable real array in Fortran column-major order."""

    if len(values) > 600:
        lines: list[str] = []
        chunks = []
        for index, start in enumerate(range(0, len(values), 600), 1):
            chunk_name = "{}_chunk_{:03d}".format(name, index)
            chunks.append(chunk_name)
            lines.extend(render_values(chunk_name, values[start:start+600]))
        dimensions = ",".join(str(value) for value in shape)
        shape_values = ", ".join(str(value) for value in shape)
        lines.append("    real(wp), parameter :: {}({}) = reshape([ &".format(name, dimensions))
        for index, chunk_name in enumerate(chunks):
            lines.append("        & "+chunk_name+(", &" if index+1 < len(chunks) else " &"))
        lines.append("        ], [{}])".format(shape_values))
        return lines
    dimensions = ",".join(str(value) for value in shape)
    shape_values = ", ".join(str(value) for value in shape)
    declaration = "    real(wp), parameter :: {}({}) = ".format(name, dimensions)
    if len(shape) > 1:
        declaration += "reshape([ &"
    else:
        declaration += "[ &"
    lines = [declaration]
    for start in range(0, len(values), 3):
        record = ", ".join(literal(value) for value in values[start:start+3])
        lines.append("        & "+record+(", &" if start+3 < len(values) else " &"))
    lines.append("        ], [{}])".format(shape_values) if len(shape) > 1 else "        ]")
    return lines


def read_geometry() -> tuple[list[float], list[float]]:
    """Read the released reference Cartesian geometry and coordinate masses."""

    records = [line.split() for line in (SOURCE/"R0.txt").read_text().splitlines() if line.strip()]
    if len(records) != MODE_COUNT or any(len(record) != 2 for record in records):
        raise ValueError("R0.txt must contain 36 coordinate/mass pairs")
    return ([float(record[0]) for record in records], [float(record[1]) for record in records])


def read_transformation() -> list[float]:
    """Read the released Cartesian-to-normal-mode transformation."""

    rows = [
        [float(value) for value in line.split()]
        for line in (SOURCE/"V0.txt").read_text().splitlines()
        if line.strip()
    ]
    if len(rows) != MODE_COUNT or any(len(row) != MODE_COUNT for row in rows):
        raise ValueError("V0.txt must contain a 36 by 36 matrix")
    return [rows[row][column] for column in range(MODE_COUNT) for row in range(MODE_COUNT)]


def zeros(*shape: int) -> list:
    """Create one nested zero-filled list."""

    if len(shape) == 1:
        return [0.0 for _ in range(shape[0])]
    return [zeros(*shape[1:]) for _ in range(shape[0])]


def parse_model() -> dict[str, list]:
    """Parse the sparse released vibronic-coupling parameter file."""

    lines = iter((SOURCE/"param_VCM.dat").read_text().splitlines())
    model = {
        "energy": zeros(STATE_COUNT),
        "linear": zeros(STATE_COUNT, MODE_COUNT),
        "quartic": zeros(STATE_COUNT, MODE_COUNT),
        "coupling": zeros(STATE_COUNT, STATE_COUNT, MODE_COUNT),
        "quadratic": zeros(STATE_COUNT, MODE_COUNT),
        "morse_depth": zeros(STATE_COUNT, MODE_COUNT),
        "morse_exponent": zeros(STATE_COUNT, MODE_COUNT),
        "morse_center": zeros(STATE_COUNT, MODE_COUNT),
        "morse_offset": zeros(STATE_COUNT, MODE_COUNT),
        "frequency": zeros(MODE_COUNT),
    }

    def section(expected: str) -> list[list[str]]:
        label = next(lines).strip()
        if label != expected:
            raise ValueError("expected {} section, found {}".format(expected, label))
        count = int(next(lines))
        return [next(lines).split() for _ in range(count)]

    for state, value in section("epsilon"):
        model["energy"][int(state)] = float(value)
    for state, mode, value in section("kappa_LVC"):
        model["linear"][int(state)][int(mode)-1] = float(value)
    for state, mode, value in section("k_quartic"):
        model["quartic"][int(state)][int(mode)-1] = float(value)
    for first, second, mode, value in section("lambda"):
        i, j, k = int(first), int(second), int(mode)-1
        model["coupling"][i][j][k] = float(value)
        model["coupling"][j][i][k] = float(value)
    for state, mode, value in section("gamma"):
        model["quadratic"][int(state)][int(mode)-1] = float(value)
    for state, mode, depth, exponent, center, offset in section("morse_param"):
        i, k = int(state), int(mode)-1
        model["morse_depth"][i][k] = float(depth)
        model["morse_exponent"][i][k] = float(exponent)
        model["morse_center"][i][k] = float(center)
        model["morse_offset"][i][k] = float(offset)
    for mode, value in section("Freq"):
        model["frequency"][int(mode)-1] = float(value)
    try:
        next(lines)
    except StopIteration:
        return model
    raise ValueError("unexpected trailing uracil parameter records")


def flatten_2d(values: list[list[float]]) -> list[float]:
    """Flatten a two-dimensional list in Fortran storage order."""

    return [values[row][column] for column in range(len(values[0])) for row in range(len(values))]


def flatten_3d(values: list[list[list[float]]]) -> list[float]:
    """Flatten a three-dimensional list in Fortran storage order."""

    return [
        values[first][second][mode]
        for mode in range(len(values[0][0]))
        for second in range(len(values[0]))
        for first in range(len(values))
    ]


def generated_source() -> str:
    """Return the immutable surface-owned parameter module."""

    reference, masses = read_geometry()
    model = parse_model()
    lines = [
        "!> @brief Store immutable parameters for the uracil vibronic-coupling model.",
        "! Generated from QuantumModelLib revision 64d14d724dc5c5fc6350c837d93c3b2c35bca4ee.",
    ]
    for name in ("R0.txt", "V0.txt", "param_VCM.dat"):
        lines.append("! {} SHA-256: {}".format(name, digest(SOURCE/name)))
    lines.extend([
        "module chempeslib_uracil_vcm_parameters",
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    integer, parameter, public  :: uracil_atom_count                 = 12",
        "    integer, parameter, public  :: uracil_mode_count                 = 36",
        "    integer, parameter, public  :: uracil_state_count                = 4",
        "    real(wp), parameter, public :: published_electronvolt_to_hartree = 0.03674931_wp",
        "    public :: coordinate_mass_au, coupling_electronvolt, frequency_hartree",
        "    public :: linear_electronvolt, morse_center, morse_depth_electronvolt",
        "    public :: morse_exponent, morse_offset_electronvolt, normal_mode_transformation",
        "    public :: quadratic_electronvolt, quartic_electronvolt, reference_cartesian_bohr",
        "    public :: state_energy_electronvolt",
    ])
    arrays = (
        ("reference_cartesian_bohr", (MODE_COUNT,), reference),
        ("coordinate_mass_au", (MODE_COUNT,), masses),
        ("normal_mode_transformation", (MODE_COUNT, MODE_COUNT), read_transformation()),
        ("frequency_hartree", (MODE_COUNT,), model["frequency"]),
        ("state_energy_electronvolt", (STATE_COUNT,), model["energy"]),
        ("linear_electronvolt", (STATE_COUNT, MODE_COUNT), flatten_2d(model["linear"])),
        ("quartic_electronvolt", (STATE_COUNT, MODE_COUNT), flatten_2d(model["quartic"])),
        ("quadratic_electronvolt", (STATE_COUNT, MODE_COUNT), flatten_2d(model["quadratic"])),
        ("coupling_electronvolt", (STATE_COUNT, STATE_COUNT, MODE_COUNT), flatten_3d(model["coupling"])),
        ("morse_depth_electronvolt", (STATE_COUNT, MODE_COUNT), flatten_2d(model["morse_depth"])),
        ("morse_exponent", (STATE_COUNT, MODE_COUNT), flatten_2d(model["morse_exponent"])),
        ("morse_center", (STATE_COUNT, MODE_COUNT), flatten_2d(model["morse_center"])),
        ("morse_offset_electronvolt", (STATE_COUNT, MODE_COUNT), flatten_2d(model["morse_offset"])),
    )
    for name, shape, values in arrays:
        lines.extend(render_array(name, shape, values))
    lines.extend(["end module chempeslib_uracil_vcm_parameters", ""])
    return "\n".join(lines)


def main() -> int:
    """Write or verify the generated immutable parameter module."""

    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    content = generated_source()
    if arguments.check:
        if not OUTPUT.is_file() or OUTPUT.read_text() != content:
            print("outdated: {}".format(OUTPUT.relative_to(ROOT)))
            return 1
    else:
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        OUTPUT.write_text(content)
        print(OUTPUT.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
