#!/usr/bin/env python3
"""Generate the immutable 20-water clathrate cage from QuantumModelLib."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "tests/data/external_parameters/H2_H2O20/H2_H2On_m.f90"
OUTPUT = ROOT / "chempeslib/H2_H2O20/chempeslib_h2_h2o20_parameters.f90"


def generated_source() -> str:
    """Return the immutable fixed-cage parameter module."""

    assignment = re.compile(
        r"smallc\(\s*([1-3])\s*,\s*([0-9]+)\s*\)\s*=\s*"
        r"([-+0-9.]+)_Rkind",
        re.IGNORECASE,
    )
    coordinates = [[None for _ in range(60)] for _ in range(3)]
    for coordinate, atom, value in assignment.findall(SOURCE.read_text()):
        coordinates[int(coordinate)-1][int(atom)-1] = float(value)
    if any(value is None for row in coordinates for value in row):
        raise ValueError("the QML release does not define all 180 cage coordinates")
    values = [coordinates[coordinate][atom] for atom in range(60) for coordinate in range(3)]
    digest = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    lines = [
        "!> @brief Store the immutable SPC/E 20-water clathrate cage.",
        "! Generated from QuantumModelLib revision 64d14d724dc5c5fc6350c837d93c3b2c35bca4ee.",
        "! H2_H2On_m.f90 SHA-256: {}".format(digest),
        "module chempeslib_h2_h2o20_parameters",
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: cage_coordinates_bohr",
        "    real(wp), parameter :: cage_coordinates_bohr(3,60) = reshape([ &",
    ]
    for start in range(0, len(values), 3):
        record = ", ".join("{:.8e}_wp".format(value) for value in values[start:start+3])
        lines.append("        & "+record+(", &" if start+3 < len(values) else " &"))
    lines.extend([
        "        ], [3, 60])",
        "end module chempeslib_h2_h2o20_parameters",
        "",
    ])
    return "\n".join(lines)


def main() -> int:
    """Write or verify the generated fixed-cage module."""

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
