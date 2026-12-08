#!/usr/bin/env python3
"""Generate immutable parameters for the NaH2p, AgAuHm, N2O, and CS2 batch."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import re
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.format_fortran import format_source_text

PROVENANCE = ROOT / "tests" / "data" / "external_parameters"


def format_generated_source(source: str) -> str:
    """Apply the shared formatter until generated text is reproducible."""

    for _ in range(4):
        formatted = format_source_text(source)
        if formatted == source:
            return formatted
        source = formatted
    raise RuntimeError("generated Fortran formatting did not converge")


def digest(path: Path) -> str:
    """Return the SHA-256 digest of one authoritative release file."""

    return hashlib.sha256(path.read_bytes()).hexdigest()


def literal(value: str) -> str:
    """Return a released decimal token as a working-precision literal."""

    normalized = value.strip().lower().replace("d", "e")
    if "." not in normalized and "e" not in normalized:
        normalized += ".0"
    return normalized+"_wp"


def real_array(name: str, values: list[str], private: bool = False) -> list[str]:
    """Render one real parameter vector with compiler-safe continuation lines."""

    attribute = ", private" if private else ""
    lines = [
        "    real(wp), parameter{} :: {}({}) = [ &".format(
            attribute, name, len(values)
        )
    ]
    converted = [literal(value) for value in values]
    for index in range(0, len(converted), 3):
        suffix = ", &" if index+3 < len(converted) else " &"
        lines.append("        "+", ".join(converted[index:index+3])+suffix)
    lines.append("        ]")
    return lines


def chunked_real_array(name: str, values: list[str]) -> list[str]:
    """Render a large vector through private chunks below continuation limits."""

    chunks = [values[index:index+600] for index in range(0, len(values), 600)]
    chunk_names = ["{}_chunk_{:02d}".format(name, index+1) for index in range(len(chunks))]
    lines: list[str] = []
    for chunk_name, chunk in zip(chunk_names, chunks):
        lines.extend(real_array(chunk_name, chunk, private=True))
    lines.append("    real(wp), parameter :: {}({}) = [ &".format(name, len(values)))
    for index in range(0, len(chunk_names), 3):
        suffix = ", &" if index+3 < len(chunk_names) else " &"
        lines.append("        "+", ".join(chunk_names[index:index+3])+suffix)
    lines.append("        ]")
    return lines


def integer_matrix(name: str, rows: list[list[int]]) -> list[str]:
    """Render an integer matrix in Fortran column-major row order."""

    row_count = len(rows)
    column_count = len(rows[0])
    values = [str(rows[row][column]) for column in range(column_count) for row in range(row_count)]
    lines = [
        "    integer, parameter :: {}({},{}) = reshape([ &".format(
            name, row_count, column_count
        )
    ]
    for index in range(0, len(values), 12):
        suffix = ", &" if index+12 < len(values) else " &"
        lines.append("        "+", ".join(values[index:index+12])+suffix)
    lines.append("        ], [{},{}])".format(row_count, column_count))
    return lines


def released_data_block(source: str, name: str) -> list[str]:
    """Extract a fixed-form DATA vector from the released NaH2p source."""

    match = re.search(
        r"\bDATA\s+"+re.escape(name)+r"\s*/(.*?)/",
        source,
        flags=re.IGNORECASE | re.DOTALL,
    )
    if match is None:
        raise ValueError("missing DATA {} block".format(name))
    values = re.findall(
        r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[dDeE][+-]?\d+)?",
        match.group(1),
    )
    return values


def nah2p_module() -> str:
    """Render the Na+--H2 RKHS grids, coefficients, and H2 spline table."""

    root = PROVENANCE / "NaH2p"
    source_path = root / "Naplus_H2_3D_PES.f"
    data_path = root / "data3D.tab"
    coefficient_path = root / "coef3D.tab"
    rows = [line.split() for line in data_path.read_text().splitlines() if line.split()]
    if len(rows) != 1847 or any(len(row) != 6 for row in rows):
        raise ValueError("NaH2p data3D.tab must contain 1847 six-column rows")
    coefficients = coefficient_path.read_text().split()
    if len(coefficients) != len(rows):
        raise ValueError("NaH2p coefficient and grid counts differ")
    for row in rows:
        for value in row:
            float(value.replace("D", "e").replace("d", "e"))
    for value in coefficients:
        float(value.replace("D", "e").replace("d", "e"))
    released_source = source_path.read_text(errors="replace")
    spline_coordinates = released_data_block(released_source, "Rp")
    spline_values = released_data_block(released_source, "XX")
    if len(spline_coordinates) != 42 or len(spline_values) != 42:
        raise ValueError("NaH2p H2 spline must contain 42 points")
    lines = [
        "!> @brief Store immutable released parameters for the Na+--H2 3D RKHS surface.",
        "!",
        "! Generated from the released grid, coefficient, and source files.",
        "! Naplus_H2_3D_PES.f SHA-256: {}".format(digest(source_path)),
        "! data3D.tab SHA-256: {}".format(digest(data_path)),
        "! coef3D.tab SHA-256: {}".format(digest(coefficient_path)),
        "module chempeslib_nah2p_3d_2008_parameters",
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: angular_grid_degrees, coefficients, diatomic_grid_bohr, h2_spline_coordinates_angstrom, &",
        "        & h2_spline_values_inverse_cm, jacobi_grid_bohr",
    ]
    lines.extend(chunked_real_array("jacobi_grid_bohr", [row[0] for row in rows]))
    lines.extend(chunked_real_array("diatomic_grid_bohr", [row[1] for row in rows]))
    lines.extend(chunked_real_array("angular_grid_degrees", [row[2] for row in rows]))
    lines.extend(chunked_real_array("coefficients", coefficients))
    lines.extend(real_array("h2_spline_coordinates_angstrom", spline_coordinates))
    lines.extend(real_array("h2_spline_values_inverse_cm", spline_values))
    lines.append("end module chempeslib_nah2p_3d_2008_parameters")
    return "\n".join(lines)+"\n"


def agauhm_module() -> str:
    """Render the released AgAuH- min--max neural-network parameters."""

    root = PROVENANCE / "AgAuHm"
    parameter_path = root / "nnfit_f12a_01.txt"
    source_path = root / "pes_AgAuH_anion.f90"
    values: list[str] = []
    for token in parameter_path.read_text().split():
        try:
            float(token.replace("D", "e").replace("d", "e"))
        except ValueError:
            break
        values.append(token)
    counts = [3*30, 30, 30*30, 30, 30, 1, 2*3, 2]
    if len(values) != sum(counts):
        raise ValueError("AgAuHm leading parameter stream has an unexpected size")
    arrays = []
    offset = 0
    for count in counts:
        arrays.append(values[offset:offset+count])
        offset += count
    lines = [
        "!> @brief Store immutable released neural-network parameters for AgAuH-.",
        "!",
        "! Generated from the released neural-network and source files.",
        "! pes_AgAuH_anion.f90 SHA-256: {}".format(digest(source_path)),
        "! nnfit_f12a_01.txt SHA-256: {}".format(digest(parameter_path)),
        "module chempeslib_agauhm_nn_parameters",
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: hidden_1_biases, hidden_2_biases, hidden_hidden_weights, hidden_output_weights, &",
        "        & input_hidden_weights, input_ranges, output_bias, output_range",
    ]
    declarations = (
        ("input_hidden_weights", "3,30", arrays[0]),
        ("hidden_1_biases", "30", arrays[1]),
        ("hidden_hidden_weights", "30,30", arrays[2]),
        ("hidden_2_biases", "30", arrays[3]),
        ("hidden_output_weights", "30", arrays[4]),
        ("input_ranges", "2,3", arrays[6]),
        ("output_range", "2", arrays[7]),
    )
    for name, shape, data in declarations:
        if "," in shape:
            flat_name = name+"_flat"
            lines.extend(chunked_real_array(flat_name, data))
            lines.append("    real(wp), parameter :: {}({}) = reshape({}, [{}])".format(name, shape, flat_name, shape))
        else:
            lines.extend(real_array(name, data))
    lines.append("    real(wp), parameter :: output_bias = {}".format(literal(arrays[5][0])))
    lines.append("end module chempeslib_agauhm_nn_parameters")
    return "\n".join(lines)+"\n"


def ames_module(system: str, coefficient_filename: str, source_filename: str) -> str:
    """Render one Ames polynomial/damping parameter module."""

    root = PROVENANCE / (system+"_Ames1")
    coefficient_path = root / coefficient_filename
    source_path = root / source_filename
    lines_in = coefficient_path.read_text().splitlines()
    if len(lines_in) < 10:
        raise ValueError("{} Ames coefficient file is incomplete".format(system))
    minimum = lines_in[1].split("!", 1)[0].split()[0]
    references = lines_in[3].split("!", 1)[0].split()
    dissociation = lines_in[5].split("!", 1)[0].split()
    damping = lines_in[7].split("!", 1)[0].split()
    count = int(lines_in[8].split()[0])
    records = [line.split() for line in lines_in[9:] if line.split()]
    if len(references) != 4 or len(dissociation) != 6 or len(damping) != 6:
        raise ValueError("{} Ames header has unexpected dimensions".format(system))
    if len(records) != count or any(len(record) != 4 for record in records):
        raise ValueError("{} Ames coefficient count is inconsistent".format(system))
    exponents = [[int(value) for value in record[:3]] for record in records]
    coefficients = [record[3] for record in records]
    module_stem = system.lower()
    output = [
        "!> @brief Store immutable released parameters for the {} Ames-1 surface.".format(system),
        "!",
        "! Generated from the released coefficient and source files.",
        "! {} SHA-256: {}".format(source_filename, digest(source_path)),
        "! {} SHA-256: {}".format(coefficient_filename, digest(coefficient_path)),
        "module chempeslib_{}_ames1_parameters".format(module_stem),
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: alpha, coefficients, damping_parameters, dissociation_parameters, exponents, minimum_hartree, &",
        "        & reference_lengths_angstrom",
        "    real(wp), parameter :: minimum_hartree = {}".format(literal(minimum)),
        "    real(wp), parameter :: reference_lengths_angstrom(2) = [{}, {}]".format(
            literal(references[0]), literal(references[1])
        ),
        "    real(wp), parameter :: alpha(2) = [{}, {}]".format(
            literal(references[2]), literal(references[3])
        ),
    ]
    output.extend(real_array("dissociation_parameters", dissociation))
    output.extend(real_array("damping_parameters", damping))
    output.extend(integer_matrix("exponents", exponents))
    output.extend(real_array("coefficients", coefficients))
    output.append("end module chempeslib_{}_ames1_parameters".format(module_stem))
    return "\n".join(output)+"\n"


def generated_files() -> dict[Path, str]:
    """Return every generated output and its deterministic content."""

    documents = {
        ROOT / "chempeslib/NaH2p/chempeslib_nah2p_3d_2008_parameters.f90": nah2p_module(),
        ROOT / "chempeslib/AgAuHm/chempeslib_agauhm_nn_parameters.f90": agauhm_module(),
        ROOT / "chempeslib/N2O/chempeslib_n2o_ames1_parameters.f90": ames_module(
            "N2O", "n2opeslongrange.coeff.dat.Y02-A8.refit.grid3d-4", "n2opotlongrange.f90"
        ),
        ROOT / "chempeslib/CS2/chempeslib_cs2_ames1_parameters.f90": ames_module(
            "CS2", "cs2peslongrange.coeff.dat", "cs2potlongrange.f90"
        ),
        ROOT / "chempeslib/OCS/chempeslib_ocs_ames1_parameters.f90": ames_module(
            "OCS", "ocspeslongrange.coeff.dat", "ocspotlongrange.f90"
        ),
    }
    return {
        path: format_generated_source(content)
        for path, content in documents.items()
    }


def main() -> int:
    """Write generated modules or verify that committed outputs are current."""

    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    stale = []
    for path, content in generated_files().items():
        if args.check:
            if not path.exists() or path.read_text() != content:
                stale.append(path.relative_to(ROOT))
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content)
    if stale:
        for path in stale:
            print("stale generated file: {}".format(path))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
