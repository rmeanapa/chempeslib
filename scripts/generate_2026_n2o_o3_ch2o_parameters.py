#!/usr/bin/env python3
"""Generate immutable parameters for the 2026 N2O, O3, and CH2O batch."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import struct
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
    """Return a decimal token as a working-precision literal."""

    normalized = value.strip().lower().replace("d", "e")
    if "." not in normalized and "e" not in normalized:
        normalized += ".0"
    return normalized+"_wp"


def real_array(name: str, values: list[str], private: bool = False) -> list[str]:
    """Render one compiler-safe real parameter vector."""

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
    """Render a large vector through private continuation-safe chunks."""

    chunks = [values[index:index+600] for index in range(0, len(values), 600)]
    names = ["{}_c{:04d}".format(name[:8], index+1) for index in range(len(chunks))]
    lines: list[str] = []
    for chunk_name, chunk in zip(names, chunks):
        lines.extend(real_array(chunk_name, chunk, private=True))
    lines.append("    real(wp), parameter :: {}({}) = [ &".format(name, len(values)))
    for index in range(0, len(names), 6):
        suffix = ", &" if index+6 < len(names) else " &"
        lines.append("        "+", ".join(names[index:index+6])+suffix)
    lines.append("        ]")
    return lines


def lookup_accessor(values: list[str]) -> list[str]:
    """Render O3 lookup chunks and a pure column accessor without a giant constructor."""

    chunks = [values[index:index+600] for index in range(0, len(values), 600)]
    names = ["lookup_c{:04d}".format(index+1) for index in range(len(chunks))]
    lines: list[str] = []
    for name, chunk in zip(names, chunks):
        lines.extend(real_array(name, chunk, private=True))
    lines.extend([
        "",
        "    contains",
        "",
        "    !> @brief Copy one precomputed fast-RKHS lookup column.",
        "    pure subroutine lookup_column( column, values_out )",
        "        integer, intent(in)   :: column",
        "        real(wp), intent(out) :: values_out(96)",
        "        integer              :: flat_index, row",
        "        do row=1, 96",
        "            flat_index = 96*(column-1)+row",
        "            values_out(row) = lookup_value(flat_index)",
        "        enddo",
        "    end subroutine lookup_column",
        "",
        "    !> @brief Return one scalar from the chunked immutable lookup table.",
        "    pure function lookup_value( flat_index ) result(value)",
        "        integer, intent(in) :: flat_index",
        "        real(wp)            :: value",
        "        integer             :: chunk_index, local_index",
        "        chunk_index = (flat_index-1)/600+1",
        "        local_index = modulo(flat_index-1, 600)+1",
        "        select case( chunk_index )",
    ])
    for index, name in enumerate(names, start=1):
        lines.append("            case( {} ); value = {}(local_index)".format(index, name))
    lines.extend([
        "            case default; value = 0.0_wp",
        "        end select",
        "    end function lookup_value",
    ])
    return lines


def integer_matrix(name: str, rows: list[list[int]]) -> list[str]:
    """Render an integer matrix from row-oriented input."""

    row_count = len(rows)
    values = [str(rows[row][column]) for column in range(3) for row in range(row_count)]
    lines = [
        "    integer, parameter :: {}({},3) = reshape([ &".format(name, row_count)
    ]
    for index in range(0, len(values), 12):
        suffix = ", &" if index+12 < len(values) else " &"
        lines.append("        "+", ".join(values[index:index+12])+suffix)
    lines.append("        ], [{},3])".format(row_count))
    return lines


def refined_n2o_module(surface: str, provenance_name: str, coefficient_name: str) -> str:
    """Render one immutable Ames refined-N2O parameter module."""

    root = PROVENANCE / provenance_name
    source_path = root / "n2opes2.f90"
    coefficient_path = root / coefficient_name
    lines_in = coefficient_path.read_text().splitlines()
    minimum = lines_in[1].split("!", 1)[0].split()[0]
    references = lines_in[3].split("!", 1)[0].split()
    dissociation = lines_in[5].split("!", 1)[0].split()
    damping = lines_in[7].split("!", 1)[0].split()
    count = int(lines_in[8].split()[0])
    records = [line.split() for line in lines_in[9:] if line.split()]
    if len(records) != count or any(len(record) != 4 for record in records):
        raise ValueError("{} coefficient count is inconsistent".format(surface))
    exponents = [[int(value) for value in record[:3]] for record in records]
    coefficients = [record[3] for record in records]
    module_stem = surface.lower()
    output = [
        "!> @brief Store immutable released parameters for the {} surface.".format(surface),
        "!",
        "! Generated from the released authoritative Ames evaluator and coefficient data.",
        "! n2opes2.f90 SHA-256: {}".format(digest(source_path)),
        "! {} SHA-256: {}".format(coefficient_name, digest(coefficient_path)),
        "module chempeslib_{}_parameters".format(module_stem),
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: alpha, coefficients, damping_parameters, dissociation_parameters, exponents, &",
        "        & minimum_hartree, reference_lengths_angstrom",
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
    output.extend(chunked_real_array("coefficients", coefficients))
    output.append("end module chempeslib_{}_parameters".format(module_stem))
    return "\n".join(output)+"\n"


def read_o3_kernel(path: Path) -> tuple[list[list[float]], list[float]]:
    """Read grids and coefficients from the released gfortran stream file."""

    data = path.read_bytes()
    offset = 0

    def integer() -> int:
        nonlocal offset
        value = struct.unpack_from("<i", data, offset)[0]
        offset += 4
        return value

    def reals(count: int) -> list[float]:
        nonlocal offset
        values = list(struct.unpack_from("<"+"d"*count, data, offset))
        offset += 8*count
        return values

    dimensions = integer()
    points = integer()
    if dimensions != 3 or points != 6300 or integer() == 0:
        raise ValueError("unexpected O3 kernel dimensions")
    kernel_types = [integer() for _ in range(dimensions)]
    if kernel_types != [16, 4, 0] or integer() == 0:
        raise ValueError("unexpected O3 kernel types")
    grids = []
    for _ in range(dimensions):
        if integer() == 0:
            raise ValueError("missing O3 coordinate grid")
        grids.append(reals(integer()))
    if integer() == 0:
        raise ValueError("missing O3 grid values")
    reals(points)
    if integer() == 0:
        raise ValueError("missing O3 presence mask")
    offset += 4*points
    if integer() == 0:
        raise ValueError("missing O3 RKHS coefficients")
    reals(points)
    if integer() != 0:
        raise ValueError("unexpected O3 inverse kernel matrix")
    if integer() == 0:
        raise ValueError("missing O3 fast lookup sums")
    lookup_count = 96*(len(grids[0])+1)*(len(grids[1])+1)*(len(grids[2])+1)
    lookup_sums = reals(lookup_count)
    if offset != len(data):
        raise ValueError("unexpected trailing O3 kernel data")
    return grids, lookup_sums


def o3_module() -> str:
    """Render the immutable high-energy O3 RKHS parameters."""

    root = PROVENANCE / "O3_1Ap_RKHS"
    kernel_path = root / "pes11.kernel"
    asymptotic_path = root / "asymp.dat"
    grids, lookup_sums = read_o3_kernel(kernel_path)
    records = [line.split() for line in asymptotic_path.read_text().splitlines() if line.split()]
    offset = 0
    sections: list[list[tuple[str, str]]] = []
    for _ in range(6):
        count = int(records[offset][0]); offset += 1
        section = []
        for _ in range(count):
            if len(records[offset]) < 2:
                raise ValueError("incomplete O3 asymptotic record")
            section.append((records[offset][0], records[offset][1])); offset += 1
        sections.append(section)
    if offset != len(records) or any(len(section) != 128 for section in sections):
        raise ValueError("unexpected O3 asymptotic table")
    asymptotic_grids = [value for section in sections[:3] for value, _ in section]
    asymptotic_coefficients = [value for section in sections[:3] for _, value in section]
    output = [
        "!> @brief Store immutable parameters for the high-energy O3 1A-prime RKHS surface.",
        "!",
        "! Generated from the released authoritative repository revision 550dc9a6b848c1d8818e69a7fa7a4c9e82510a22.",
        "! pes11.kernel SHA-256: {}".format(digest(kernel_path)),
        "! asymp.dat SHA-256: {}".format(digest(asymptotic_path)),
        "module chempeslib_o3_1ap_rkhs_parameters",
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: angular_grid, asymptotic_coefficients, asymptotic_grid, diatomic_grid, jacobi_grid, &",
        "        & lookup_column",
    ]
    for name, values in (
        ("angular_grid", grids[0]),
        ("jacobi_grid", grids[1]),
        ("diatomic_grid", grids[2]),
        ("asymptotic_grid_flat", asymptotic_grids),
        ("asymptotic_coefficients_flat", asymptotic_coefficients),
    ):
        rendered = [value if isinstance(value, str) else format(value, ".17e") for value in values]
        if len(rendered) > 600:
            output.extend(chunked_real_array(name, rendered))
        else:
            output.extend(real_array(name, rendered))
    output.extend([
        "    real(wp), parameter :: asymptotic_grid(128,3) = reshape(asymptotic_grid_flat, [128,3])",
        "    real(wp), parameter :: asymptotic_coefficients(128,3) = &",
        "        & reshape(asymptotic_coefficients_flat, [128,3])",
    ])
    output.extend(lookup_accessor([format(value, ".17e") for value in lookup_sums]))
    output.append("end module chempeslib_o3_1ap_rkhs_parameters")
    return "\n".join(output)+"\n"


def ch2o_module() -> str:
    """Render the rebuilt formaldehyde RKHS distances and coefficient vector."""

    root = PROVENANCE / "CH2O_RKHS"
    coefficient_path = root / "coeff.dat"
    training_path = root / "training.dat"
    fitting_path = root / "training.f90"
    evaluator_path = root / "rkhs_pes.f90"
    rows = [line.split() for line in coefficient_path.read_text().splitlines() if line.split()]
    if len(rows) != 3200 or any(len(row) != 7 for row in rows):
        raise ValueError("CH2O coeff.dat must contain 3200 seven-column rows")
    distances = [rows[row][column] for column in range(6) for row in range(3200)]
    coefficients = [row[6] for row in rows]
    output = [
        "!> @brief Store immutable rebuilt parameters for the CH2O energy-gradient RKHS surface.",
        "!",
        "! Generated from released model data and the authoritative fitting program.",
        "! Coefficients were rebuilt with the released weighted DGELSS fitting program.",
        "! training.dat SHA-256: {}".format(digest(training_path)),
        "! training.f90 SHA-256: {}".format(digest(fitting_path)),
        "! rkhs_pes.f90 SHA-256: {}".format(digest(evaluator_path)),
        "! coeff.dat SHA-256: {}".format(digest(coefficient_path)),
        "module chempeslib_ch2o_rkhs_parameters",
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: coefficients, training_distances",
    ]
    output.extend(chunked_real_array("training_distances_flat", distances))
    output.extend(chunked_real_array("coefficients", coefficients))
    output.append(
        "    real(wp), parameter :: training_distances(3200,6) = &\n"
        "        & reshape(training_distances_flat, [3200,6])"
    )
    output.append("end module chempeslib_ch2o_rkhs_parameters")
    return "\n".join(output)+"\n"


def generated_files() -> dict[Path, str]:
    """Return every deterministic generated output currently available."""

    return {
        ROOT/"chempeslib/N2O/chempeslib_n2o_ames_b1b_2025_parameters.f90": format_generated_source(
            refined_n2o_module(
                "N2O_Ames_B1b_2025", "N2O_Ames_B1b", "n2opes2.coeff.dat.B1b"
            )
        ),
        ROOT/"chempeslib/N2O/chempeslib_n2o_d2n_2026_parameters.f90": format_generated_source(
            refined_n2o_module(
                "N2O_D2n_2026", "N2O_D2n", "n2opes2.coeff.dat.D2n"
            )
        ),
        ROOT/"chempeslib/N2O/chempeslib_n2o_d2nb_2026_parameters.f90": format_generated_source(
            refined_n2o_module(
                "N2O_D2nB_2026", "N2O_D2nB", "n2opes2.coeff.dat.D2nB"
            )
        ),
        ROOT/"chempeslib/O3/chempeslib_o3_1ap_rkhs_parameters.f90": format_generated_source(
            o3_module()
        ),
        ROOT/"chempeslib/CH2O/chempeslib_ch2o_rkhs_parameters.f90": format_generated_source(
            ch2o_module()
        ),
    }


def main() -> int:
    """Write generated modules or verify committed outputs."""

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
