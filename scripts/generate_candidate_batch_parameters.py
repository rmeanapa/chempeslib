#!/usr/bin/env python3
"""Generate immutable N2O singlet RKHS and He--CO2 PIP parameters."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import re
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


def fortran_literal(value: str) -> str:
    """Render one released C++ binary64 literal at working precision."""

    normalized = value.strip().lower().replace("d", "e")
    if "." not in normalized and "e" not in normalized:
        normalized += ".0"
    return normalized+"_wp"


def cpp_scalar(source: str, name: str) -> str:
    """Extract one named const-double initializer from released C++."""

    match = re.search(
        r"const\s+double\s+"+re.escape(name)+r"\s*=\s*([^;]+);",
        source,
    )
    if match is None:
        raise ValueError("missing C++ scalar {}".format(name))
    return match.group(1).strip()


def cpp_array(source: str, name: str) -> list[str]:
    """Extract one const-double array from released C++."""

    match = re.search(
        r"const\s+double\s+"+re.escape(name)+r"\s*\[[^]]+\]\s*=\s*\{(.*?)\};",
        source,
        flags=re.DOTALL,
    )
    if match is None:
        raise ValueError("missing C++ array {}".format(name))
    return re.findall(
        r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][+-]?\d+)?",
        match.group(1),
    )


def real_array(name: str, values: list[str]) -> list[str]:
    """Render one immutable real vector with short continuation lines."""

    converted = [fortran_literal(value) for value in values]
    lines = [
        "    real(wp), parameter :: {}({}) = [ &".format(name, len(values))
    ]
    for index in range(0, len(converted), 3):
        suffix = ", &" if index+3 < len(converted) else " &"
        lines.append("        "+", ".join(converted[index:index+3])+suffix)
    lines.append("        ]")
    return lines


def lookup_accessor(values: list[str]) -> list[str]:
    """Render chunked RKHS lookup sums and a pure column accessor."""

    chunks = [values[index:index+600] for index in range(0, len(values), 600)]
    names = ["lookup_c{:04d}".format(index+1) for index in range(len(chunks))]
    lines = []
    for name, chunk in zip(names, chunks):
        converted = [fortran_literal(value) for value in chunk]
        lines.append("    real(wp), parameter, private :: {}({}) = [ &".format(name, len(chunk)))
        for index in range(0, len(converted), 3):
            suffix = ", &" if index+3 < len(converted) else " &"
            lines.append("        "+", ".join(converted[index:index+3])+suffix)
        lines.append("        ]")
    lines.extend((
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
    ))
    for index, name in enumerate(names, start=1):
        lines.append("            case( {} ); value = {}(local_index)".format(index, name))
    lines.extend((
        "            case default; value = 0.0_wp",
        "        end select",
        "    end function lookup_value",
    ))
    return lines


def read_fast_rkhs(path: Path):
    """Read three tensor grids and serialized fast sums from a release kernel."""

    data = path.read_bytes()
    offset = 0

    def integer():
        nonlocal offset
        value = struct.unpack_from("<i", data, offset)[0]
        offset += 4
        return value

    def reals(count):
        nonlocal offset
        values = struct.unpack_from("<{}d".format(count), data, offset)
        offset += 8*count
        return values

    dimensions = integer()
    point_count = integer()
    if dimensions != 3 or integer() == 0:
        raise ValueError("unexpected RKHS dimensions")
    kernel_types = tuple(integer() for _ in range(dimensions))
    if kernel_types != (16, 2, 2) or integer() == 0:
        raise ValueError("unexpected N2O singlet RKHS kernels")
    grids = []
    for _ in range(dimensions):
        if integer() == 0:
            raise ValueError("missing RKHS tensor grid")
        grids.append(reals(integer()))
    if point_count != len(grids[0])*len(grids[1])*len(grids[2]):
        raise ValueError("RKHS point count does not match tensor grids")
    if integer():
        reals(point_count)
    if integer():
        offset += 4*point_count
    if integer():
        reals(point_count)
    if integer():
        raise ValueError("unexpected dense inverse RKHS matrix")
    if integer() == 0:
        raise ValueError("missing fast RKHS lookup sums")
    lookup_count = 96*(len(grids[0])+1)*(len(grids[1])+1)*(len(grids[2])+1)
    lookup_sums = reals(lookup_count)
    if offset != len(data):
        raise ValueError("unexpected trailing RKHS binary data")
    return tuple(grids), lookup_sums


def n2o_module() -> str:
    """Render the N2O singlet grids and exact release fast-lookup table."""

    root = PROVENANCE / "N2O_1Ap_RKHS_2020"
    kernel = root / "pes1.kernel"
    grids, lookup_sums = read_fast_rkhs(kernel)
    lines = [
        "!> @brief Store the immutable fast RKHS parameters for singlet N2O.",
        "!",
        "! Generated from the released MMunibas/N2O-PESs/1AP/pes1.kernel.",
        "! pes1.kernel SHA-256: {}".format(digest(kernel)),
        "module chempeslib_n2o_1ap_rkhs_2020_parameters",
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: angular_grid, first_radial_grid, lookup_column, second_radial_grid",
    ]
    for name, values in zip(
        ("angular_grid", "first_radial_grid", "second_radial_grid"), grids
    ):
        lines.extend(real_array(name, [format(value, ".17e") for value in values]))
    lines.extend(lookup_accessor([format(value, ".17e") for value in lookup_sums]))
    lines.append("end module chempeslib_n2o_1ap_rkhs_2020_parameters")
    return "\n".join(lines)+"\n"


def cpp_basis_assignments(path: Path, variable_count: int) -> list[str]:
    """Translate the released generated PIP assignments to Fortran."""

    assignments = []
    for index_text, expression in re.findall(
        r"p\[(\d+)\]\s*=\s*(.*?);", path.read_text(), flags=re.DOTALL
    ):
        normalized = re.sub(r"\s+", " ", expression.strip())
        for variable_index in reversed(range(variable_count)):
            normalized = normalized.replace(
                "x[{}]".format(variable_index),
                "variables({})".format(variable_index+1),
            )
        terms = normalized.split(" + ")
        prefix = "        basis({}) = ".format(int(index_text)+1)
        if len(prefix)+len(normalized) <= 120:
            assignments.append(prefix+normalized)
            continue
        assignments.append(prefix+terms[0]+" + &")
        for term_index, term in enumerate(terms[1:]):
            suffix = " + &" if term_index+1 < len(terms[1:]) else ""
            assignments.append("            & "+term+suffix)
    if not assignments:
        raise ValueError("no PIP assignments found in {}".format(path))
    return assignments


def heco2_module() -> str:
    """Render the released He--CO2 one- and two-body polynomial model."""

    root = PROVENANCE / "HeCO2_MB_PIP_2026"
    one_header = root / "x1b.h"
    two_header = root / "x2b.h"
    one_basis = root / "poly-1b.cpp"
    two_basis = root / "poly-2b.cpp"
    one_source = one_header.read_text()
    two_source = two_header.read_text()
    one_coefficients = cpp_array(one_source, "poly")
    two_coefficients = cpp_array(two_source, "poly")
    if len(one_coefficients) != 49 or len(two_coefficients) != 222:
        raise ValueError("released He--CO2 PIP coefficient counts changed")
    scalar_specs = (
        ("one_body_k_oo", one_source, "m_k_OO_intra"),
        ("one_body_k_co", one_source, "m_k_CO_intra"),
        ("one_body_d0_co", one_source, "d0_intra_CO"),
        ("one_body_d0_oo", one_source, "d0_intra_OO"),
        ("two_body_k_oo", two_source, "m_k_OO_intra"),
        ("two_body_k_co", two_source, "m_k_CO_intra"),
        ("two_body_k_hec", two_source, "m_k_RC_inter"),
        ("two_body_k_heo", two_source, "m_k_RO_inter"),
        ("two_body_d0_co", two_source, "d0_intra_CO"),
        ("two_body_d0_oo", two_source, "d0_intra_OO"),
        ("two_body_d0_heo", two_source, "d0_inter_RO"),
        ("two_body_d0_hec", two_source, "d0_inter_RC"),
    )
    lines = [
        "!> @brief Store the immutable released one- and two-body PIP model for He--CO2.",
        "!",
        "! Generated from the released supporting data associated with Zenodo record 22911016.",
    ]
    for path in (one_header, two_header, one_basis, two_basis):
        lines.append("! {} SHA-256: {}".format(path.name, digest(path)))
    lines.extend((
        "module chempeslib_heco2_mb_pip_2026_parameters",
        "    use chempeslib_kinds, only: wp",
        "    implicit none",
        "    private",
        "    public :: evaluate_one_body_basis, evaluate_two_body_basis",
        "    public :: one_body_coefficients, one_body_d0_co, one_body_d0_oo, one_body_k_co, one_body_k_oo",
        "    public :: two_body_coefficients, two_body_d0_co, two_body_d0_hec, two_body_d0_heo, two_body_d0_oo",
        "    public :: two_body_k_co, two_body_k_hec, two_body_k_heo, two_body_k_oo",
    ))
    for output_name, source, input_name in scalar_specs:
        lines.append(
            "    real(wp), parameter :: {} = {}".format(
                output_name, fortran_literal(cpp_scalar(source, input_name))
            )
        )
    lines.extend(real_array("one_body_coefficients", one_coefficients))
    lines.extend(real_array("two_body_coefficients", two_coefficients))
    lines.extend(("", "    contains", ""))
    lines.extend((
        "    !> @brief Evaluate the released 49-term CO2 monomer invariant basis.",
        "    pure subroutine evaluate_one_body_basis( variables, basis )",
        "        real(wp), intent(in)  :: variables(3)",
        "        real(wp), intent(out) :: basis(49)",
    ))
    lines.extend(cpp_basis_assignments(one_basis, 3))
    lines.extend(("    end subroutine evaluate_one_body_basis", ""))
    lines.extend((
        "    !> @brief Evaluate the released 222-term He--CO2 dimer invariant basis.",
        "    pure subroutine evaluate_two_body_basis( variables, basis )",
        "        real(wp), intent(in)  :: variables(6)",
        "        real(wp), intent(out) :: basis(222)",
    ))
    lines.extend(cpp_basis_assignments(two_basis, 6))
    lines.extend((
        "    end subroutine evaluate_two_body_basis",
        "end module chempeslib_heco2_mb_pip_2026_parameters",
    ))
    return "\n".join(lines)+"\n"


def generated_files() -> dict[Path, str]:
    """Return every deterministic generated output for this batch."""

    return {
        ROOT / "chempeslib/N2O/chempeslib_n2o_1ap_rkhs_2020_parameters.f90": format_generated_source(
            n2o_module()
        ),
        ROOT / "chempeslib/HeCO2/chempeslib_heco2_mb_pip_2026_parameters.f90": format_generated_source(
            heco2_module()
        ),
    }


def main() -> int:
    """Write generated modules or verify that committed outputs are current."""

    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    stale = []
    for path, content in generated_files().items():
        if arguments.check:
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
