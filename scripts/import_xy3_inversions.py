"""Prepare the MORBID basis and the ground-state ammonia and phosphine fits from TROVE releases."""
import re

from scripts.format_fortran import format_source_text
from scripts.import_exomol_inversions import polynomial_body
from scripts.import_reactive_pips import constant_array


def basis(source):
    """Generate the shared polynomial, retaining TROVE's coefficient-count truncation."""
    return format_source_text(
        "! Generated from the released TROVE pot_xy3.f90, function poten_xy3_morbid_10 (GPL-3.0).\n"
        "module chempeslib_xy3_morbid_basis\n    use chempeslib_kinds, only: wp\n"
        "    implicit none\n    private\n    public :: umbrella_polynomial\n\n    contains\n\n"
        "    !> @brief Contract the symmetry-adapted TROVE pyramidal inversion polynomial.\n"
        + polynomial_body(source, fixed_size=False) + "end module chempeslib_xy3_morbid_basis\n"
    )


def parameters(model, deck, roman=None):
    """Extract the active first coefficient column and CoYuTe's additive correction."""
    text = deck.read_text()

    def rows(field):
        block = re.search(rf"^{field}\s*$\n(.*?)^end\s*$", text, re.I | re.S | re.M)[1]
        return [line.split() for line in block.splitlines() if line.strip()]

    def literal(value):
        return value.lower().replace("d", "e") + "_wp"

    structure = rows("EQUILIBRIUM")
    re_angstrom = literal(structure[0][2])
    angle_deg = literal(structure[3][2])
    beta = literal(rows("SPECPARAM")[0][2])
    header, _, _, *entries = rows("POTEN")
    count = 109 if roman is None else 305
    if int(header[1]) != count or len(entries) != count:
        raise ValueError(f"Wrong parameter count for {model}")
    module = f"chempeslib_{model.lower()}_fit"
    code = (f"module {module}\n    use chempeslib_kinds, only: wp\n    implicit none\n    private\n"
            f"    real(wp), parameter, public :: re = {re_angstrom}, alpha = {angle_deg}, beta = {beta}\n")
    code += constant_array("coeff", [literal(row[2]) for row in entries[:304]], "real(wp)")
    if roman is not None:
        correction = ["0.0_wp"] * 304
        for i, value in re.findall(r"^force2\((\d+)\)=([-\d.]+)_ark\s*$", roman.read_text(), re.M | re.I):
            correction[int(i)-1] = literal(value)
        code += constant_array("correction", correction, "real(wp)")
        code += f"    real(wp), parameter, public :: weight = {literal(entries[-1][2])}\n"
    return format_source_text(code + f"end module {module}\n")
