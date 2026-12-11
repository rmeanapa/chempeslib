"""Build the ExoMol APTY and eXeL fit modules from their pinned TROVE inputs."""
import re

from scripts.format_fortran import format_source_text
from scripts.import_reactive_pips import constant_array


def polynomial_body(kernel, *, fixed_size):
    """Adapt the released MORBID polynomial once for standalone Fortran export."""
    section = re.search(r"^ *function poten_xy3_morbid_10\(.*?end function poten_xy3_morbid_10",
                        kernel.read_text(), re.I | re.M | re.S)[0].lower()
    section = section.replace("integer(ik)", "integer")
    section = section.replace(",s5,tau", ",s5").replace(",f7a,f8a,", ",f7a,")
    section = section.replace("poten_xy3_morbid_10", "umbrella_polynomial").replace("ark", "wp")
    if fixed_size:
        section = section.replace("force(:)", "force(304)")
    section = section.replace("function umbrella_polynomial(", "pure function umbrella_polynomial( ", 1)
    section = section.replace("coro,force) result", "coro,force ) result", 1)
    return "\n".join("    " + line.strip() for line in section.splitlines() if line.partition("!")[0].strip()) + "\n"


def generate(model, deck, kernel=None):
    """Read the active POTEN field, preserving TROVE's first value column for a list fit."""
    peroxide = model == "H2O2_APTY_2016"
    block = re.search(r"^POTEN\s*\n(.*?)^end\s*$", deck.read_text(), re.I | re.M | re.S)[1]
    rows = [line.split() for line in block.splitlines()[3:] if line.strip()]
    expected = 166 if peroxide else 307
    if len(rows) != expected or int(re.search(r"NPARAM\s+(\d+)", block, re.I)[1]) != expected:
        raise ValueError(f"Unexpected parameter count for {model}")
    module = f"chempeslib_{model.lower()}_fit"
    code = (f"! Generated from released model data for {model}.\nmodule {module}\n"
            "    use chempeslib_kinds, only: wp\n    implicit none\n    private\n")
    values = [row[8 if peroxide else 2].lower().replace("d", "e") + "_wp" for row in rows]
    code += constant_array("coeff", values, "real(wp)")
    if peroxide:
        indices = [int(v) for row in rows[4:] for v in row[1:7]]
        code += constant_array("indices", indices, "integer")
        code += "    integer, parameter, public :: powers(6,size(coeff)-4) = reshape(indices, [6,size(coeff)-4])\n"
    else:
        code += ("    public :: umbrella_polynomial\n\n    contains\n\n"
                 "    !> @brief Evaluate the TROVE MORBID symmetry polynomial for the hydronium fit.\n")
        code += polynomial_body(kernel, fixed_size=True)
    return format_source_text(code + f"end module {module}\n")
