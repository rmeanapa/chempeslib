"""Geometry ordering helpers for the H4SiCl system."""

from chempeslib.core.python.geometry import (
    reorder_geometry,
    reverse_order,
    reverse_order_dpem,
)


ATOM_SYMBOLS = ("H", "H", "H", "H", "Si", "Cl")
SURFACES = ("H4SiCl_CC_PIPNN_2022",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("H4SiCl potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "H4SiCl_CC_PIPNN_2022: full-dimensional CC PIP-NN surface for "
        "Cl + SiH4 abstraction. X. Xu and J. Li, J. Phys. Chem. A 126, "
        "6456-6466 (2022), doi:10.1021/acs.jpca.2c05417."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into the released atom order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown H4SiCl surface: {}".format(surface))
    return reorder_geometry(geometry, ATOM_SYMBOLS, "H4SiCl")
