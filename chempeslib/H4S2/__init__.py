"""Geometry ordering helpers for the H4S2 system."""

from chempeslib.core.python.geometry import (
    reorder_geometry,
    reverse_order,
    reverse_order_dpem,
)


ATOM_SYMBOLS = ("H", "H", "H", "H", "S", "S")
SURFACES = ("H4S2_CC_PIPNN_2024",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("H4S2 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "H4S2_CC_PIPNN_2024: full-dimensional CC PIP-NN surface for H2S "
        "dimer hydrogen exchange. F. Deng, Y. Liu, J. Li, and J. Li, "
        "Mol. Phys. (2024), doi:10.1080/00268976.2024.2438329."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into the released atom order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "H4S2")
