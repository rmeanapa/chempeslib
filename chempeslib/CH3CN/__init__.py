"""Geometry ordering helpers for the CH3CN system."""

from chempeslib.core.python.geometry import (
    reorder_geometry,
    reverse_order,
    reverse_order_dpem,
)


ATOM_SYMBOLS = ("H", "H", "H", "C", "C", "N")
SURFACES = ("CH3CN_CC_PIPNN_2025",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("CH3CN potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "CH3CN_CC_PIPNN_2025: full-dimensional CC PIP-NN surface for "
        "CH3NC to CH3CN isomerization. J. Li, J. Li, and J. Li, "
        "J. Chem. Phys. 162 (2025), doi:10.1063/5.0245188."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into the released atom order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "CH3CN")
