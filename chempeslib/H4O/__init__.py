"""Geometry ordering helpers for the H4O system."""

from chempeslib.core.python.geometry import (
    reorder_geometry,
    reverse_order,
    reverse_order_dpem,
)


ATOM_SYMBOLS = ("H", "H", "H", "H", "O")
SURFACES = ("H4O_CC_MRCI_PIPNN_2022",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("H4O potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "H4O_CC_MRCI_PIPNN_2022: full-dimensional CC/MRCI PIP-NN surface "
        "for H2 + H2O hydrogen exchange. J. Li, Y. Liu, H. Guo, and J. Li, "
        "Phys. Chem. Chem. Phys. 24, 27548-27557 (2022), doi:10.1039/D2CP04521D."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into the released atom order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "H4O")
