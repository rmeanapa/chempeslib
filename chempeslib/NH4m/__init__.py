"""Geometry ordering helpers for the NH4- system."""

from chempeslib.core.python.geometry import (
    reorder_geometry,
    reverse_order,
    reverse_order_dpem,
)


ATOM_SYMBOLS = ("H", "H", "H", "H", "N")
SURFACES = ("NH4m_CC_PIPNN_2022",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("NH4- potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "NH4m_CC_PIPNN_2022: full-dimensional CC PIP-NN surface for "
        "H2 + NH2- reactive scattering. K. Song, H. Song, and J. Li, "
        "Phys. Chem. Chem. Phys. 24, 10160-10167 (2022), doi:10.1039/D2CP00870J."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into the released atom order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "NH4m")
