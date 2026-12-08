"""Geometry ordering helpers for the CH5O system."""

from chempeslib.core.python.geometry import (
    reorder_geometry,
    reverse_order,
    reverse_order_dpem,
)


ATOM_SYMBOLS = ("H", "H", "H", "H", "H", "C", "O")
SURFACES = ("CH5O_CC_PIPNN_2020",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("CH5O potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "CH5O_CC_PIPNN_2020: global CC PIP-NN surface for H + CH3OH "
        "abstraction. D. Lu, J. Behler, and J. Li, J. Phys. Chem. A 124, "
        "5737-5745 (2020), doi:10.1021/acs.jpca.0c04182."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into the released atom order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "CH5O")
