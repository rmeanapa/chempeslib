"""Active-H2 geometry ordering for the fixed 20-water clathrate surface."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("H", "H")
SURFACES = ("H2_H2O20_SPCE_2005",)


def intro():
    """Print the available fixed-cage H2 clathrate surfaces."""

    print("H2_H2O20 potential energy surfaces: H2_H2O20_SPCE_2005")


def intro_detail():
    """Print the scientific scope of the fixed-cage surface."""

    print(
        "H2_H2O20_SPCE_2005: two active H atoms in the fixed 20-water small "
        "sII clathrate cage of Alavi, Ripmeester, and Klug, J. Chem. Phys. "
        "123, 024507 (2005), doi:10.1063/1.1953577."
    )


def check(system, surface, geometry):
    """Validate and reorder the two active hydrogen atoms."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "H2_H2O20")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
