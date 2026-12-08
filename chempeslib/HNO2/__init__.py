"""Geometry ordering for the full-dimensional HONO surface."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("O", "N", "H", "O")
SURFACES = ("HNO2_Richter_2004",)


def intro():
    """Print the available HNO2 potential energy surfaces."""

    print("HNO2 potential energy surfaces: HNO2_Richter_2004")


def intro_detail():
    """Print the scientific scope of the Richter HONO surface."""

    print(
        "HNO2_Richter_2004: full-dimensional HONO polynomial of Richter et al., "
        "J. Chem. Phys. 120, 1306 (2004), doi:10.1063/1.1633267."
    )


def check(system, surface, geometry):
    """Validate and reorder a geometry into the O-N-H-O fit order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "HNO2")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
