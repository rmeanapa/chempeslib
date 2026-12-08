"""Geometry ordering helpers for the CS2 system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("C", "S", "S")
SURFACES = ("CS2_Ames1_2024",)


def intro():
    """Print the available CS2 potential energy surfaces."""

    print("CS2 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the scientific scope of the CS2 Ames-1 surface."""

    print(
        "CS2_Ames1_2024: exchange-symmetric Ames-1 ground-state "
        "spectroscopic surface; energy and numerical gradient."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into C, S, S order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "CS2")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
