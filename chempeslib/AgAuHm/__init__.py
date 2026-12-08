"""Geometry ordering helpers for the AgAuHm system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("H", "Ag", "Au")
SURFACES = ("AgAuHm_NN_2024",)


def intro():
    """Print the available AgAuHm potential energy surfaces."""

    print("AgAuHm potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the scientific scope of the AgAuH- neural-network surface."""

    print(
        "AgAuHm_NN_2024: three-distance neural-network surface for AgAuH- "
        "from the 2024 Chen model release; energy and numerical gradient."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into H, Ag, Au order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "AgAuHm")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
