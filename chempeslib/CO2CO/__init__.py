"""Geometry ordering for the full-dimensional CO2--CO potential."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("O", "O", "C", "O", "C")
SURFACES = ("CO2CO_FINN_2025",)


def intro():
    """Print the available CO2--CO potential energy surfaces."""

    print("CO2CO potential energy surfaces: CO2CO_FINN_2025 (energy/gradient)")


def intro_detail():
    """Print the scientific scope and required molecular atom order."""

    print(
        "CO2CO_FINN_2025: full-dimensional 9D fundamental-invariant neural-"
        "network potential for CO2 + CO. The molecular atom order is O, O, C "
        "for CO2 followed by O, C for CO. Y. Feng, Y. Jiang, Z. Jiang, and "
        "J. Chen, Chinese Journal of Chemical Physics 38, 875 (2025), "
        "doi:10.1063/1674-0068/cjcp2409121."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into the published O-O-C-O-C order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown CO2CO surface: {}".format(surface))
    return reorder_geometry(geometry, ATOM_SYMBOLS, "CO2CO")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
