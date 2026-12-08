"""Geometry ordering for the He–CO SAPT interaction potential."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("He", "C", "O")
SURFACES = ("HeCO_SAPT_1997",)


def intro():
    """Print the available HeCO potential energy surfaces."""

    print("HeCO potential energy surfaces: HeCO_SAPT_1997")


def intro_detail():
    """Print the scientific scope of the HeCO surface."""

    print("HeCO_SAPT_1997: three-dimensional SAPT interaction energy with a flexible CO bond")


def check(system, surface, geometry):
    """Validate and reorder a geometry into He-C-O order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown HeCO surface: {}".format(surface))
    return reorder_geometry(geometry, ATOM_SYMBOLS, "HeCO")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
