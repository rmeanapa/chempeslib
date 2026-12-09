"""Geometry ordering for the He–H₂O SAPT interaction potential."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("He", "O", "H", "H")
SURFACES = ("HeH2O_SAPT_2002",)


def intro():
    """Print the available HeH2O potential energy surfaces."""

    print("HeH2O potential energy surfaces: HeH2O_SAPT_2002")


def intro_detail():
    """Print the scientific scope of the HeH2O surface."""

    print("HeH2O_SAPT_2002: three-dimensional SAPT interaction energy for helium and rigid water")


def check(system, surface, geometry):
    """Validate and reorder a geometry into He-O-H-H order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown HeH2O surface: {}".format(surface))
    return reorder_geometry(geometry, ATOM_SYMBOLS, "HeH2O")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
