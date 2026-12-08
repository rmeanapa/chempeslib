"""Geometry ordering helpers for the NaH2p system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("H", "H", "Na")
SURFACES = ("NaH2p_3D_RKHS_2008",)


def intro():
    """Print the available NaH2p potential energy surfaces."""

    print("NaH2p potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the scientific scope of the Na+--H2 surface."""

    print(
        "NaH2p_3D_RKHS_2008: full three-dimensional Na+--H2 RKHS "
        "surface of Poad et al., J. Chem. Phys. 129, 184306 (2008); "
        "energy and numerical gradient."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into H, H, Na order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "NaH2p")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
