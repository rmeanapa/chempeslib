"""Geometry ordering for the neutral hydrogen sulfide spectroscopic potential."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("S", "H", "H")
SURFACES = ("H2S_AYT2_2016",)


def intro():
    """Print the available H2S potential energy surfaces."""

    print("H2S potential energy surfaces: H2S_AYT2_2016")


def intro_detail():
    """Print the scientific scope of the H2S surface."""

    print("H2S_AYT2_2016: neutral H2S spectroscopic PES-Y0125 used for the AYT2 line list")


def check(system, surface, geometry):
    """Validate and reorder a geometry into S-H-H order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown H2S surface: {}".format(surface))
    return reorder_geometry(geometry, ATOM_SYMBOLS, "H2S")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
