"""Geometry ordering for the refined OY2T ground-state silane spectroscopic potential."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ('Si', 'H', 'H', 'H', 'H')
SURFACES = ("SiH4_OY2T_2017",)


def intro():
    """Print the available SiH4 surface."""

    print("SiH4 potential energy surfaces: SiH4_OY2T_2017")


def intro_detail():
    """Describe the fitted SiH4 potential."""

    print("SiH4_OY2T_2017: refined OY2T ground-state silane spectroscopic potential")


def check(system, surface, geometry):
    """Validate the geometry and place the atoms in Si-H-H-H-H order."""

    if surface not in SURFACES:
        raise ValueError("unknown SiH4 surface: {}".format(surface))
    return reorder_geometry(geometry, ATOM_SYMBOLS, "SiH4")


__all__ = ["ATOM_SYMBOLS", "SURFACES", "check", "intro", "intro_detail", "reverse_order", "reverse_order_dpem"]
