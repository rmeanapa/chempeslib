"""Geometry ordering for the Koput LiOH ground-state spectroscopic expansion."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ('Li', 'O', 'H')
SURFACES = ("LiOH_Koput_2013",)


def intro():
    """Print the available LiOH surface."""

    print("LiOH potential energy surfaces: LiOH_Koput_2013")


def intro_detail():
    """Describe the fitted LiOH potential."""

    print("LiOH_Koput_2013: Koput LiOH ground-state spectroscopic expansion")


def check(system, surface, geometry):
    """Validate the geometry and place the atoms in Li-O-H order."""

    if surface not in SURFACES:
        raise ValueError("unknown LiOH surface: {}".format(surface))
    return reorder_geometry(geometry, ATOM_SYMBOLS, "LiOH")


__all__ = ["ATOM_SYMBOLS", "SURFACES", "check", "intro", "intro_detail", "reverse_order", "reverse_order_dpem"]
