"""Geometry ordering helpers for the CH3 system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ('C', 'H', 'H', 'H')
SURFACES = ("CH3_MHG_2006",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("CH3 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("CH3_MHG_2006 — CH + H2 exchange through the methyl well, with numerical Cartesian gradients.")


def check(system, surface, geometry):
    """Validate and reorder one geometry into the system's canonical order."""

    if system != "CH3" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    return reorder_geometry(geometry, ATOM_SYMBOLS, system)
