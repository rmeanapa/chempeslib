"""Geometry ordering helpers for the CH2BrCl system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ('Br', 'C', 'Cl', 'H', 'H')
SURFACES = ("CH2BrCl_VT_2012", "CH2BrCl_VT_2012_DPEM")


def intro():
    """Print the surfaces currently registered for this system."""

    print("CH2BrCl potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("CH2BrCl_VT_2012 and its DPEM describe spin-coupled C–Br and C–Cl photodissociation.")


def check(system, surface, geometry):
    """Validate and reorder one geometry into the system's canonical order."""

    if system != "CH2BrCl" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    return reorder_geometry(geometry, ATOM_SYMBOLS, system)
