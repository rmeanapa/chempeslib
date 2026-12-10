"""Geometry ordering helpers for the H2Ni system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ('H', 'H')
SURFACES = ("H2Ni_LD_LEPS_1986",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("H2Ni potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("H2Ni_LD_LEPS_1986 — H2 dissociation on rigid Ni(100), with analytic gradients for both hydrogen atoms.")


def check(system, surface, geometry):
    """Validate and reorder one geometry into the system's canonical order."""

    if system != "H2Ni" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    return reorder_geometry(geometry, ATOM_SYMBOLS, system)
