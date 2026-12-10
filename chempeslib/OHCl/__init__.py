"""Geometry ordering helpers for the OHCl system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ('O', 'H', 'Cl')
SURFACES = ("OHCl_RSW_4C_1999",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("OHCl potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("OHCl_RSW_4C_1999 — Triplet O + HCl abstraction on the RSW 4C fit, with analytic Cartesian gradients.")


def check(system, surface, geometry):
    """Validate and reorder one geometry into the system's canonical order."""

    if system != "OHCl" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    return reorder_geometry(geometry, ATOM_SYMBOLS, system)
