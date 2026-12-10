"""Geometry ordering helpers for the HN2 system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ('H', 'N', 'N')
SURFACES = ("HN2_KSW_1991",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("HN2 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("HN2_KSW_1991 — Diazenyl decay to H + N₂ on the Koizumi–Schatz–Walch potential.")


def check(system, surface, geometry):
    """Validate and reorder one geometry into the system's canonical order."""

    if system != "HN2" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    return reorder_geometry(geometry, ATOM_SYMBOLS, system)
