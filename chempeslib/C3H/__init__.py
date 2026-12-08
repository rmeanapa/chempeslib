"""Geometry ordering helpers for the C3H system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("H", "C", "C", "C")
SURFACES = ("C3H_2Ap_CHIPR_2019",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("C3H potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "C3H_2Ap_CHIPR_2019: global ground-state doublet CHIPR surface of "
        "Rocha and Varandas; energies and numerical gradients are available."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry to H, C, C, C atom order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown C3H surface: {}".format(surface))
    return reorder_geometry(geometry, ATOM_SYMBOLS, "C3H")
