"""Geometry ordering helpers for the SiC2 system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("C", "C", "Si")
SURFACES = ("SiC2_1Ap_CHIPR_2022",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("SiC2 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "SiC2_1Ap_CHIPR_2022: global lowest-singlet CHIPR surface of "
        "Rocha, Linnartz, and Varandas; analytic energies and gradients are available."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry to C, C, Si atom order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown SiC2 surface: {}".format(surface))
    return reorder_geometry(geometry, ATOM_SYMBOLS, "SiC2")
