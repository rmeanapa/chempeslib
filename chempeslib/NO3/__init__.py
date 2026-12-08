"""Geometry ordering for the nitrate-radical diabatic surface."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("N", "O", "O", "O")
SURFACES = ("NO3_2Epp_Viel_2017_DPEM",)


def intro():
    """Print the available NO3 potential energy surfaces."""

    print("NO3 potential energy surfaces: NO3_2Epp_Viel_2017_DPEM")


def intro_detail():
    """Print the scientific scope of the two-state NO3 model."""

    print(
        "NO3_2Epp_Viel_2017_DPEM: full-dimensional two-state diabatic model "
        "for the 2E'' state of NO3; Eisfeld and Viel, J. Chem. Phys. 146, "
        "034303 (2017), doi:10.1063/1.4973983."
    )


def check(system, surface, geometry):
    """Validate and reorder a geometry into the N-O-O-O fit order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "NO3")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
