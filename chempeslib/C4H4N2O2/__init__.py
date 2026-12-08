"""Geometry ordering for the uracil-cation vibronic Hamiltonian."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("C", "C", "N", "C", "N", "C", "O", "O", "H", "H", "H", "H")
SURFACES = ("C4H4N2O2_Uracil_VCM_2015_DPEM",)


def intro():
    """Print the available uracil potential energy surfaces."""

    print("C4H4N2O2 potential energy surfaces: C4H4N2O2_Uracil_VCM_2015_DPEM")


def intro_detail():
    """Print the scientific scope of the uracil vibronic model."""

    print(
        "C4H4N2O2_Uracil_VCM_2015_DPEM: four-state uracil-cation vibronic "
        "Hamiltonian of Assmann, Koppel, and Matsika, J. Phys. Chem. A 119, "
        "866 (2015), doi:10.1021/jp512221x."
    )


def check(system, surface, geometry):
    """Validate and reorder a geometry into the released uracil atom order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "C4H4N2O2")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
