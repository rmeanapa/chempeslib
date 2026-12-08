"""Geometry ordering for the ground-state spectroscopic water surfaces."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ("O", "H", "H")
SURFACES = ("H2O_PJT_1996", "H2O_PES15K_2018", "H2O_HOT_WAT_2020")


def intro():
    """Print the available H2O potential energy surfaces."""

    print("H2O potential energy surfaces: " + ", ".join(SURFACES))


def intro_detail():
    """Print the scientific scope of the water spectroscopic surface."""

    print(
        "H2O_PJT_1996: Polyansky-Jensen-Tennyson spectroscopic water "
        "potential, J. Chem. Phys. 105, 6490 (1996), doi:10.1063/1.472501."
    )
    print("H2O_PES15K_2018: Mizus et al. H2-16O infrared spectroscopic fit, doi:10.1098/rsta.2017.0149.")
    print("H2O_HOT_WAT_2020: Conway et al. H2-16O near-ultraviolet spectroscopic fit, doi:10.5194/acp-20-10015-2020.")


def check(system, surface, geometry):
    """Validate and reorder a geometry into O-H-H order."""

    del system, surface
    return reorder_geometry(geometry, ATOM_SYMBOLS, "H2O")


__all__ = [
    "ATOM_SYMBOLS",
    "SURFACES",
    "check",
    "intro",
    "intro_detail",
    "reverse_order",
    "reverse_order_dpem",
]
