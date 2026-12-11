"""Ground-state umbrella inversion of phosphine."""
from chempeslib.core.python.geometry import reorder_geometry, reverse_order

ATOM_SYMBOLS = ("P", "H", "H", "H")
SURFACES = ("PH3_SAlTY_2015",)


def intro():
    print("PH3_SAlTY_2015: Phosphine umbrella inversion, energy and numerical Cartesian gradient")


def intro_detail():
    intro()


def check(system, surface, geom):
    if system != "PH3" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    return reorder_geometry(geom, ATOM_SYMBOLS, system)
