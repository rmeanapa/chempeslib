"""Ground-state umbrella inversion of hydronium."""
from chempeslib.core.python.geometry import reorder_geometry, reverse_order

ATOM_SYMBOLS = ("O", "H", "H", "H")
SURFACES = ("H3Op_eXeL_2020",)


def intro():
    print("H3Op_eXeL_2020: Hydronium umbrella inversion, energy and numerical Cartesian gradient")


def intro_detail():
    intro()


def check(system, surface, geom):
    if system != "H3Op" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    return reorder_geometry(geom, ATOM_SYMBOLS, system)
