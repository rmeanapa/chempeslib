"""Ground-state umbrella inversion of arsine."""
from chempeslib.core.python.geometry import reorder_geometry, reverse_order

ATOM_SYMBOLS = ("As", "H", "H", "H")
SURFACES = ("AsH3_CYT18_2019", "AsH3_AVQZ_DK_2019", "AsH3_VQZ_PP_F12_2019")


def intro():
    for name in SURFACES:
        print(f"{name}: Arsine umbrella inversion, energy and numerical Cartesian gradient")


def intro_detail():
    intro()


def check(system, surface, geom):
    if system != "AsH3" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    return reorder_geometry(geom, ATOM_SYMBOLS, system)
