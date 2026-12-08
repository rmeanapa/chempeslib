"""Geometry ordering helpers for the CH4 system."""

from chempeslib.core.python.geometry import (
    reorder_geometry,
    reverse_order,
    reverse_order_dpem,
)


SURFACE_ATOM_SYMBOLS = {
    "CH4_GEN_SP_2001": ("C", "H", "H", "H", "H"),
    "CH4_MRCI_PIPNN_2015": ("H", "H", "H", "H", "C"),
}
SURFACES = tuple(SURFACE_ATOM_SYMBOLS)


def intro():
    """Print the surfaces currently registered for this system."""

    print("CH4 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "CH4_GEN_SP_2001: methane ground-state GEN surface by Schwenke and "
        "Partridge, Spectrochim. Acta A 57, 887-895 (2001).\n"
        "CH4_MRCI_PIPNN_2015: full-dimensional MRCI-F12 PIP-NN methane "
        "surface by Majumder et al., Mol. Phys. 113, 1823-1833 (2015), "
        "doi:10.1080/00268976.2015.1015642."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry for the requested CH4 surface."""

    del system
    if surface not in SURFACE_ATOM_SYMBOLS:
        raise ValueError("unknown CH4 surface: {}".format(surface))
    return reorder_geometry(geometry, SURFACE_ATOM_SYMBOLS[surface], "CH4")
