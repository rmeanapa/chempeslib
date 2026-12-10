"""Geometry ordering helpers for the HBr system."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem


ATOM_SYMBOLS = ('H', 'Br')
SURFACES = ("HBr_VTJ_2008",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("HBr potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("HBr_VTJ_2008 — HBr photodissociation on the spin-coupled Valero–Truhlar–Jasper potential.")


def check(system, surface, geometry):
    """Validate and reorder one geometry into the system's canonical order."""

    if system != "HBr" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    return reorder_geometry(geometry, ATOM_SYMBOLS, system)
