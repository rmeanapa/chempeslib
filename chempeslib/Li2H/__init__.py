"""Geometry ordering for the neutral dilithium hydride global ground-state fit."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem

ATOM_SYMBOLS = ("H", "Li", "Li")
SURFACES = ("Li2H_Global_MSA_2019",)


def intro():
    """List the available neutral Li₂H surface and observables."""

    print("Li2H_Global_MSA_2019 (energy and analytic Cartesian gradient)")


def intro_detail():
    """Describe the global fit, reactive channels, and energy convention."""

    print("Li2H_Global_MSA_2019 connects Li + LiH and Li2 + H on the ground electronic state. "
          "It returns absolute electronic energy and an analytic Cartesian gradient. "
          "Furudate, Hagebaum-Reignier and Jeung, Molecules 24, 26 (2019).")


def check(system, surface, geometry):
    """Place H first and preserve the input order of the two lithium atoms."""

    if surface not in SURFACES:
        raise ValueError(f"Unknown Li2H surface: {surface}")
    return reorder_geometry(geometry, ATOM_SYMBOLS, system)


__all__ = ["ATOM_SYMBOLS", "SURFACES", "check", "intro", "intro_detail", "reverse_order", "reverse_order_dpem"]
