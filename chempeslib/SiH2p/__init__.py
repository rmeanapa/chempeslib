"""Geometry adapter for the two-state SiH2p diabatic surface."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem

ATOM_SYMBOLS = ("Si", "H", "H")
SURFACES = ("SiH2p_2state_NN_2024_DPEM",)


def intro():
    """Print available SiH2p surfaces."""

    print("SiH2p_2state_NN_2024_DPEM (U/UG)")


def intro_detail():
    """Describe the model and its diabatic phase convention."""

    print("SiH2p_2state_NN_2024_DPEM models the 1 and 2 doublet A' states of SiH2+ (spin-free). "
          "Exchanging hydrogen labels reverses the off-diagonal matrix elements. "
          "Outside the short-range cap, the diabatic frame is undefined at the H2 midpoint. "
          "J. Chem. Phys. (2024), doi:10.1063/5.0219621.")


def check(system, surface, geometry):
    """Validate composition and retain input hydrogen order in the diabatic frame."""

    if surface not in SURFACES:
        raise ValueError(f"Unknown SiH2p surface: {surface}")
    return reorder_geometry(geometry, ATOM_SYMBOLS, system)


__all__ = ["ATOM_SYMBOLS", "SURFACES", "check", "intro", "intro_detail", "reverse_order", "reverse_order_dpem"]
