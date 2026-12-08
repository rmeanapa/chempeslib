"""Geometry adapter for the two-state BeH2 diabatic surface."""

from chempeslib.core.python.geometry import reorder_geometry, reverse_order, reverse_order_dpem

ATOM_SYMBOLS = ("Be", "H", "H")
SURFACES = ("BeH2_2state_NN_2025_DPEM",)


def intro():
    """Print available BeH2 surfaces."""

    print("BeH2_2state_NN_2025_DPEM (U/UG)")


def intro_detail():
    """Describe the model and its diabatic phase convention."""

    print("BeH2_2state_NN_2025_DPEM models the 1 and 2 singlet A' states of BeH2. "
          "Exchanging hydrogen labels reverses the off-diagonal matrix elements. "
          "The diabatic frame is undefined when Be lies exactly at the H2 midpoint. "
          "J. Chem. Phys. (2025), doi:10.1063/5.0306629.")


def check(system, surface, geometry):
    """Validate composition and retain input hydrogen order in the diabatic frame."""

    if surface not in SURFACES:
        raise ValueError(f"Unknown BeH2 surface: {surface}")
    return reorder_geometry(geometry, ATOM_SYMBOLS, system)


__all__ = ["ATOM_SYMBOLS", "SURFACES", "check", "intro", "intro_detail", "reverse_order", "reverse_order_dpem"]
