"""Geometry validation for the transferable linear-alkane surface."""

from collections import Counter

import numpy as np


SURFACES = ("nAlkane_MB_PIP_2024",)
DEFAULT_ATOM_SYMBOLS = ("C",)*4+("H",)*10


def intro():
    """Print the surfaces registered for the variable-size n-alkane system."""

    print("n-alkane surfaces: nAlkane_MB_PIP_2024 (energy)")


def intro_detail():
    """Print the detailed n-alkane surface description."""

    print(
        "nAlkane_MB_PIP_2024: transferable many-body PIP trained on "
        "n-C14H30 and tested for linear alkanes n-C4H10 through n-C30H62; "
        "energy only. C. Qu et al., J. Chem. Theory Comput. 20, 9339 (2024)."
    )


def check(system, surface, geometry):
    """Validate CnH(2n+2), then place all carbon atoms before hydrogen atoms."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown n-alkane surface: {}".format(surface))
    symbols = tuple(str(atom[0]) for atom in geometry)
    counts = Counter(symbols)
    ncarbon = counts.get("C", 0)
    if set(counts) != {"C", "H"} or not 4 <= ncarbon <= 30:
        raise ValueError("the transferable surface requires CnH(2n+2), 4 <= n <= 30")
    if counts["H"] != 2*ncarbon+2:
        raise ValueError("the transferable surface requires CnH(2n+2)")
    ordered_indices = [
        index
        for symbol in ("C", "H")
        for index, supplied in enumerate(symbols)
        if supplied == symbol
    ]
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in ordered_indices],
        dtype=float,
    )
    rank = np.asarray(
        [(symbols[index], index) for index in ordered_indices],
        dtype=object,
    )
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore Cartesian derivative arrays to the caller's atom order."""

    del geometry
    reordered_gradient = np.zeros_like(gradient)
    reordered_coupling = np.zeros_like(coupling)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, int(original), :] = gradient[:, ordered, :]
        reordered_coupling[:, :, int(original), :] = coupling[:, :, ordered, :]
    return energy, reordered_gradient, reordered_coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic derivative arrays to the caller's atom order."""

    del geometry
    reordered_gradient = np.zeros_like(matrix_gradient)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, :, int(original), :] = matrix_gradient[:, :, ordered, :]
    return matrix, reordered_gradient
