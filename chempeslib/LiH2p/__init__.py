"""Geometry ordering helpers for the LiH2p system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("H", "H", "Li")
SURFACES = (
    "LiH2p_Ground_2003", "LiH2p_Excited_2003",
    "LiH2p_1_1Ap_2023",
    "LiH2p_2_1Ap_2023",
    "LiH2p_1_1App_2023",
    "LiH2p_1_3Ap_2023",
    "LiH2p_2_3Ap_2023",
    "LiH2p_1_3App_2023",
)


def intro():
    """Print the surfaces currently registered for this system."""

    print("LiH2p potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "LiH2p_Ground_2003: single-state many-body ground-state surface; "
        "energy only. R. Martinazzo, G. F. Tantardini, E. Bodo, and F. A. "
        "Gianturco, J. Chem. Phys. 119, 11241 (2003).\n"
        "LiH2p_Excited_2003: corresponding first-excited-state many-body "
        "surface; energy only, from the same reference.\n"
        "Hernández et al. (2023): three singlet and three triplet adiabats, each with analytic gradients."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into the system's canonical order."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("LiH2p requires {} atoms".format(len(ATOM_SYMBOLS)))
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError(
            "LiH2p requires atoms {}".format(", ".join(ATOM_SYMBOLS))
        )
    available = {}
    for index, symbol in enumerate(supplied_symbols):
        available.setdefault(symbol, []).append(index)
    ordered_indices = [available[symbol].pop(0) for symbol in ATOM_SYMBOLS]
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in ordered_indices],
        dtype=float,
    )
    rank = np.asarray(
        [(ATOM_SYMBOLS[index], original) for index, original in enumerate(ordered_indices)],
        dtype=object,
    )
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore adiabatic derivatives to the caller's atom order."""

    del geometry
    reordered_gradient = np.zeros_like(gradient)
    reordered_coupling = np.zeros_like(coupling)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, int(original), :] = gradient[:, ordered, :]
        reordered_coupling[:, :, int(original), :] = coupling[:, :, ordered, :]
    return energy, reordered_gradient, reordered_coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic derivatives to the caller's atom order."""

    del geometry
    reordered_gradient = np.zeros_like(matrix_gradient)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, :, int(original), :] = matrix_gradient[:, :, ordered, :]
    return matrix, reordered_gradient
