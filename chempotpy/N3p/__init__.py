"""Geometry ordering helpers for the N3+ system."""

import numpy as np


ATOM_SYMBOLS = ("N", "N", "N")
SURFACES = (
    "N3p_CCSDT_F12b_aVQZ_2020",
    "N3p_CCSDT_F12b_aVTZ_2020",
    "N3p_MRCISD_F12_aVTZ_2020",
    "N3p_MRCISD_aVTZ_2020",
)


def intro():
    """Print the surfaces currently registered for this system."""

    print("N3+ potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "N3p_CCSDT_F12b_aVQZ_2020, N3p_CCSDT_F12b_aVTZ_2020, "
        "N3p_MRCISD_F12_aVTZ_2020, and N3p_MRCISD_aVTZ_2020: "
        "ground-state global RKHS surfaces for N+ + N2 with energy and "
        "numerical gradient. D. Koner, M. Schwilk, S. Patra, E. J. Bieske, "
        "and M. Meuwly, arXiv:2004.12404 (2020)."
    )


def check(system, surface, geometry):
    """Validate an N3+ geometry while preserving equivalent-atom order."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("N3p requires three nitrogen atoms")
    if tuple(str(atom[0]) for atom in geometry) != ATOM_SYMBOLS:
        raise ValueError("N3p requires atoms N, N, N")
    coordinates = np.asarray(
        [[float(value) for value in atom[1:4]] for atom in geometry],
        dtype=float,
    )
    rank = np.asarray(
        [(symbol, index) for index, symbol in enumerate(ATOM_SYMBOLS)],
        dtype=object,
    )
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore adiabatic derivatives to the caller's equivalent-atom order."""

    del geometry
    reordered_gradient = np.zeros_like(gradient)
    reordered_coupling = np.zeros_like(coupling)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, int(original), :] = gradient[:, ordered, :]
        reordered_coupling[:, :, int(original), :] = coupling[:, :, ordered, :]
    return energy, reordered_gradient, reordered_coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic derivatives to the caller's equivalent-atom order."""

    del geometry
    reordered_gradient = np.zeros_like(matrix_gradient)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, :, int(original), :] = matrix_gradient[:, :, ordered, :]
    return matrix, reordered_gradient
