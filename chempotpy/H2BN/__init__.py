"""Geometry ordering for the H2/BN ortho-site surface."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("H", "H", "B", "N")
SURFACES = ("H2BN_Ortho_PIPNN_2025",)


def intro():
    """Print the registered H2/BN surfaces."""

    print("H2BN surfaces: H2BN_Ortho_PIPNN_2025 (energy)")


def intro_detail():
    """Describe the canonical-frame H2/BN model."""

    print(
        "H2BN_Ortho_PIPNN_2025: site-specific PIP/Fourier neural-network "
        "surface for H2 dissociation over the BN ortho site; energy only. "
        "The two H coordinates and the B/N heights use the released canonical "
        "BN lattice frame."
    )


def check(system, surface, geometry):
    """Validate H2BN and place H,H,B,N in the released model order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown H2BN surface: {}".format(surface))
    if len(geometry) != 4:
        raise ValueError("H2BN requires four atoms")
    symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("H2BN requires two H atoms, one B atom, and one N atom")
    available = {}
    for index, symbol in enumerate(symbols):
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
