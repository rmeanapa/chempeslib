"""Geometry ordering helpers for the FNH3 system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ('H', 'H', 'H', 'N', 'F')
SURFACES = ("FNH3_FI_NN_2019",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("FNH3 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print('Tian et al. neutral F + NH3 → HF + NH2 potential, FI-NN ground electronic state.')


def check(system, surface, geometry):
    """Validate and reorder one geometry into the system's canonical order."""

    if system != "FNH3" or surface not in SURFACES:
        raise ValueError(f"Unknown surface {system}/{surface}")
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("FNH3 requires {} atoms".format(len(ATOM_SYMBOLS)))
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError(
            "FNH3 requires atoms {}".format(", ".join(ATOM_SYMBOLS))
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
