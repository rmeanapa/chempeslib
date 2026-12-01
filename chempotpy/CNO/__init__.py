"""Geometry ordering helpers for the CNO system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("C", "N", "O")
SURFACES = (
    "CNO_2Ap_RKHS_2018",
    "CNO_2App_RKHS_2018",
    "CNO_4App_RKHS_2018",
)


def intro():
    """Print the surfaces currently registered for this system."""

    print("CNO potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "CNO_2Ap_RKHS_2018, CNO_2App_RKHS_2018, and CNO_4App_RKHS_2018: "
        "global reactive RKHS surfaces for C + NO, O + CN, and N + CO; "
        "energy and numerical gradient. D. Koner, R. J. Bemish, and "
        "M. Meuwly, J. Chem. Phys. 149, 094305 (2018)."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into C, N, O order."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("CNO requires {} atoms".format(len(ATOM_SYMBOLS)))
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("CNO requires atoms {}".format(", ".join(ATOM_SYMBOLS)))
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
