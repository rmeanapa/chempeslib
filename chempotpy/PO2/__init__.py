"""Geometry ordering helpers for the PO2 system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("P", "O", "O")
SURFACES = ("PO2_CHIPR_2023",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("PO2 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "PO2_CHIPR_2023: ground-state global CHIPR surface for "
        "P + O2 <-> O + PO; energy and numerical gradient. G. Chen, "
        "Z. Qin, X. Li, and L. Liu, Atmos. Chem. Phys. 23, "
        "10643-10659 (2023)."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into P, O, O order."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("PO2 requires {} atoms".format(len(ATOM_SYMBOLS)))
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("PO2 requires atoms {}".format(", ".join(ATOM_SYMBOLS)))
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
