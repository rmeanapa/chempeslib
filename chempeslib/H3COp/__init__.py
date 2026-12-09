"""Geometry ordering and metadata for Proton transfer from H3+ to CO yielding HCO+ or HOC+."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ('H', 'H', 'H', 'O', 'C')
SURFACES = ("H3COp_LFC_2010",)


def intro():
    """Print the surfaces currently registered for H3COp."""

    print("H3COp potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print scientific scope and output ordering for Proton transfer from H3+ to CO yielding HCO+ or HOC+."""

    print(
        "H3COp_LFC_2010: Proton transfer from H3+ to CO yielding HCO+ or HOC+"
    )


def check(system, surface, geometry):
    """Validate and reorder the geometry to H, H, H, O, C atom order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown H3COp surface: {}".format(surface))
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("H3COp requires 5 atoms")
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("H3COp requires atoms H, H, H, O, C")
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
    """Restore derivatives to the caller's atom ordering."""

    del geometry
    reordered_gradient = np.zeros_like(gradient)
    reordered_coupling = np.zeros_like(coupling)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, int(original), :] = gradient[:, ordered, :]
        reordered_coupling[:, :, int(original), :] = coupling[:, :, ordered, :]
    return energy, reordered_gradient, reordered_coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic derivatives to the caller's atom ordering."""

    del geometry
    reordered_gradient = np.zeros_like(matrix_gradient)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, :, int(original), :] = matrix_gradient[:, :, ordered, :]
    return matrix, reordered_gradient
