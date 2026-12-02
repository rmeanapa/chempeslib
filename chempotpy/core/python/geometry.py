"""Shared geometry-ordering helpers for Python PES adapters."""

from collections import Counter

import numpy as np


def reorder_geometry(geometry, atom_symbols, system_name):
    """Validate and reorder a labeled geometry into a canonical atom order."""

    canonical = tuple(atom_symbols)
    if len(geometry) != len(canonical):
        raise ValueError(
            "{} requires {} atoms".format(system_name, len(canonical))
        )
    supplied = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied) != Counter(canonical):
        raise ValueError(
            "{} requires atoms {}".format(system_name, ", ".join(canonical))
        )
    available = {}
    for index, symbol in enumerate(supplied):
        available.setdefault(symbol, []).append(index)
    ordered_indices = [available[symbol].pop(0) for symbol in canonical]
    coordinates = np.asarray(
        [
            [float(value) for value in geometry[index][1:4]]
            for index in ordered_indices
        ],
        dtype=float,
    )
    rank = np.asarray(
        [
            (canonical[index], original)
            for index, original in enumerate(ordered_indices)
        ],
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
