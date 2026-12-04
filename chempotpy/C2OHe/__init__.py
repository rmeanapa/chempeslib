"""Geometry adapter for the rigid-rotor C2O--He interaction surface."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("C", "C", "O", "He")
SURFACES = ("C2OHe_RANGE_2025",)


def intro():
    """Print the registered C2O--He interaction surface."""

    print("C2OHe potential energy surfaces: C2OHe_RANGE_2025 (energy)")


def intro_detail():
    """Print the rigid-rotor surface assumptions."""

    print(
        "C2OHe_RANGE_2025: CCSD(T)/CBS rigid-C2O interaction surface "
        "expanded in Legendre polynomials. The first C is the terminal "
        "carbon and the second C is bonded to O; energy only. A. Veselinova "
        "and C. Bop, Zenodo 15505121 (2025)."
    )


def check(system, surface, geometry):
    """Validate and reorder one C2O--He geometry into C-C-O-He order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown C2OHe surface: {}".format(surface))
    if len(geometry) != 4 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("C2OHe requires two C, one O, and one He atom")
    symbols = [str(atom[0]) for atom in geometry]
    carbon_indices = [i for i, symbol in enumerate(symbols) if symbol == "C"]
    ordered = carbon_indices + [symbols.index("O"), symbols.index("He")]
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in ordered]
    )
    rank = np.asarray([(ATOM_SYMBOLS[i], original) for i, original in enumerate(ordered)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore derivatives to the caller atom order."""

    del geometry
    reordered_gradient = np.zeros_like(gradient)
    reordered_coupling = np.zeros_like(coupling)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, int(original), :] = gradient[:, ordered, :]
        reordered_coupling[:, :, int(original), :] = coupling[:, :, ordered, :]
    return energy, reordered_gradient, reordered_coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic derivatives to the caller atom order."""

    del geometry
    reordered = np.zeros_like(matrix_gradient)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered[:, :, int(original), :] = matrix_gradient[:, :, ordered, :]
    return matrix, reordered
