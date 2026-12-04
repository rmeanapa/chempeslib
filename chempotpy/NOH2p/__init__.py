"""Geometry adapter for the rigid-rotor NO+--H2 interaction surface."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("N", "O", "H", "H")
SURFACES = ("NOH2p_4D_RKHS_2020",)


def intro():
    """Print the registered NO+--H2 surface."""

    print("NOH2p potential energy surfaces: NOH2p_4D_RKHS_2020 (energy)")


def intro_detail():
    """Print the rigid-diatom assumptions of the NO+--H2 surface."""

    print(
        "NOH2p_4D_RKHS_2020: four-dimensional CCSD(T)-F12a rigid-NO+/rigid-H2 "
        "interaction surface represented by coupled spherical harmonics and "
        "radial RKHS fits; energy only. C. Orek et al., Zenodo 3928184 (2020)."
    )


def check(system, surface, geometry):
    """Validate and reorder one NO+--H2 geometry into N-O-H-H order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown NOH2p surface: {}".format(surface))
    if len(geometry) != 4 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("NOH2p requires one N, one O, and two H atoms")
    symbols = [str(atom[0]) for atom in geometry]
    ordered = [symbols.index("N"), symbols.index("O")] + [i for i, symbol in enumerate(symbols) if symbol == "H"]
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
