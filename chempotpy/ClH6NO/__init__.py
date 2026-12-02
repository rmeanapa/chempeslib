"""Geometry ordering helpers for the ClH6NO FI-NN surface."""

import numpy as np


ATOM_SYMBOLS = ('H', 'H', 'H', 'H', 'H', 'H', 'N', 'Cl', 'O',)
SURFACES = ('NH3_HCl_H2O_FI_NN_2026',)


def intro():
    """Print the surfaces currently registered for this system."""

    print("ClH6NO potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("Full-dimensional fundamental-invariant neural-network surface; relative energy and numerical gradient are available.")


def check(system, surface, geometry):
    """Validate the composition and place equivalent atoms in release order."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("ClH6NO requires {} atoms".format(len(ATOM_SYMBOLS)))
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if supplied_symbols.count('Cl') != 1:
        raise ValueError("ClH6NO requires 1 Cl atom")
    if supplied_symbols.count('H') != 6:
        raise ValueError("ClH6NO requires 6 H atoms")
    if supplied_symbols.count('N') != 1:
        raise ValueError("ClH6NO requires 1 N atom")
    if supplied_symbols.count('O') != 1:
        raise ValueError("ClH6NO requires 1 O atom")
    order = []
    for expected_symbol in ATOM_SYMBOLS:
        order.append(next(
            index for index, symbol in enumerate(supplied_symbols)
            if symbol == expected_symbol and index not in order
        ))
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in order],
        dtype=float,
    )
    rank = np.asarray(
        [(ATOM_SYMBOLS[position], order[position]) for position in range(len(order))],
        dtype=object,
    )
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore Cartesian tensors to the caller's atom ordering."""

    del geometry
    inverse = np.argsort(np.asarray(rank_ordered[:, 1], dtype=int))
    return energy, gradient[:, inverse, :], coupling[:, :, inverse, :]


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic Cartesian tensors to the caller's atom ordering."""

    del geometry
    inverse = np.argsort(np.asarray(rank_ordered[:, 1], dtype=int))
    return matrix, matrix_gradient[:, :, inverse, :]
