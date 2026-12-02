"""Geometry ordering helpers for the amin silylene system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("N", "Si", "H", "H")
SURFACES = ("H2NSi_RCCSDT_F12a_2011",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("H2NSi potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("Full-dimensional RCCSD(T)-F12a H2NSi surface; energy and numerical gradient are available.")


def check(system, surface, geometry):
    """Validate and order one geometry as N-Si-H-H."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("H2NSi requires four atoms")
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("H2NSi requires one nitrogen, one silicon, and two hydrogen atoms")
    hydrogens = [index for index, symbol in enumerate(supplied_symbols) if symbol == "H"]
    order = [supplied_symbols.index("N"), supplied_symbols.index("Si")] + hydrogens
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in order],
        dtype=float,
    )
    rank = np.asarray([(ATOM_SYMBOLS[position], order[position]) for position in range(4)], dtype=object)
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
