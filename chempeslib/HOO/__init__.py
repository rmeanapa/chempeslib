"""Geometry ordering helpers for the hydroperoxyl system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("H", "O", "O")
SURFACES = ("HOO_DMBE_IV_1990",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("HO2 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("Pastrana-Quintales-Brandao-Varandas DMBE-IV surface for H + O2; P/G available.")


def check(system, surface, geometry):
    """Validate and order one geometry as H-O-O."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("HO2 requires three atoms")
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("HO2 requires one hydrogen and two oxygen atoms")
    hydrogen = supplied_symbols.index("H")
    oxygens = [index for index, symbol in enumerate(supplied_symbols) if symbol == "O"]
    order = [hydrogen] + oxygens
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in order],
        dtype=float,
    )
    rank = np.asarray([(ATOM_SYMBOLS[position], order[position]) for position in range(3)], dtype=object)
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
