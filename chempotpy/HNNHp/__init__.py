"""Geometry ordering helpers for protonated diazene."""

import numpy as np


ATOM_SYMBOLS = ("N", "N", "H", "H")
SURFACES = ("HNNHp_CC5_2009",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("HNNH+ potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("Full-dimensional coupled-cluster HNNH+ surface; energy and numerical gradient are available.")


def check(system, surface, geometry):
    """Validate and pair each terminal hydrogen with its nearest nitrogen."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("HNNH+ requires four atoms")
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if sorted(supplied_symbols) != sorted(ATOM_SYMBOLS):
        raise ValueError("HNNH+ requires two nitrogen and two hydrogen atoms")
    nitrogens = [index for index, symbol in enumerate(supplied_symbols) if symbol == "N"]
    hydrogens = [index for index, symbol in enumerate(supplied_symbols) if symbol == "H"]
    supplied_coordinates = np.asarray(
        [[float(value) for value in atom[1:4]] for atom in geometry],
        dtype=float,
    )
    first_hydrogen = min(
        hydrogens,
        key=lambda index: np.linalg.norm(supplied_coordinates[index]-supplied_coordinates[nitrogens[0]]),
    )
    second_hydrogen = next(index for index in hydrogens if index != first_hydrogen)
    order = nitrogens+[first_hydrogen, second_hydrogen]
    coordinates = np.asarray(
        [supplied_coordinates[index] for index in order], dtype=float,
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
