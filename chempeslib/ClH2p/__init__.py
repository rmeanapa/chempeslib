"""Geometry ordering helpers for the chloronium system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("Cl", "H", "H")
SURFACES = (
    "ClH2p_Botschwina_CEPA1_1988",
    "ClH2p_Botschwina_CEPA1_Corrected_1988",
    "ClH2p_CCSDT_F12_2023",
)


def intro():
    """Print the surfaces currently registered for this system."""

    print("ClH2+ potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "Botschwina CEPA-1 spectroscopic and CCSD(T)-F12 chloronium "
        "potentials; energies and numerical gradients are available."
    )


def check(system, surface, geometry):
    """Validate and order one Cl-H-H geometry with chlorine first."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("ClH2+ requires three atoms")
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("ClH2+ requires one chlorine and two hydrogen atoms")
    chlorine = supplied_symbols.index("Cl")
    hydrogens = [index for index, symbol in enumerate(supplied_symbols) if symbol == "H"]
    order = [chlorine] + hydrogens
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in order],
        dtype=float,
    )
    rank = np.asarray([(ATOM_SYMBOLS[position], order[position]) for position in range(3)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore Cartesian tensors to the caller's atom ordering."""

    del geometry
    order = np.asarray(rank_ordered[:, 1], dtype=int)
    inverse = np.argsort(order)
    return energy, gradient[:, inverse, :], coupling[:, :, inverse, :]


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic Cartesian tensors to the caller's atom ordering."""

    del geometry
    order = np.asarray(rank_ordered[:, 1], dtype=int)
    inverse = np.argsort(order)
    return matrix, matrix_gradient[:, :, inverse, :]
