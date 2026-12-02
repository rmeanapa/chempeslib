"""Geometry ordering helpers for the C4 system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("C", "C", "C", "C")
SURFACES = ("C4_3Ag_DMBE_2018",)


def intro():
    """Print the surfaces currently registered for this system."""

    print("C4 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "C4_3Ag_DMBE_2018: global ground-state triplet DMBE surface of "
        "Varandas and Rocha; energies and numerical gradients are available."
    )


def check(system, surface, geometry):
    """Validate one all-carbon geometry without changing atom order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown C4 surface: {}".format(surface))
    if len(geometry) != 4 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("C4 requires four carbon atoms")
    coordinates = np.asarray([[float(value) for value in atom[1:4]] for atom in geometry])
    rank = np.asarray([(symbol, index) for index, symbol in enumerate(ATOM_SYMBOLS)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Return adiabatic quantities because all carbon atoms are equivalent."""

    del geometry, rank_ordered
    return energy, gradient, coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Return diabatic quantities because all carbon atoms are equivalent."""

    del geometry, rank_ordered
    return matrix, matrix_gradient
