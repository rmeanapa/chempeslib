"""Geometry contract for the 2023 He4 nonadditive four-body GP surface."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("He", "He", "He", "He")
SURFACES = ("He4_4B_NA_GP_2023",)


def intro():
    """Print the registered He4 surface."""

    print("He4 potential energy surfaces: He4_4B_NA_GP_2023 (energy)")


def intro_detail():
    """Describe the He4 compact-region QZ GP surface."""

    print(
        "He4_4B_NA_GP_2023: compact-region QZ nonadditive four-body "
        "Gaussian-process surface; energy only. J. Chem. Eng. Data 68 "
        "(2023), doi:10.1021/acs.jced.3c00578."
    )


def check(system, surface, geometry):
    """Validate four helium atoms while preserving caller order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown He4 surface: {}".format(surface))
    if len(geometry) != 4 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("He4 requires four He atoms")
    coordinates = np.asarray([[float(value) for value in atom[1:4]] for atom in geometry])
    rank = np.asarray([("He", index) for index in range(4)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Return outputs in the preserved caller order."""

    del geometry, rank_ordered
    return energy, gradient, coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Return diabatic outputs in the preserved caller order."""

    del geometry, rank_ordered
    return matrix, matrix_gradient
