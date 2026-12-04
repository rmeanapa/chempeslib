"""Geometry ordering for the triplet rubidium dimer surface."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("Rb", "Rb")
SURFACES = ("Rb2_3Su_RPRKHS_2021",)


def intro():
    """Print the registered Rb2 surface."""

    print("Rb2 potential energy surfaces: Rb2_3Su_RPRKHS_2021 (energy)")


def intro_detail():
    """Print the detailed Rb2 surface description."""

    print(
        "Rb2_3Su_RPRKHS_2021: triplet a3Sigma-u rubidium-dimer "
        "RP-RKHS potential; energy only. J. Schnabel et al. (2021)."
    )


def check(system, surface, geometry):
    """Validate one Rb2 geometry."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown Rb2 surface: {}".format(surface))
    if len(geometry) != 2 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("Rb2 requires exactly two rubidium atoms")
    coordinates = np.asarray([[float(v) for v in atom[1:4]] for atom in geometry])
    rank = np.asarray([("Rb", 0), ("Rb", 1)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore outputs to the caller atom order."""

    del geometry, rank_ordered
    return energy, gradient, coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic outputs to the caller atom order."""

    del geometry, rank_ordered
    return matrix, matrix_gradient
