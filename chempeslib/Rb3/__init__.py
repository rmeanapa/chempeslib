"""Geometry ordering for the quartet rubidium trimer surface."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("Rb", "Rb", "Rb")
SURFACES = ("Rb3_4A2p_RPRKHS_2021",)


def intro():
    """Print the registered Rb3 surface."""

    print("Rb3 potential energy surfaces: Rb3_4A2p_RPRKHS_2021 (energy)")


def intro_detail():
    """Print the detailed Rb3 surface description."""

    print(
        "Rb3_4A2p_RPRKHS_2021: quartet ground-state rubidium-trimer "
        "many-body RP-RKHS potential; energy only. J. Schnabel et al. (2021)."
    )


def check(system, surface, geometry):
    """Validate one Rb3 geometry."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown Rb3 surface: {}".format(surface))
    if len(geometry) != 3 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("Rb3 requires exactly three rubidium atoms")
    coordinates = np.asarray([[float(v) for v in atom[1:4]] for atom in geometry])
    rank = np.asarray([("Rb", i) for i in range(3)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore outputs to the caller atom order."""

    del geometry, rank_ordered
    return energy, gradient, coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic outputs to the caller atom order."""

    del geometry, rank_ordered
    return matrix, matrix_gradient
