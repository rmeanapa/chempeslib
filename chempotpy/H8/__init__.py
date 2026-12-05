"""Geometry contract for the isotropic four-body para-hydrogen potential."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("H", "H", "H", "H", "H", "H", "H", "H")
SURFACES = ("H8_paraH2_4B_NN_2024",)


def intro():
    """Print the registered H8 surface."""

    print("H8 potential energy surfaces: H8_paraH2_4B_NN_2024 (energy)")


def intro_detail():
    """Describe the isotropic four-body para-H2 interaction."""

    print(
        "H8_paraH2_4B_NN_2024: isotropic nonadditive interaction among four "
        "consecutive H2 pairs; energy only. A. Ibrahim et al., J. Chem. Phys. "
        "160, 244308 (2024), doi:10.1063/5.0214495."
    )


def check(system, surface, geometry):
    """Validate eight H atoms while preserving the four consecutive H2 pairs."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown H8 surface: {}".format(surface))
    if len(geometry) != 8 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("H8 requires eight H atoms ordered as four consecutive H2 pairs")
    coordinates = np.asarray([[float(value) for value in atom[1:4]] for atom in geometry])
    rank = np.asarray([("H", index) for index in range(8)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Return outputs in the preserved caller order."""

    del geometry, rank_ordered
    return energy, gradient, coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Return diabatic outputs in the preserved caller order."""

    del geometry, rank_ordered
    return matrix, matrix_gradient
