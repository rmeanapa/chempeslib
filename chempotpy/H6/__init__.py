"""Geometry contract for the isotropic three-body para-hydrogen potential."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("H", "H", "H", "H", "H", "H")
SURFACES = ("H6_paraH2_3B_RKHS_2022",)


def intro():
    """Print the registered H6 surface."""

    print("H6 potential energy surfaces: H6_paraH2_3B_RKHS_2022 (energy)")


def intro_detail():
    """Describe the isotropic three-body para-H2 interaction."""

    print(
        "H6_paraH2_3B_RKHS_2022: isotropic nonadditive interaction among "
        "three consecutive H2 pairs; energy only. A. Ibrahim and P.-N. Roy, "
        "J. Chem. Phys. 156, 044301 (2022), doi:10.1063/5.0076494."
    )


def check(system, surface, geometry):
    """Validate six H atoms while preserving the three consecutive H2 pairs."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown H6 surface: {}".format(surface))
    if len(geometry) != 6 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("H6 requires six H atoms ordered as three consecutive H2 pairs")
    coordinates = np.asarray([[float(value) for value in atom[1:4]] for atom in geometry])
    rank = np.asarray([("H", index) for index in range(6)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Return outputs in the preserved caller order."""

    del geometry, rank_ordered
    return energy, gradient, coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Return diabatic outputs in the preserved caller order."""

    del geometry, rank_ordered
    return matrix, matrix_gradient
