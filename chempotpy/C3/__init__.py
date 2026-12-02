"""Geometry ordering helpers for the C3 system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("C", "C", "C")
SURFACES = (
    "C3_1Ap_DMBEII_2018",
    "C3_1Ap_DMBE_ES_SS_BETA10_2018",
    "C3_1Ap_DMBE_ES_SS_BETA50_2018",
    "C3_3Ap_CHIPR_2019",
    "C3_3Ap_CHIPR_2BD_EXP_2019",
)


def intro():
    """Print the surfaces currently registered for this system."""

    print("C3 potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print(
        "C3 singlet DMBE-II, beta-10/beta-50 energy-switched DMBE/ES/SS, "
        "and lowest-triplet CHIPR surfaces of Rocha and Varandas; energies "
        "and numerical gradients are available."
    )


def check(system, surface, geometry):
    """Validate one all-carbon geometry without changing atom order."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("C3 requires three atoms")
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("C3 requires three carbon atoms")
    coordinates = np.asarray(
        [[float(value) for value in atom[1:4]] for atom in geometry],
        dtype=float,
    )
    rank = np.asarray(
        [(symbol, index) for index, symbol in enumerate(ATOM_SYMBOLS)],
        dtype=object,
    )
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Return adiabatic quantities because all carbon atoms are equivalent."""

    del geometry, rank_ordered
    return energy, gradient, coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Return diabatic quantities because all carbon atoms are equivalent."""

    del geometry, rank_ordered
    return matrix, matrix_gradient
