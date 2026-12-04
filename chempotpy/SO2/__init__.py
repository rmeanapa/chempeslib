"""Geometry ordering for the three released sulfur-dioxide surfaces."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("S", "O", "O")
SURFACES = (
    "SO2_X_CCSDTF12_2016",
    "SO2_X_MRCIF12_2016",
    "SO2_C_MRCIF12_2016",
)


def intro():
    """Print the registered SO2 surfaces."""

    print("SO2 potential energy surfaces: " + ", ".join(SURFACES))


def intro_detail():
    """Print detailed SO2 surface descriptions."""

    print(
        "SO2_X_CCSDTF12_2016: ground X-state CCSD(T)-F12a surface; energy only.\n"
        "SO2_X_MRCIF12_2016: ground X-state MRCISD-F12a+Q surface; energy only.\n"
        "SO2_C_MRCIF12_2016: excited C(1B2)/2A-prime MRCISD-F12a+Q surface; energy only.\n"
        "J. Klos et al., J. Chem. Phys. 144, 174301 (2016)."
    )


def check(system, surface, geometry):
    """Validate and reorder one SO2 geometry into S-O-O order."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown SO2 surface: {}".format(surface))
    if len(geometry) != 3 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("SO2 requires one S and two O atoms")
    symbols = [str(atom[0]) for atom in geometry]
    sulfur = symbols.index("S")
    oxygens = [i for i, symbol in enumerate(symbols) if symbol == "O"]
    ordered = [sulfur] + oxygens
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in ordered]
    )
    rank = np.asarray([(ATOM_SYMBOLS[i], original) for i, original in enumerate(ordered)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore derivatives to the caller atom order."""

    del geometry
    reordered_gradient = np.zeros_like(gradient)
    reordered_coupling = np.zeros_like(coupling)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, int(original), :] = gradient[:, ordered, :]
        reordered_coupling[:, :, int(original), :] = coupling[:, :, ordered, :]
    return energy, reordered_gradient, reordered_coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic derivatives to the caller atom order."""

    del geometry
    reordered = np.zeros_like(matrix_gradient)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered[:, :, int(original), :] = matrix_gradient[:, :, ordered, :]
    return matrix, reordered
