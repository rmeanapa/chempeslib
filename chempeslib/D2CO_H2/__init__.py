"""Geometry contract for the rigid D2CO--H2 angular-expansion surface."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("C", "O", "D", "D", "H", "H")
SURFACES = ("D2CO_H2_VLM_2026",)


def intro():
    """Print the registered D2CO--H2 surface."""

    print("D2CO_H2 potential energy surfaces: D2CO_H2_VLM_2026 (energy)")


def intro_detail():
    """Describe the rigid-rotor D2CO--H2 interaction."""

    print(
        "D2CO_H2_VLM_2026: 146-term rigid-rotor angular expansion; energy "
        "only. P. Pirlot Jankowiak et al., Astron. Astrophys. (2026), "
        "doi:10.1051/0004-6361/202660504."
    )


def check(system, surface, geometry):
    """Validate and order C, O, D, D, H, H for the rigid-rotor evaluator."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown D2CO_H2 surface: {}".format(surface))
    if len(geometry) != 6 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("D2CO_H2 requires C, O, two D atoms, and two H atoms")
    carbon = next(index for index, atom in enumerate(geometry) if str(atom[0]) == "C")
    oxygen = next(index for index, atom in enumerate(geometry) if str(atom[0]) == "O")
    deuterium = [index for index, atom in enumerate(geometry) if str(atom[0]) == "D"]
    hydrogen = [index for index, atom in enumerate(geometry) if str(atom[0]) == "H"]
    order = [carbon, oxygen, *deuterium, *hydrogen]
    coordinates = np.asarray([[float(value) for value in geometry[index][1:4]] for index in order])
    rank = np.asarray([(str(geometry[index][0]), index) for index in order], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore derivatives to the caller atom order."""

    reordered_gradient = np.zeros_like(gradient)
    reordered_coupling = np.zeros_like(coupling)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, int(original), :] = gradient[:, ordered, :]
        reordered_coupling[:, :, int(original), :] = coupling[:, :, ordered, :]
    return energy, reordered_gradient, reordered_coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic derivatives to the caller atom order."""

    reordered_gradient = np.zeros_like(matrix_gradient)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, :, int(original), :] = matrix_gradient[:, :, ordered, :]
    return matrix, reordered_gradient
