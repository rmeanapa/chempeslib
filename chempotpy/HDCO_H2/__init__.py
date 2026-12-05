"""Geometry contract for the rigid HDCO--H2 angular-expansion surface."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("C", "O", "H", "D", "H", "H")
SURFACES = ("HDCO_H2_VLM_2026",)


def intro():
    """Print the registered HDCO--H2 surface."""

    print("HDCO_H2 potential energy surfaces: HDCO_H2_VLM_2026 (energy)")


def intro_detail():
    """Describe the rigid-rotor HDCO--H2 interaction."""

    print(
        "HDCO_H2_VLM_2026: 193-term rigid-rotor angular expansion; energy "
        "only. P. Pirlot Jankowiak et al., Astron. Astrophys. (2026), "
        "doi:10.1051/0004-6361/202660504."
    )


def check(system, surface, geometry):
    """Validate and order C, O, H, D, H, H for the rigid-rotor evaluator."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown HDCO_H2 surface: {}".format(surface))
    if len(geometry) != 6 or Counter(str(atom[0]) for atom in geometry) != Counter(ATOM_SYMBOLS):
        raise ValueError("HDCO_H2 requires C, O, three H atoms, and one D atom")
    remaining_h = [index for index, atom in enumerate(geometry) if str(atom[0]) == "H"]
    carbon = next(index for index, atom in enumerate(geometry) if str(atom[0]) == "C")
    oxygen = next(index for index, atom in enumerate(geometry) if str(atom[0]) == "O")
    deuterium = next(index for index, atom in enumerate(geometry) if str(atom[0]) == "D")
    distances_to_carbon = [
        np.linalg.norm(np.asarray(geometry[index][1:4], dtype=float)-np.asarray(geometry[carbon][1:4], dtype=float))
        for index in remaining_h
    ]
    top_h = remaining_h[int(np.argmin(distances_to_carbon))]
    rotor_h = [index for index in remaining_h if index != top_h]
    order = [carbon, oxygen, top_h, deuterium, *rotor_h]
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
