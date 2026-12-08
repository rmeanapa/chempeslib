"""Geometry helpers for the two-state H2S+ diabatic surface."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("S", "H", "H")
SURFACES = ("H2Sp_2QApp_NN_2025_DPEM",)


def intro():
    """Print the available H2S+ potential energy surfaces."""

    print("H2S+ potential energy surfaces: H2Sp_2QApp_NN_2025_DPEM (U/UG)")


def intro_detail():
    """Print the scientific scope of the H2S+ diabatic model."""

    print(
        "H2Sp_2QApp_NN_2025_DPEM: two-state neural-network diabatic "
        "Hamiltonian for H2S+ photodissociation; matrix and numerical "
        "matrix gradient. J. Phys. Chem. A (2025), "
        "doi:10.1021/acs.jpca.5c00013."
    )


def check(system, surface, geometry):
    """Validate H2S+ and order it as S-H-H without permuting equivalent H atoms."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown H2S+ surface: {}".format(surface))
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("H2S+ requires three atoms")
    symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("H2S+ requires one S atom and two H atoms")
    indexed = list(enumerate(geometry))
    ordered = sorted(indexed, key=lambda item: 0 if str(item[1][0]) == "S" else 1)
    coordinates = np.asarray(
        [[float(value) for value in atom[1:4]] for _, atom in ordered],
        dtype=float,
    )
    rank = np.asarray([(str(atom[0]), original) for original, atom in ordered], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore adiabatic derivatives to the caller's atom order."""

    del geometry
    reordered_gradient = np.zeros_like(gradient)
    reordered_coupling = np.zeros_like(coupling)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, int(original), :] = gradient[:, ordered, :]
        reordered_coupling[:, :, int(original), :] = coupling[:, :, ordered, :]
    return energy, reordered_gradient, reordered_coupling


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic derivatives to the caller's atom order."""

    del geometry
    reordered_gradient = np.zeros_like(matrix_gradient)
    for ordered, (_, original) in enumerate(rank_ordered):
        reordered_gradient[:, :, int(original), :] = matrix_gradient[:, :, ordered, :]
    return matrix, reordered_gradient
