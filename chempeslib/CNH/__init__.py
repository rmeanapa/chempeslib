"""Geometry ordering helpers for the CNH system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("C", "N", "H")
SURFACES = ("CNH_Murrell_1982", "CNH_VQZANOplus_2001", "CNH_Makhnev_2018")


def intro():
    """Print the surfaces currently registered for this system."""

    print("CNH potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("CNH_Murrell_1982 and CNH_VQZANOplus_2001 both provide energy and a numerical gradient.")
    print("CNH_Makhnev_2018 describes HCN/HNC isomerization on the global 2018 MRCI surface with numerical gradients.")
    print("VQZANO+ describes HCN/HNC isomerization for 1H-12C-14N, including relativistic and adiabatic corrections.")


def check(system, surface, geometry):
    """Validate and order one geometry as C-N-H."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("CNH requires three atoms")
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError("CNH requires one carbon, one nitrogen, and one hydrogen atom")
    order = [supplied_symbols.index(symbol) for symbol in ATOM_SYMBOLS]
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in order],
        dtype=float,
    )
    rank = np.asarray([(ATOM_SYMBOLS[position], order[position]) for position in range(3)], dtype=object)
    return coordinates, rank


def reverse_order(energy, gradient, coupling, geometry, rank_ordered):
    """Restore Cartesian tensors to the caller's atom ordering."""

    del geometry
    inverse = np.argsort(np.asarray(rank_ordered[:, 1], dtype=int))
    return energy, gradient[:, inverse, :], coupling[:, :, inverse, :]


def reverse_order_dpem(matrix, matrix_gradient, geometry, rank_ordered):
    """Restore diabatic Cartesian tensors to the caller's atom ordering."""

    del geometry
    inverse = np.argsort(np.asarray(rank_ordered[:, 1], dtype=int))
    return matrix, matrix_gradient[:, :, inverse, :]
