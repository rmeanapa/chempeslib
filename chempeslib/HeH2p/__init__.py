"""Geometry ordering helpers for the HeH2p system."""

from collections import Counter

import numpy as np


ATOM_SYMBOLS = ("H", "H", "He")
SURFACES = (
    "HeH2p_ADT_2023_DPEM",
    "HeH2p_DIM_1976",
    "HeH2p_MTJS_1987",
    "HeH2p_FCI_RKHS_2019",
    "HeH2p_MRCIQ_LR_RKHS_2019",
    "HeH2p_MP2_RKHS_2023",
)


def intro():
    """Print the surfaces currently registered for this system."""

    print("HeH2p potential energy surfaces: {}".format(", ".join(SURFACES)))


def intro_detail():
    """Print the detailed surface list for this system."""

    print("HeH2p_ADT_2023_DPEM: four-state diabatic potential matrix, energies in eV.")
    print(
        "HeH2p_DIM_1976: single-state diatomics-in-molecules surface with "
        "analytic gradients. W. N. Whitton and P. J. Kurtz, J. Chem. Phys. "
        "64, 3624 (1976).\n"
        "HeH2p_MTJS_1987: single-state Carter-Murrell-Sorbie many-body "
        "surface; energy only. T. Joseph and N. Sathyamurthy, J. Chem. "
        "Phys. 86, 704 (1987).\n"
        "HeH2p_FCI_RKHS_2019 and HeH2p_MRCIQ_LR_RKHS_2019: full-dimensional "
        "RKHS surfaces at the FCI and MRCI+Q levels, respectively; energy and "
        "numerical gradient. D. Koner et al., Phys. Chem. Chem. Phys. 21, "
        "24976 (2019).\n"
        "HeH2p_MP2_RKHS_2023: MP2/aug-cc-pVTZ RKHS surface; energy and "
        "numerical gradient. L. I. Vazquez-Salazar and M. Meuwly, Zenodo "
        "10.5281/zenodo.10358206 (2023)."
    )


def check(system, surface, geometry):
    """Validate and reorder one geometry into the system's canonical order."""

    del system, surface
    if len(geometry) != len(ATOM_SYMBOLS):
        raise ValueError("HeH2p requires {} atoms".format(len(ATOM_SYMBOLS)))
    supplied_symbols = tuple(str(atom[0]) for atom in geometry)
    if Counter(supplied_symbols) != Counter(ATOM_SYMBOLS):
        raise ValueError(
            "HeH2p requires atoms {}".format(", ".join(ATOM_SYMBOLS))
        )
    available = {}
    for index, symbol in enumerate(supplied_symbols):
        available.setdefault(symbol, []).append(index)
    ordered_indices = [available[symbol].pop(0) for symbol in ATOM_SYMBOLS]
    coordinates = np.asarray(
        [[float(value) for value in geometry[index][1:4]] for index in ordered_indices],
        dtype=float,
    )
    rank = np.asarray(
        [(ATOM_SYMBOLS[index], original) for index, original in enumerate(ordered_indices)],
        dtype=object,
    )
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
