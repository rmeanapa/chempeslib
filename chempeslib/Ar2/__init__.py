"""Validate and order Cartesian geometries for the Ar2 surfaces."""

import numpy as np


def intro():
    """Print the callable argon-dimer surface."""

    print("Ar2_Buckingham_1938: Buckingham exponential-six potential (P/G)")


def intro_detail():
    """Print the scientific scope of the argon-dimer surface."""

    print(
        "Ar2_Buckingham_1938 implements the published 1938 Ar--Ar "
        "exponential-six pair potential with analytic Cartesian gradients."
    )


def check(system, surface, geom):
    """Return a two-argon Cartesian array without reordering equivalent atoms."""

    del system, surface
    if len(geom) != 2 or any(atom[0] != "Ar" for atom in geom):
        raise ValueError("Ar2 requires exactly two Ar atoms")
    coordinates = np.asarray([atom[1:4] for atom in geom], dtype=float)
    rank = np.asarray([[atom[0], index, *atom[1:4]] for index, atom in enumerate(geom)], dtype=object)
    return coordinates, rank


def reverse_order(v, g, d, geom, rank_ordered):
    """Return PES outputs because the two equivalent atoms retain their input order."""

    del geom, rank_ordered
    return v, g, d


def reverse_order_dpem(u, ug, geom, rank_ordered):
    """Return diabatic outputs because the two equivalent atoms retain their input order."""

    del geom, rank_ordered
    return u, ug
