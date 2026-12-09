"""Geometry ordering for rigid-water cluster interaction energies."""

import numpy as np

from chempeslib.core.python.geometry import reverse_order, reverse_order_dpem


SURFACES = ("WaterCluster_CCpol23_2014",)
DEFAULT_ATOM_SYMBOLS = ("O", "H", "H")*2


def intro():
    """List available water-cluster surfaces."""

    print("WaterCluster_CCpol23_2014: CCpol23+ rigid-water interaction energy")


def intro_detail():
    """Describe the Cartesian labels and physical scope of the release."""

    print("CCpol23+ (Góra et al., 2014) for 2–1000 rigid water monomers; O,H,H per monomer. Energy and numerical Cartesian gradients.")


def check(system, surface, geometry):
    """Group O,H,H triples, recovering monomer assignments for arbitrarily ordered labels."""

    del system
    if surface not in SURFACES:
        raise ValueError("unknown water-cluster surface: {}".format(surface))
    symbols = [str(atom[0]) for atom in geometry]
    count = symbols.count("O")
    if not 2 <= count <= 1000 or symbols.count("H") != 2*count or len(symbols) != 3*count:
        raise ValueError("CCpol23+ requires 2–1000 water molecules with two H atoms per O")
    xyz = np.asarray([atom[1:4] for atom in geometry], dtype=float)
    if xyz.shape != (len(symbols), 3) or not np.all(np.isfinite(xyz)):
        raise ValueError("CCpol23+ requires finite three-dimensional coordinates")
    order = list(range(len(symbols)))
    if symbols != ["O", "H", "H"]*count:
        oxygen = np.flatnonzero(np.array(symbols) == "O")
        hydrogen = np.flatnonzero(np.array(symbols) == "H")
        groups = [[] for _ in oxygen]
        for index in hydrogen:
            distances = np.linalg.norm(xyz[oxygen]-xyz[index], axis=1)
            closest = int(np.argmin(distances))
            if np.count_nonzero(np.abs(distances-distances[closest]) < 1e-10) > 1:
                raise ValueError("ambiguous hydrogen assignment; supply O,H,H for each monomer")
            groups[closest].append(index)
        if any(len(group) != 2 for group in groups):
            raise ValueError("ambiguous water connectivity; supply O,H,H for each monomer")
        order = [i for o, h in zip(oxygen, groups) for i in (o, *h)]
    ordered = xyz[order]
    waters = ordered.reshape(count, 3, 3)
    oh1 = waters[:, 1]-waters[:, 0]
    oh2 = waters[:, 2]-waters[:, 0]
    if np.any(np.linalg.norm(np.cross(oh1, oh2), axis=1) < 1e-12):
        raise ValueError("each water requires two noncollinear O–H vectors")
    rank = np.asarray([(symbols[i], i) for i in order], dtype=object)
    return ordered, rank


__all__ = ["DEFAULT_ATOM_SYMBOLS", "SURFACES", "check", "intro", "intro_detail", "reverse_order", "reverse_order_dpem"]
