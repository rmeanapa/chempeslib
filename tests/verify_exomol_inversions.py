"""Replay the released TROVE inversion potentials and differentiate their original energies."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

FIXTURE = Path(__file__).with_name("data") / "exomol_inversions_original.json"
# PES files in the TROVE revision d7ad47c5cbbc6409372e52e88bf18391aaec1f8b.
FILES = {
    "H2O2_APTY_2016": ("apty.inp", "9f97fa95d09abebb7cd363a7f93d78b62ba053ccff3413c1075b8d5f9ba291bb",
                       "pot_abcd.f90", "f9689b31b893819abd8e7e077a2d274d466570418e9edbc3f0535a127ed6b837"),
    "H3Op_eXeL_2020": ("exel.inp", "33b0722d9a995ea8c0756d3921c3cf472f6a5ad088bea385812d1958544cd7b1",
                       "pot_xy3.f90", "142ddeea872086d2c4e58315732677e8a9fcf67779f4434b568b82cc8b65c5c5"),
}
EV_PER_CM = 6.62607015e-34 * 299792458 * 100 / 1.602176634e-19


def internal_coordinates(name, x):
    """Build the release bond lengths (angstrom), angles and torsion (radians) independently."""
    def angle(a, b):
        return np.arctan2(np.linalg.norm(np.cross(a,b)), np.dot(a,b))

    if name.startswith("H2O2"):
        a, b, c = x[0]-x[1], x[2]-x[1], x[3]-x[2]
        return [np.linalg.norm(b), np.linalg.norm(a), np.linalg.norm(c), angle(a,b), angle(c,-b),
                angle(np.cross(a,b), np.cross(c,b))]
    a, b, c = x[1:]-x[0]
    # TROVE's seven-coordinate convention accepts three valence angles and a redundant torsion.
    return [*np.linalg.norm([a,b,c], axis=1), angle(a,b), angle(a,c), angle(b,c), 0.0]


def original_values(model, directory, geometries, fc="gfortran"):
    """Compile the original function bodies verbatim with their kind and molecule metadata."""
    deck, deck_sha, source, source_sha = FILES[model]
    for filename, sha in [(deck, deck_sha), (source, source_sha)]:
        if hashlib.sha256((directory/filename).read_bytes()).hexdigest() != sha:
            raise ValueError(f"Unexpected revision of {filename}")
    peroxide = model.startswith("H2O2")
    count, n = (166, 6) if peroxide else (307, 7)
    names = ["MLpoten_h2o2_koput_unique"] if peroxide else ["MLpoten_xy3_morbid_11", "poten_xy3_morbid_10"]
    text = (directory/source).read_text()
    bodies = [re.search(rf"^ *function {name}\(.*?end function {name}\b", text, re.M|re.S|re.I)[0] for name in names]
    header = """module original
    implicit none
    integer, parameter :: ik=kind(1), ark=kind(1d0), verbose=0, out=6
    real(ark), parameter :: pi=acos(-1.0_ark), small_=epsilon(pi)
    type molecule
        integer :: parmax, ndihedrals, pot_ind(6,307)
        character(20) :: coords_transform='R-S-DELTA'
    end type
    type(molecule) :: molec
    contains
"""
    fields = "label, molec%pot_ind(:,i), flag, coef(i)" if peroxide else "label, flag, coef(i)"
    driver = f"""program reference
    use original
    implicit none
    integer :: i, ios, flag
    real(ark) :: q({n}), xyz(4,3)=0, coef({count})
    character(512) :: line, label
    open(12,file='model.inp',status='old')
    do
        read(12,'(a)') line
        if (trim(adjustl(line))=='POTEN') exit
    enddo
    do i=1,3
        read(12,'(a)') line
    enddo
    do i=1,{count}
        read(12,*) {fields}
    enddo
    close(12)
    molec%parmax={count}
    molec%ndihedrals=1
    do
        read(*,*,iostat=ios) q
        if (ios/=0) exit
        write(*,'(es26.17e3)') {names[0]}({n},4,q,xyz,coef)
    enddo
end program
"""
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work/"model.inp").write_bytes((directory/deck).read_bytes())
        (work/"reference.f90").write_text(header+"\n".join(bodies)+"\nend module\n"+driver)
        subprocess.run([fc, "-O0", "reference.f90", "-o", "reference"], cwd=work, check=True)
        lines = [" ".join(map(str, internal_coordinates(model,x))) for x in geometries]
        raw = subprocess.run([work/"reference"], cwd=work, input="\n".join(lines)+"\n",
                             text=True, capture_output=True, check=True)
        return np.loadtxt(raw.stdout.splitlines(), ndmin=1)*EV_PER_CM


def reference_results(model, directory, points, fc="gfortran", evaluator=original_values):
    """Five-point differences of original energies independently check every Cartesian derivative."""
    step = 2e-4
    coords = [np.asarray(point["xyz_angstrom"]) for point in points]
    displaced = []
    for x in coords:
        for i in range(x.size):
            delta = np.zeros_like(x)
            delta.flat[i] = step
            displaced.extend(x+m*delta for m in (-2,-1,1,2))
    vals = evaluator(model, directory, coords+displaced, fc)
    low2, low, high, high2 = vals[len(coords):].reshape(-1,4).T
    return vals[:len(coords)], ((low2-8*low+8*high-high2)/(12*step)).reshape(-1,4,3)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory containing both original TROVE decks and source units")
    parser.add_argument("--compiler", default="gfortran")
    args = parser.parse_args()
    for key, points in json.loads(FIXTURE.read_text()).items():
        energies, gradients = reference_results(key, args.directory, points, args.compiler)
        np.testing.assert_allclose(energies, [p["energy_ev"] for p in points], rtol=0, atol=1e-10)
        np.testing.assert_allclose(gradients, [p["gradient_ev_per_angstrom"] for p in points], rtol=0, atol=1e-8)
        print(f"{key}: verified {len(points)} energies and {gradients.size} independently differenced components")
