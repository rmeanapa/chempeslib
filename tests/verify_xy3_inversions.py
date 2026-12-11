"""Replay BYTe, CoYuTe and SAlTY with the original TROVE Fortran functions and input decks."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tests.verify_exomol_inversions import EV_PER_CM, internal_coordinates, reference_results

FIXTURE = Path(__file__).with_name("data") / "xy3_inversions_original.json"
# Deck, source and checksums are independent of the build-time parameter generator.
FILES = {
    "PH3_SAlTY_2015": ("salty.inp", "51a564ad19a9a9c0011e545f7855a75c6367a9f3d688cab79beb74d1caf6bc67",
                       "pot_xy3.f90", "142ddeea872086d2c4e58315732677e8a9fcf67779f4434b568b82cc8b65c5c5"),
    "NH3_BYTe_2011": ("byte-release.inp", "302aaba10cb0805b1fb199f6d9f124e463d7dd90c4928a6094a25bb68caf66dd",
                      "pot_xy3.f90", "142ddeea872086d2c4e58315732677e8a9fcf67779f4434b568b82cc8b65c5c5"),
    "NH3_CoYuTe_2019": ("coyute.inp", "1e53795754077029b4ae628fbcbe073ec7a7e84edd2272a965b879d545421e07",
                        "roman.f90", "2e59ccef3a56fc1b3d62bda685d1aaef2423332a4cfc3ceca588a5b85cbd629b"),
}


def original_xy3(model, directory, geometries, fc):
    """Link the unedited release functions to a minimal TROVE metadata and coordinate driver."""
    deck, deck_sha, source, source_sha = FILES[model]
    for name, checksum in [(deck, deck_sha), (source, source_sha)]:
        if hashlib.sha256((directory/name).read_bytes()).hexdigest() != checksum:
            raise ValueError(f"Unexpected revision of {name}")
    corrected = model == "NH3_CoYuTe_2019"
    entry = "MLpoten_xy3_morbid_Roman_10" if corrected else "MLpoten_xy3_morbid_10"
    src = (directory/source).read_text()
    functions = [re.search(rf"^ *function {name}\(.*?end function {name}\b", src, re.M | re.I | re.S)[0]
                 for name in ("ML_MEP_OH3P", "poten_xy3_morbid_10", entry)]
    header = """module original
    implicit none
    integer, parameter :: ik=kind(1), ark=kind(1d0), out=6, verbose=0
    real(ark), parameter :: pi=acos(-1.0_ark), small_=epsilon(pi)
    type molecule
        integer :: ndihedrals=1
        character(24) :: coords_transform='R-S-DELTA', potentype=''
        real(ark) :: req(3), alphaeq(3), specparam(3), mep_params(7)
    end type
    type(molecule) :: molec
    contains
"""
    driver = f"""program reference
    use original
    implicit none
    real(ark) :: q(7), xyz(4,3)=0
    real(ark), allocatable :: coeff(:)
    integer :: io, flag, i, n
    character(512) :: line, label
    open(12,file='model.inp',status='old')
    call seek('EQUILIBRIUM')
    do i=1,3
        read(12,*) label,flag,molec%req(i)
    enddo
    do i=1,3
        read(12,*) label,flag,molec%alphaeq(i)
    enddo
    molec%alphaeq=molec%alphaeq*pi/180
    call seek('SPECPARAM')
    do i=1,3
        read(12,*) label,flag,molec%specparam(i)
    enddo
    call seek('POTEN')
    read(12,*) label,n
    read(12,*) label,molec%potentype
    read(12,'(a)') line
    allocate(coeff(n))
    do i=1,n
        read(12,*) label,flag,coeff(i)
    enddo
    close(12)
    do
        read(*,*,iostat=io) q
        if (io/=0) exit
        write(*,'(es26.17e3)') {entry}(7,4,q,xyz,coeff)
    enddo
    contains
    subroutine seek(field)
        character(*) :: field
        do
            read(12,'(a)') line
            if(trim(adjustl(line))==field) return
        enddo
    end subroutine
end program
"""
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work/"model.inp").write_bytes((directory/deck).read_bytes())
        (work/"reference.f90").write_text(header+"\n".join(functions)+"\nend module\n"+driver)
        subprocess.run([fc, "-O0", "-ffree-line-length-none", "reference.f90", "-o", "reference"], cwd=work, check=True)
        points = [" ".join(map(str, internal_coordinates(model, x))) for x in geometries]
        result = subprocess.run([work/"reference"], input="\n".join(points)+"\n", cwd=work,
                                text=True, capture_output=True, check=True)
        return EV_PER_CM * np.loadtxt(result.stdout.splitlines(), ndmin=1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory containing the five pinned author files")
    parser.add_argument("--compiler", default="gfortran")
    args = parser.parse_args()
    for model, points in json.loads(FIXTURE.read_text()).items():
        energies, gradients = reference_results(model, args.directory, points, args.compiler, original_xy3)
        np.testing.assert_allclose(energies, [p["energy_ev"] for p in points], rtol=0, atol=1e-11)
        np.testing.assert_allclose(gradients, [p["gradient_ev_per_angstrom"] for p in points], rtol=0, atol=1e-8)
        print(f"{model}: verified {len(points)} energies and {gradients.size} Cartesian components")
