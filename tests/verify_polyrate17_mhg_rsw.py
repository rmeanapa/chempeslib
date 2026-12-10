"""Replay the MHG and RSW fixtures with the independently distributed POLYRATE 17-C sources."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np


FIXTURE = Path(__file__).parent / "data" / "mhg_rsw_original_fortran.json"
BOHR_ANGSTROM = 0.529177210544
HARTREE_EV = 27.211386245981
SOURCE_DIGESTS = {
    "poten/ch3.F": "ae50d08166e63b49f4d9974119d2048e75279149e9ce2e9d02dab48eb4070c0f",
    "poten/ohcl.F": "f8da1a21e94911e6e70070f36ba90d6f91125de4f480c38d57765771344bc7c2",
    "poten/chain3.F": "51bfb1c5b99f8902138122f50a4014a8c55ce02e7ba4fd5cbec8a20d5bbea198",
    "poten/coord3.F": "a98c0d39fdc22e4c6bf3a95d0e5be670a150b2b1607c92dba6e8919ca610ad29",
    "poten/surf3.F": "4596d73ce4b47e48dc9d47acb8179687eb08dda9e20f6286c0ce217aa25ed977",
    "poten/setup3.F": "f1c0686ccac37938d82732d79dabfdb99754ed5856f8c462531f3ed6cfb705d4",
    "src/aamod.f90": "be04f94407c7e8deed5798c9aaa79991aa4c9165b5ed7f75861e559927fa47f2",
}


def original_driver(release, work, methyl):
    n = 4 if methyl else 3
    sources = [release / "poten/ch3.F"]
    if not methyl:
        # This is the unmodified module used by SURF, COORD3 and CHAIN3.
        module = re.search(r"(?ims)^\s*module potcm3\s*$.*?^\s*end module potcm3\b",
                           (release / "src/aamod.f90").read_text())
        definitions = work / "potcm3.f90"
        definitions.write_text(module.group() + "\n")
        sources = [definitions] + [release / "poten" / f for f in
                                   ("ohcl.F", "coord3.F", "chain3.F", "setup3.F", "surf3.F")]
    driver = work / "driver.f90"
    driver.write_text(f"""program polyrate_reference
    implicit none
    double precision :: x(3,{n}), energy, gradient(3,{n})
    integer :: ios
    call setup({3*n})
    do
        read(*,*,iostat=ios) x
        if (ios /= 0) exit
        call surf(energy,x,gradient,{3*n})
        write(*,'(a,*(1x,es26.17e3))') 'REF', energy{'' if methyl else ', gradient'}
    enddo
end program
""")
    exe = work / "original"
    subprocess.run(["gfortran", "-std=legacy", "-O0", *sources, driver, "-o", exe], cwd=work, check=True)
    return exe


def evaluate(exe, geometries):
    rows = [" ".join(map(str, x.ravel())) for x in geometries / BOHR_ANGSTROM]
    result = subprocess.run([exe], input="\n".join(rows) + "\n", cwd=exe.parent, text=True,
                            check=True, capture_output=True)
    outputs = [line.split()[1:] for line in result.stdout.splitlines() if line.startswith("REF ")]
    if len(outputs) != len(rows):
        raise ValueError("Original SURF did not return one result for every geometry")
    return np.asarray(outputs, dtype=float)


def verify(release):
    for relative, digest in SOURCE_DIGESTS.items():
        if hashlib.sha256((release / relative).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Different POLYRATE 17-C source at {relative}")
    for surface, points in json.loads(FIXTURE.read_text()).items():
        methyl = surface == "CH3_MHG_2006"
        xyz = np.array([point["coordinates_angstrom"] for point in points])
        with tempfile.TemporaryDirectory() as directory:
            exe = original_driver(release, Path(directory), methyl)
            raw = evaluate(exe, xyz)
            energy = raw[:, 0] * HARTREE_EV
            if methyl:
                gradient = np.empty_like(xyz)
                step = 4e-5
                for atom in range(xyz.shape[1]):
                    for axis in range(3):
                        delta = np.zeros_like(xyz[0])
                        delta[atom, axis] = step
                        a, b, c, d = [evaluate(exe, xyz + k*delta)[:, 0] * HARTREE_EV for k in (-2, -1, 1, 2)]
                        gradient[:, atom, axis] = (a - 8*b + 8*c - d) / (12*step)
            else:
                gradient = raw[:, 1:].reshape(xyz.shape) * (HARTREE_EV / BOHR_ANGSTROM)
        np.testing.assert_allclose(energy, [p["energy_ev"] for p in points], rtol=0, atol=2e-11)
        np.testing.assert_allclose(gradient, [p["gradient_ev_per_angstrom"] for p in points],
                                   rtol=0, atol=2e-6 if methyl else 5e-12)
        print(f"{surface}: {len(points)} original energies and {gradient.size} Cartesian gradient components passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("polyrate17", type=Path, help="unpacked POLYRATE 17-C root containing poten/ and src/")
    verify(parser.parse_args().polyrate17.resolve())
