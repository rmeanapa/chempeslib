"""Replay the published ethanol and N-methylacetamide Fortran forces at the frozen geometries."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile
import tempfile

import numpy as np

FIXTURE = Path(__file__).with_name("data") / "delta_pip_isomers_original.json"
SHA256 = "f8efc1c146cf4a98ede4ea8cb4d94f5bf8470acc60049a2934543201a6242b9f"
ROOT = "pippes-faddf3a8648282ff8266a4c12c980a5d06b68060"
MODELS = {"C2H6O_Ethanol_DeltaPIP_2022": "04_ethanol", "C3H7NO_NMA_DeltaPIP_2021": "05_NMA"}
ANGSTROM_PER_BOHR = 0.529177210544
EV_PER_HARTREE = 27.211386245981
ENERGY_ATOL = 2e-10
GRADIENT_ATOL = 5e-11
DRIVER = """program reference
    use pes_shell, only: pes_init, calc_ef
    implicit none
    integer, parameter :: n = {natoms}
    real :: x(n,3), energy, force(n,3)
    integer :: i, ios
    call pes_init()
    do
        read(*,*,iostat=ios) (x(i,:),i=1,n)
        if (ios /= 0) exit
        call calc_ef(x, energy, force)
        write(*,'(*(es26.17e3,1x))') energy, (-force(i,:), i=1,n)
    enddo
end program reference
"""


def replay(archive_path, compiler):
    """Compile each unchanged author evaluator separately, preserving its precision and force convention."""
    if hashlib.sha256(archive_path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the pinned pippes.tar.gz")
    records = json.loads(FIXTURE.read_text())
    with tarfile.open(archive_path) as archive:
        for model, folder in MODELS.items():
            points = records[model]["points"]
            natoms = len(records[model]["atom_order"])
            with tempfile.TemporaryDirectory() as directory:
                work = Path(directory)
                sources = ["morse.f90", "basis_dft.f90", "basis_delta.f90", "pes_shell.f90"]
                members = [f"src/{name}" for name in sources] + ["coeff/coeff_DFT.dat", "coeff/coeff_Delta.dat"]
                for member in members:
                    path = work / member
                    path.parent.mkdir(exist_ok=True)
                    with archive.extractfile(f"{ROOT}/{folder}/{member}") as source:
                        path.write_bytes(source.read())
                (work / "driver.f90").write_text(DRIVER.format(natoms=natoms))
                subprocess.run([compiler, "-O0", "-fdefault-real-8", "-fdefault-double-8", "-ffree-line-length-none",
                                *("src/" + name for name in sources), "driver.f90", "-o", "reference"], cwd=work, check=True)
                lines = [" ".join(map(str, np.ravel(p["xyz_angstrom"])/ANGSTROM_PER_BOHR)) for p in points]
                output = subprocess.run([work / "reference"], cwd=work, input="\n".join(lines)+"\n",
                                        text=True, capture_output=True, check=True)
            rows = np.loadtxt(output.stdout.splitlines())
            energies = rows[:, 0]*EV_PER_HARTREE
            gradients = rows[:, 1:].reshape(-1,natoms,3)*(EV_PER_HARTREE/ANGSTROM_PER_BOHR)
            np.testing.assert_allclose(energies, [p["energy_ev"] for p in points], rtol=0, atol=ENERGY_ATOL)
            np.testing.assert_allclose(gradients, [p["gradient_ev_per_angstrom"] for p in points], rtol=0, atol=GRADIENT_ATOL)
            print(f"{model}: {len(energies)} original energies and {gradients.size} Cartesian derivatives verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--compiler", default="gfortran")
    args = parser.parse_args()
    replay(args.archive, args.compiler)
