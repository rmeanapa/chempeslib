"""Replay the released H5O2+ PES110K Fortran energy and analytic gradient."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import zipfile

import numpy as np

FIXTURE = Path(__file__).with_name("data") / "h5o2p_pes110k_original.json"
SHA256 = "5cf51b7e0567cd7ef2b8784ea06932426f2807f0667d7c87dbac2019e093b9a1"
ANGSTROM_PER_BOHR = 0.529177210544
EV_PER_HARTREE = 27.211386245981
# Covers compiler rounding in the 8717-term contraction and its derivatives.
ENERGY_ATOL, GRADIENT_ATOL = 2e-7, 2e-7
DRIVER = """program reference
    use pes_shell, only: pes_init, f, g
    implicit none
    real(8) :: x(21)
    integer :: ios
    call pes_init()
    do
        read(*,*,iostat=ios) x
        if (ios /= 0) exit
        write(*,'(22(es26.17e3,1x))') f(x), g(x)
    enddo
end program reference
"""


def replay(archive, xyz, compiler="ifx", release_objects=False):
    """Evaluate the author's f and g in O,O,H,H,H,H,H order using the requested compiler."""
    if hashlib.sha256(Path(archive).read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the pinned QM-22 PES110K.zip archive")
    sources = ["DDbemsa_7rev.f90", "pes_shell.f90"]
    objects = ["DDbemsa_7rev.o", "pes_shell.o", "bemsa.mod", "pes_shell.mod"]
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        with zipfile.ZipFile(archive) as release:
            for name in ["coeff_pes110k.dat", *(objects if release_objects else sources)]:
                (work / name).write_bytes(release.read("PES110K/" + name))
        (work / "driver.f90").write_text(DRIVER)
        if release_objects:
            command = [compiler, "-r8", "-qmkl=sequential", *objects[:2]]
        elif Path(compiler).name.startswith("gfortran"):
            command = [compiler, "-O0", "-fdefault-real-8", "-fdefault-double-8", *sources]
        else:
            command = [compiler, "-O0", "-r8", *sources]
        subprocess.run([*command, "driver.f90", "-o", "reference"], cwd=work, check=True)
        lines = [" ".join(map(str, np.ravel(x) / ANGSTROM_PER_BOHR)) for x in xyz]
        output = subprocess.run([work / "reference"], cwd=work, input="\n".join(lines)+"\n",
                                text=True, capture_output=True, check=True).stdout
    rows = np.loadtxt(output.splitlines(), ndmin=2)
    if rows.shape != (len(xyz), 22) or not np.isfinite(rows).all():
        raise ValueError("Incomplete original PES110K output")
    return rows[:, 0]*EV_PER_HARTREE, rows[:, 1:].reshape(-1,7,3)*(EV_PER_HARTREE/ANGSTROM_PER_BOHR)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--compiler", default="ifx")
    parser.add_argument("--release-objects", action="store_true", help="link the authors' Intel Linux x86-64 objects")
    args = parser.parse_args()
    points = json.loads(FIXTURE.read_text())
    energies, gradients = replay(args.archive, [p["xyz_angstrom"] for p in points], args.compiler, args.release_objects)
    np.testing.assert_allclose(energies, [p["energy_ev"] for p in points], rtol=0, atol=ENERGY_ATOL)
    np.testing.assert_allclose(gradients, [p["gradient_ev_per_angstrom"] for p in points], rtol=0, atol=GRADIENT_ATOL)
    print(f"Verified {len(points)} original energies and {gradients.size} Cartesian derivatives.")
