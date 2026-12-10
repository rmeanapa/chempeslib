"""Replay global HCN/HNC energies and five-point gradients using the original ACS supplement."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

import numpy as np

FIXTURE = Path(__file__).parent / "data/cnh_makhnev_2018.json"
SHA256 = "0810e12d7c82349ffd6324c1ed0ae6b8742803f4484b7c87860149ca03598160"
BOHR = 0.529177210544
HARTREE = 27.211386245981
STEP = 4e-5


def reference_values(archive, xyz):
    """Call the unmodified DPOTV for the same 1H-12C-14N masses and Cartesian geometries."""
    if hashlib.sha256(archive.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the original jp7b10483_si_004.zip")
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        with ZipFile(archive) as release:
            for name in ("VQZANO+direct.f", "subwifin_rel.f90", "pot.fit", "pot.fit.bodc", "pot.fit.bodcc",
                         "pot.fit.bodcd", "pot.fit.mvd1", "pot.fit.QED"):
                (work / name).write_bytes(release.read("poten.151216/"+name))
        (work / "driver.f90").write_text("""program oracle
    implicit none
    double precision :: masses(3), x(3,3), axis(3), to_center(3), cn, radius, cosine, v
    integer :: io
    common /mass/ masses
    masses = [1.007825032d0, 12d0, 14.003074d0]
    do
        read(*,*,iostat=io) x
        if (io /= 0) exit
        axis = x(:,2)-x(:,1)
        to_center = x(:,1)+axis*masses(3)/(masses(2)+masses(3))-x(:,3)
        cn = norm2(axis)
        radius = norm2(to_center)
        cosine = max(-1d0,min(1d0,dot_product(axis,to_center)/(cn*radius)))
        call dpotv(v,cn,radius,cosine)
        write(*,'(a,es26.17e3)') 'REF ',v
    enddo
end program
""")
        subprocess.run(["gfortran", "-std=legacy", "-O0", "-ffixed-line-length-none", "VQZANO+direct.f",
                        "subwifin_rel.f90", "driver.f90", "-o", "original"], cwd=work, check=True)
        def energies(points):
            lines = [" ".join(map(str, row.ravel()/BOHR)) for row in points]
            proc = subprocess.run([work / "original"], cwd=work, input="\n".join(lines)+"\n", text=True,
                                  capture_output=True, check=True)
            values = [float(line[4:])*HARTREE for line in proc.stdout.splitlines() if line.startswith("REF ")]
            if len(values) != len(lines) or not np.all(np.isfinite(values)):
                raise ValueError("Nonfinite or missing original DPOTV energy")
            return np.asarray(values)
        energy = energies(xyz)
        gradient = np.empty_like(xyz)
        for i in range(9):
            shift = np.zeros((3, 3))
            shift.flat[i] = STEP
            a, b, c, d = (energies(xyz + k*shift) for k in (-2,-1,1,2))
            gradient.reshape(-1, 9)[:, i] = (a-8*b+8*c-d)/(12*STEP)
        return energy, gradient


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    records = json.loads(FIXTURE.read_text())
    e, g = reference_values(parser.parse_args().archive, np.array([r["xyz_angstrom"] for r in records]))
    np.testing.assert_allclose(e, [r["energy_ev"] for r in records], atol=5e-11, rtol=0)
    np.testing.assert_allclose(g, [r["gradient_ev_per_angstrom"] for r in records], atol=5e-7, rtol=0)
    print(f"Replayed {len(e)} original energies and {g.size} finite-difference gradient components.")
