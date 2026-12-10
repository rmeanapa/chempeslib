"""Replay energies and the authors' analytic pair derivatives from the IIT Kanpur LiHF_AP.f release."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

FIXTURE = Path(__file__).parent / "data/lifh_ap_iitk.json"
SHA256 = "09b79002ca5f7c69bcf80d0e1335748d88436eea6d978ffbb030943024a10f54"
BOHR = 0.529177210544
HARTREE = 27.211386245981


def reference_values(source, xyz):
    """Compare through the published wrapper and recover the gradient from its original kernels."""
    if hashlib.sha256(source.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the original IIT Kanpur LiHF_AP.f")
    pairs = [(0, 1), (1, 2), (0, 2)]
    delta = np.array([xyz[:, i]-xyz[:, j] for i, j in pairs]).transpose(1, 0, 2)
    radii = np.linalg.norm(delta, axis=2)
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / "driver.f90").write_text("""program oracle
    implicit none
    double precision :: r(3), energy, v, grad(3), pair_energy, pair_slope
    integer :: io
    do
        read(*,*,iostat=io) r
        if (io /= 0) exit
        call LiHF_AP_pes(r([1,3,2]),energy)
        call LIFH7_LiHF_AP(r(1),r(2),r(3),v,grad)
        call LIF_LiHF_AP(r(1),pair_energy,pair_slope)
        grad(1) = grad(1)+pair_slope
        call FH_LiHF_AP(r(2),pair_energy,pair_slope)
        grad(2) = grad(2)+pair_slope
        call LIH_LiHF_AP(r(3),pair_energy,pair_slope)
        grad(3) = grad(3)+pair_slope
        write(*,'(4es26.17e3)') energy, grad
    enddo
end program
""")
        subprocess.run(["gfortran", "-O0", "-std=legacy", "-ffixed-line-length-none", source.resolve(),
                        "driver.f90", "-o", "original"], cwd=work, check=True)
        lines = [" ".join(map(str,row/BOHR)) for row in radii]
        result = subprocess.run([work / "original"], cwd=work, input="\n".join(lines)+"\n", text=True,
                                capture_output=True, check=True)
    rows = np.loadtxt(result.stdout.splitlines(), ndmin=2)
    if rows.shape != (len(xyz), 4) or not np.all(np.isfinite(rows)):
        raise ValueError("Unexpected original AP results")
    gradient = np.zeros_like(xyz)
    for k, (i, j) in enumerate(pairs):
        derivative = delta[:,k]*(rows[:,k+1]/radii[:,k])[:,None]*(HARTREE/BOHR)
        gradient[:,i] += derivative
        gradient[:,j] -= derivative
    return rows[:,0]*HARTREE, gradient


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    records = json.loads(FIXTURE.read_text())
    energy, grad = reference_values(parser.parse_args().source, np.array([r["xyz_angstrom"] for r in records]))
    np.testing.assert_allclose(energy, [r["energy_ev"] for r in records], atol=5e-11, rtol=0)
    np.testing.assert_allclose(grad, [r["gradient_ev_per_angstrom"] for r in records], atol=5e-10, rtol=0)
    print(f"Replayed {len(energy)} original energies and {grad.size} analytic Cartesian gradient components.")
