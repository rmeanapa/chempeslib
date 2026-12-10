"""Reproduce the bromochloromethane references with ANT 2023 revision B and LAPACK."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import tempfile

import numpy as np

FIXTURE = Path(__file__).with_name("data")/"ch2brcl_vt_2012.npz"
DIGEST = "ad6644a794493926727b5c1ca752481bf89484b7c5b2283cea8a6c2dccab57fa"
# Undo the original POT wrapper's unit conversions to recover its fitted eV and angstrom units.
ANGSTROM_PER_BOHR = 0.5291772108
EV_PER_HARTREE = 27.2113845
TOLERANCES = {"energy": 5e-11, "matrix": 5e-11, "gradient": 1e-8, "matrix_gradient": 1e-8, "coupling": 3e-8}
DRIVER = """program original
    implicit none
    double precision :: x(3,5),ui(24),u(24,24),e(24),gui(3,5,24),ug(3,5,24,24),g(3,5,24),d(3,5,24,24)
    double precision :: q(24,24), phase(24), u0(24,24), e0(24), ui0(24)
    integer :: i,j,ios
    call prepot
    open(10,file='values.bin',access='stream',form='unformatted',status='replace')
    do
        read(*,*,iostat=ios) x
        if (ios /= 0) exit
        call pot(x,ui,u,e,gui,ug,g,d,1)
        do i=1,24
            u(i,i)=ui(i)
        enddo
        if (any(u/=transpose(u))) error stop 1
        do i=1,24
            do j=1,i
                if (any(ug(:,:,i,j)/=ug(:,:,j,i))) error stop 2
            enddo
        enddo
        call packpot(x*0.5291772108d0,ui0,u0,e0,q,1)
        do i=1,24
            phase(i)=sign(1d0,q(maxloc(abs(q(:,i)),dim=1),i))
        enddo
        write(10) e, ((u(i,j),j=i,24),i=1,24), g, ((ug(:,:,i,j),j=i,24),i=1,24), &
            ((d(:,:,i,j)*phase(i)*phase(j),j=i+1,24),i=1,23)
    enddo
    close(10)
end program
"""


def replay(source, xyz):
    """Compile the pinned original separately and return energies and all energy derivatives."""
    source = Path(source).resolve()
    if hashlib.sha256(source.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Expected ANT2023_versionB/pot/BrCH2Cl-openmp.for")
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work/"driver.f90").write_text(DRIVER)
        subprocess.run(["gfortran", "-std=legacy", "-ffixed-line-length-none", "-O0", str(source),
                        "driver.f90", "-llapack", "-lblas", "-o", "original"], cwd=work, check=True)
        lines = [" ".join(map(str, np.ravel(x)/ANGSTROM_PER_BOHR)) for x in xyz]
        subprocess.run([work/"original"], cwd=work, input="\n".join(lines)+"\n", text=True, check=True)
        values = np.fromfile(work/"values.bin", dtype=np.float64).reshape(len(xyz), 9324)
    if not np.all(np.isfinite(values)):
        raise ValueError("Original returned non-finite energies or derivatives")
    e,u,g,ug,nac = np.split(values, [24,324,684,5184], axis=1)
    return dict(energy=e*EV_PER_HARTREE, matrix=u*EV_PER_HARTREE,
                gradient=g.reshape(-1,24,5,3)*(EV_PER_HARTREE/ANGSTROM_PER_BOHR),
                coupling=nac.reshape(-1,276,5,3)/ANGSTROM_PER_BOHR,
                matrix_gradient=ug.reshape(-1,300,5,3)*(EV_PER_HARTREE/ANGSTROM_PER_BOHR))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    args = parser.parse_args()
    with np.load(FIXTURE, allow_pickle=False) as fixture:
        for field, data in replay(args.source, fixture["xyz"]).items():
            np.testing.assert_allclose(data, fixture[field], atol=TOLERANCES[field], rtol=0)
            print(f"{field}: {data.size} original values verified")
