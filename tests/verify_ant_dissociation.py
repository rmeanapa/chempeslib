"""Replay adiabatic energies and Cartesian gradients from ANT 2023 revision B."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

FIXTURE = Path(__file__).with_name("data")/"ant_dissociation.json"
MODELS = {"HN2_KSW_1991": ("HN2.f", "5dcddae028789607dcbba4f154acc160d8ac390f41678ee8a0c205dab586c5e6"),
          "HBr_VTJ_2008": ("HBrpot.f", "28652b885959cc6d97d514a665a6a1cd9895377b4776b079fad1b3cd2b1e2032")}


def original(directory, model, xyz):
    """Build the unmodified release and return its public POT results in eV and eV/angstrom."""
    filename, digest = MODELS[model]
    source = (directory/filename).resolve()
    if hashlib.sha256(source.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected source for {model}")
    hn2 = model.startswith("HN2_")
    nat, ns = (3, 1) if hn2 else (2, 12)
    # HBr's wrapper converts native angstrom/eV quantities to atomic units using these release constants.
    bohr, hartree = (0.529177210544, 27.211386245981) if hn2 else (0.5291772108, 27.2113845)
    call = "call pot(e,x,g)" if hn2 else "call pot(x,ui,u,e,gui,gu,g,d)"
    program = f"""program reference
    implicit none
    integer, parameter :: n={nat}, s={ns}
    double precision :: x(3,n), e(s), g(3,n,s), ui(s),u(s,s),gui(3,n,s),gu(3,n,s,s),d(3,n,s,s)
    integer :: io
    call prepot
    do
        read(*,*,iostat=io) x
        if (io /= 0) exit
        ui=0; u=0; gui=0; gu=0
        {call}
        write(*,'(a,*(1x,es26.17e3))') 'RESULT',e,g
    enddo
end program
"""
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work/"oracle.f90").write_text(program)
        subprocess.run(["gfortran","-O0","-std=legacy","-ffixed-line-length-72",source,"oracle.f90","-o","oracle"],
                       cwd=work, check=True)
        lines = [" ".join(map(str, v.ravel()/bohr)) for v in np.asarray(xyz)]
        run = subprocess.run([work/"oracle"],cwd=work,input="\n".join(lines)+"\n",text=True,capture_output=True,check=True)
    table = np.asarray([line.split()[1:] for line in run.stdout.splitlines() if line.startswith("RESULT")], dtype=float)
    if table.shape != (len(xyz),ns*(1+3*nat)) or not np.isfinite(table).all():
        raise ValueError("Incomplete ANT results")
    return table[:,:ns]*hartree, table[:,ns:].reshape(-1,ns,nat,3)*(hartree/bohr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pot_directory", type=Path)
    args = parser.parse_args()
    for model, rows in json.loads(FIXTURE.read_text()).items():
        e,g = original(args.pot_directory, model, [r["xyz"] for r in rows])
        np.testing.assert_allclose(e, [r["energy"] for r in rows], atol=2e-10, rtol=0)
        np.testing.assert_allclose(g, [r["gradient"] for r in rows], atol=2e-8, rtol=0)
        print(f"{model}: {e.size} original energies and {g.size} Cartesian derivatives")
