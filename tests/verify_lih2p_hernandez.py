"""Replay the six printed Fortran listings against the stored LiH2+ energy and gradient references."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np

FIXTURE = Path(__file__).with_name("data") / "lih2p_hernandez_original.json"
PDF_SHA = "a0d6c89490c53e1080f3c4dd76f93a1408100063ef273c5d7cb474d7b4ff772b"
BOHR_ANGSTROM = 0.529177210544
HARTREE_EV = 27.211386245981


def original_listings(pdf):
    """Extract the original listing with a general PDF reader independent of the parameter importer."""
    from pypdf import PdfReader

    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("Unexpected revision of the LiH2+ supplement")
    pages = PdfReader(pdf).pages
    sources = []
    for first, last in ((20,25), (25,32), (32,37), (37,43), (43,48), (48,54)):
        text = "\n".join(page.extract_text(extraction_mode="layout") for page in pages[first:last+1]).lower()
        text = text[text.index("subroutine"):].split("fortran code", 1)[0]
        lines = []
        for raw in text.splitlines():
            line = " ".join(raw.split())
            if not line or line.startswith(("*","!")) or line.isdigit() or line == "potential":
                continue
            if lines and lines[-1].endswith("cf("):
                lines[-1] += line
            else:
                lines.append(line)
            if lines.count("end") == 4:
                break
        source = "\n".join(lines) + "\n"
        if source.count("subroutine ") != 4 or lines.count("end") != 4:
            raise ValueError("Incomplete published listing")
        sources.append(source)
    return sources


def reference(source, geometries, fc="gfortran", checked=True):
    """Evaluate the release's analytic radial derivatives and independently project them onto each atom."""
    flags = ["-O0"]
    if checked:
        # Each listing indexes power(-1) in a product with a zero exponent.
        # Supply a zero sentinel; all coefficients and executable formulas remain verbatim.
        source = re.sub(r"(f(?:12|13|23))\(0:", r"\1(-1:", source)
        source = source.replace("f12(0)=1.d0", "f12(-1)=0.d0\nf13(-1)=0.d0\nf23(-1)=0.d0\nf12(0)=1.d0")
        flags.append("-fcheck=all")
    driver = """program compare
    implicit none
    double precision :: r(3), e, der(3)
    integer :: ios
    do
        read(*,*,iostat=ios) r
        if (ios /= 0) exit
        call fit3d(r(1),r(2),r(3),e,der)
        write(*,'(4(es26.17e3,1x))') e,der
    enddo
end program
"""
    xyz = np.asarray(geometries)
    pairs = ((2,0), (2,1), (0,1))
    displacement = np.array([xyz[:,i] - xyz[:,j] for i,j in pairs]).transpose(1,0,2)
    length = np.linalg.norm(displacement, axis=2)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work/"listing.f90").write_text(source + driver)
        subprocess.run([fc, *flags, "listing.f90", "-o", "compare"], cwd=work, check=True)
        rows = [" ".join(map(str, v)) for v in length / BOHR_ANGSTROM]
        out = subprocess.run([work/"compare"], cwd=work, input="\n".join(rows)+"\n",
                             capture_output=True, text=True, check=True)
    results = np.loadtxt(out.stdout.splitlines(), ndmin=2)
    gradient = np.zeros_like(displacement)
    for k,(i,j) in enumerate(pairs):
        term = (results[:,k+1]/length[:,k])[:,None] * displacement[:,k]
        gradient[:,i] += term
        gradient[:,j] -= term
    return results[:,0]*HARTREE_EV, gradient*(HARTREE_EV/BOHR_ANGSTROM)


if __name__ == "__main__":
    command = argparse.ArgumentParser(description=__doc__)
    command.add_argument("pdf", type=Path)
    command.add_argument("--compiler", default="gfortran")
    args = command.parse_args()
    data = json.loads(FIXTURE.read_text())
    for model, source in zip(data["models"], original_listings(args.pdf)):
        energies, gradients = reference(source, data["xyz_angstrom"], args.compiler)
        np.testing.assert_allclose(energies, data["models"][model]["energy_ev"], rtol=0, atol=2e-9)
        np.testing.assert_allclose(gradients, data["models"][model]["gradient_ev_per_angstrom"], rtol=0, atol=2e-8)
        print(f"{model}: verified {len(energies)} original energies and {gradients.size} Cartesian gradient components")
