"""Replay the frozen adsorption and inversion energies and gradients using unmodified POLYRATE 17-C."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

FIXTURE = Path(__file__).parent / "data" / "polyrate17_adsorption_inversion.json"
BOHR_ANGSTROM = 0.529177210544
HARTREE_EV = 27.211386245981
DIGESTS = {
    "h2ni.F": "2445f6f727d56e639d80922138115d41ecb888a846a1bcf6230aa798d2f838c8",
    "nh3.F": "714236edc946dd91b2fc7fdc06baf7d30c7a69dea6c201e0729d323f580ef11e",
    "poth2niads.dat": "a7342528e9326042df4c365e52eef994157f232f706077eccb9ce007feb283ca",
    "poth2nilat.dat": "09587f6048dce4094979208fabd704357dc800c2250c912e5b1977b171ae13c2",
}


def original_values(release, surface, xyz):
    """Compile the released evaluator separately and call its native Cartesian SURF entry point."""
    poten = release / "poten"
    adsorption = surface == "H2Ni_LD_LEPS_1986"
    inputs = ["h2ni.F", "poth2niads.dat", "poth2nilat.dat"] if adsorption else ["nh3.F"]
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        for name in inputs:
            if hashlib.sha256((poten / name).read_bytes()).hexdigest() != DIGESTS[name]:
                raise ValueError(f"Unexpected checksum for {name}")
            shutil.copyfile(poten / name, work / name)
        n = 6 if adsorption else 12
        (work / "driver.f90").write_text(f"""program reference
    implicit none
    double precision :: x({n}), g({n}), v
    integer :: ios
    call setup({n})
    do
        read(*,*,iostat=ios) x
        if (ios /= 0) exit
        call surf(v,x,g,{n})
        write(*,'(a,*(1x,es26.17e3))') 'REF', v, g
    enddo
end program
""")
        subprocess.run(["gfortran", "-std=legacy", "-O0", "-fno-automatic", "-ffixed-line-length-none",
                        inputs[0], "driver.f90", "-o", "original"], cwd=work, check=True)
        rows = [" ".join(map(str, point.ravel())) for point in xyz / BOHR_ANGSTROM]
        result = subprocess.run([work / "original"], input="\n".join(rows)+"\n", text=True,
                                cwd=work, check=True, capture_output=True)
    raw = np.array([line.split()[1:] for line in result.stdout.splitlines() if line.startswith("REF ")], dtype=float)
    if raw.shape != (len(xyz), n+1) or not np.isfinite(raw).all():
        raise ValueError("Original SURF did not return finite results for every geometry")
    return raw[:, 0]*HARTREE_EV, raw[:, 1:].reshape(xyz.shape)*(HARTREE_EV/BOHR_ANGSTROM)


def verify(release):
    for surface, records in json.loads(FIXTURE.read_text()).items():
        e, g = original_values(release, surface, np.array([r["coordinates_angstrom"] for r in records]))
        np.testing.assert_allclose(e, [r["energy_ev"] for r in records], atol=1e-12, rtol=0)
        np.testing.assert_allclose(g, [r["gradient_ev_per_angstrom"] for r in records], atol=5e-12, rtol=0)
        print(f"{surface}: {e.size} energies and {g.size} original analytic gradient components verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path, help="unpacked POLYRATE 17-C directory containing poten/")
    verify(parser.parse_args().release.resolve())
