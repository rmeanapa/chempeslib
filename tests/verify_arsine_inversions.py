"""Replay the Coles et al. arsine energies and Cartesian differences with the authors' Fortran."""
import argparse
import hashlib
from functools import partial
from importlib import import_module
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tests.verify_exomol_inversions import EV_PER_CM, internal_coordinates, reference_results

FIXTURE = Path(__file__).with_name("data") / "arsine_inversions_original.json"

DECKS = {
    "AsH3_CYT18_2019": "ash3_cyt18_pes.inp",
    "AsH3_AVQZ_DK_2019": "ash3_avqz-dk_pes.inp",
    "AsH3_VQZ_PP_F12_2019": "ash3_vqz-pp-f12_pes.inp",
}
ARCHIVE_SHA = "23a1800867c99d1bd21931cc6906cb5593185495a998e38c6825d27c87c796d0"


def original_arsine(model, directory, geometries, fc, *, promote=True):
    """Call the unedited potential function in radians and angstroms using the original fit table."""
    deck = DECKS[model]
    archive_path = directory / "arsine-supplement.zip"
    if hashlib.sha256(archive_path.read_bytes()).hexdigest() != ARCHIVE_SHA:
        raise ValueError("Unexpected revision of the Coles et al. supplement")
    driver = """program reference
    implicit none
    integer :: i, flag, io
    double precision :: coeff(184), q(6)
    double precision, external :: potential
    character(256) :: line
    open(12,file='model.inp',status='old')
    do i=1,14
        read(12,'(a)') line
    enddo
    do i=1,184
        read(12,'(a)') line
        read(line(11:),*) flag, coeff(i)
    enddo
    close(12)
    do
        read(*,*,iostat=io) q
        if (io/=0) exit
        write(*,'(es26.17e3)') potential(184,coeff,q)
    enddo
end program
"""
    with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(archive_path) as archive:
        work = Path(tmp)
        source = archive.read("pes_ash3.f90").decode("ascii")
        start = source.index(" double precision function potential(")
        end = source.index(" end function potential", start) + len(" end function potential")
        (work / "reference.f90").write_text(driver + source[start:end] + "\n")
        (work / "model.inp").write_bytes(archive.read(deck))
        flags = ["-fdefault-real-8", "-fdefault-double-8"] if promote else []
        subprocess.run([fc, "-O0", *flags, "reference.f90", "-o", "reference"], cwd=work, check=True)
        lines = []
        for x in geometries:
            r1, r2, r3, a12, a13, a23, _ = internal_coordinates(model, x)
            lines.append(" ".join(map(str, (r1, r2, r3, a23, a13, a12))))
        result = subprocess.run([work / "reference"], input="\n".join(lines) + "\n", cwd=work,
                                text=True, capture_output=True, check=True)
    return EV_PER_CM * np.loadtxt(result.stdout.splitlines(), ndmin=1)


def verify_published_grid(model, directory):
    """Compare every published fitted energy to the installed Cartesian entry point."""
    pes = import_module(f"chempeslib.AsH3.{model}").pes
    with zipfile.ZipFile(directory / "arsine-supplement.zip") as archive:
        deck = archive.read(DECKS[model]).decode("ascii")
        report = archive.read(DECKS[model].replace(".inp", ".out")).decode("ascii")
    # Parse the Cartesian reconstruction inputs from the geometry table after the parameters.
    grid = deck.split("end         -1", 1)[1].splitlines()[4:]
    table = report.split(" Calculated energies  ", 1)[1].splitlines()[1:]
    points = np.array([list(map(float, row.split()[:6])) for row in grid if row.strip() and float(row.split()[0]) > 0])
    expected = np.array([float(row[60:72]) for row in table if row.strip()])
    if len(points) != len(expected):
        raise ValueError(f"Geometry and output counts differ for {model}")
    lengths = points[:, :3]
    a23, a13, a12 = np.deg2rad(points[:, 3:]).T
    y3 = (np.cos(a23) - np.cos(a13)*np.cos(a12)) / np.sin(a12)
    z_squared = 1 - np.cos(a13)**2 - y3**2
    if min(z_squared) < -1e-10:
        raise ValueError("Invalid bond angle triple in release")
    xyz = np.zeros((len(points), 4, 3))
    xyz[:, 1, 0] = lengths[:, 0]
    xyz[:, 2, :2] = lengths[:, 1, None] * np.column_stack((np.cos(a12), np.sin(a12)))
    xyz[:, 3] = lengths[:, 2, None] * np.column_stack((np.cos(a13), y3, np.sqrt(np.maximum(z_squared, 0))))
    values = np.array([pes(x, 0)[0][0] for x in xyz]) / EV_PER_CM
    np.testing.assert_allclose(values, expected, rtol=0, atol=0.02)
    print(f"{model}: {len(values)} published grid energies, max error {np.max(abs(values-expected)):.5f} cm^-1")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory containing arsine-supplement.zip")
    parser.add_argument("--compiler", default="gfortran")
    parser.add_argument("--published-grids", action="store_true", help="also check every printed energy using the built extensions")
    args = parser.parse_args()
    fixture = json.loads(FIXTURE.read_text())
    for model in DECKS:
        points = fixture[model]
        energies, gradients = reference_results(model, args.directory, points, args.compiler, original_arsine)
        np.testing.assert_allclose(energies, [p["energy_ev"] for p in points], rtol=0, atol=1e-11)
        np.testing.assert_allclose(gradients, [p["gradient_ev_per_angstrom"] for p in points], rtol=0, atol=1e-8)
        raw_e, raw_g = reference_results(model, args.directory, points, args.compiler, partial(original_arsine, promote=False))
        np.testing.assert_allclose(raw_e, energies, rtol=0, atol=1.2e-6)
        np.testing.assert_allclose(raw_g, gradients, rtol=0, atol=2e-6)
        if args.published_grids:
            verify_published_grid(model, args.directory)
        print(f"{model}: verified {len(points)} energies and {gradients.size} Cartesian components")
