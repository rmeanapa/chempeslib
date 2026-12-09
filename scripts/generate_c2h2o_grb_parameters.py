#!/usr/bin/env python3
"""Embed the energy coefficients from the Garashchuk–Rassolov–Braams CCL archive."""

import argparse
import hashlib
import io
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.generate_embedded_pes_parameters import chunked_real_shaped_array, real_shaped_array, stable_format

SHA256 = "44b757c7c17543ece1730517584601caa5f43c26879cc51f395aa20d9e23746f"
PAIR_FILES = ("x2", "x1y1", "y2", "x1z1", "y1z1")


def read_coefficients(archive, path, count):
    """Read only the scalar energy fit and verify its degree, cutoff and Morse range."""
    header, length, *records = archive.extractfile(path).read().decode("ascii").splitlines()
    degree, cutoff_power, radial_power, cutoff, morse_range = map(float, header.split()[:5])
    expected = (6, 3, 0, 1.0e36, 1.8) if count == 2304 else (2, 3, 1, 8., 1.8)
    if (degree, cutoff_power, radial_power, cutoff, morse_range) != expected:
        raise ValueError(f"Unexpected radial transformation in {path}")
    values = " ".join(records).split()
    if int(length.split()[0]) != count or len(values) != count:
        raise ValueError(f"Unexpected coefficient count in {path}")
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="the authors' original pes.tar.gz")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if hashlib.sha256(args.archive.read_bytes()).hexdigest() != SHA256:
        parser.error("Archive SHA-256 differs from the CCL release")
    with tarfile.open(args.archive) as outer:
        fit_archive = io.BytesIO(outer.extractfile("mod/pes-gr-090210.pax").read())
    with tarfile.open(fileobj=fit_archive) as files:
        for spin in ("singlet", "triplet"):
            module = f"chempeslib_c2h2o_grb_{spin}_parameters"
            folder = f"pes-gr-090210/h2c2o1{spin[0]}-avtz-rccpt-fit"
            pairs = [v for pair in PAIR_FILES for v in read_coefficients(files, f"{folder}/pcf-{pair}.dat", 3)]
            many_body = read_coefficients(files, f"{folder}/pcf-x2y2z1.dat", 2304)
            header = [f"!> @brief Immutable two- and five-body coefficients of the 2013 GRB {spin} O + acetylene PES.",
                      f"! CCL pes.tar.gz SHA-256: {SHA256}", f"module {module}",
                      "    use chempeslib_kinds, only: wp", "    implicit none", "    private",
                      "    public :: pair_coefficients, coefficients"]
            lines = header + real_shaped_array("pair_coefficients", "3,5", pairs)
            lines += chunked_real_shaped_array("coefficients", "2304", many_body) + [f"end module {module}"]
            text = stable_format("\n".join(lines) + "\n")
            output = ROOT / "chempeslib" / "C2H2O" / (module + ".f90")
            if args.check:
                if output.read_text() != text:
                    parser.exit(1, f"{output} is out of date\n")
            else:
                output.write_text(text)


if __name__ == "__main__":
    main()
