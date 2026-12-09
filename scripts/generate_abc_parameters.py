#!/usr/bin/env python3
"""Generate the local SW and BW4 parameter modules from the ABC ADMX v1.0 distribution."""
import argparse
import hashlib
from pathlib import Path
import re
import struct
import textwrap


ROOT = Path(__file__).resolve().parents[1] / "chempeslib"
HASHES = {
    "SW.2p": "0aca577d9d2d7fb712286d9a26e2635c8d4b47d6122fda4a935c50e224956812",
    "SW.3p": "817e9c45ea1e85640f78ed748173ae71056dab6210083909d500ca97f9dc48d7",
    "BW.3p": "a6cc66c474cf0fe8c25f774196035b1738a092062f86fc2ed3ccbf0b80fe17be",
    "pot.f": "4986d436584718f932f2382db25407bd880b828af53e8b29913fb1e0d08275c1",
}


def initializer(values):
    """Format an array constructor within the free-form line and continuation limits."""
    return "[ &\n" + ", &\n".join("        & " + row.rstrip(",") for row in
        textwrap.wrap(", ".join(values), width=105, break_long_words=False, break_on_hyphens=False)) + " ]"


def generate(directory, output_root=ROOT):
    """Read verified author files, preserving default-real rounding in the BW4 DATA statement."""
    source = {}
    for name, digest in HASHES.items():
        raw = (directory / name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"Expected ABC ADMX v1.0 file {name}")
        source[name] = raw.decode("ascii")
    for system, fit, nonlinear_count in (("FH2", "SW", 6), ("ClH2", "BW", 3)):
        rows = [line.split() for line in source[fit + ".3p"].splitlines() if line.strip()]
        terms, nonlinear = rows[:-nonlinear_count], rows[-nonlinear_count:]
        if fit == "SW":
            pair = source["SW.2p"].split()
        else:
            data = re.search(r"(?ims)^      data p/([^/]+)/", source["pot.f"]).group(1)
            literals = "".join(line[6:] if i else line for i, line in enumerate(data.splitlines())).split(",")
            pair = [repr(struct.unpack("f", struct.pack("f", float(v.strip())))[0]) for v in literals]
        module = f"chempeslib_{system.lower()}_abc_parameters"
        powers = initializer([p for row in terms for p in row[1:4]])
        coefficients = initializer([row[4]+"_wp" for row in terms])
        fixed = initializer([row[4]+"_wp" for row in nonlinear])
        pair_values = initializer([p+"_wp" for p in pair])
        target = output_root / system / (module + ".f90")
        target.write_text(f"""!> @brief Embed the ABC {fit} fitted parameters for {system} from ADMX v1.0.
! Generated from the released ABC parameters by scripts/generate_abc_parameters.py.
module {module}
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: powers, coefficients, nonlinear, pair_parameters
    integer, parameter :: powers(3,{len(terms)}) = reshape({powers}, [3, {len(terms)}])
    real(wp), parameter :: coefficients({len(terms)}) = {coefficients}
    real(wp), parameter :: nonlinear({len(nonlinear)}) = {fixed}
    real(wp), parameter :: pair_parameters({len(pair)}) = {pair_values}
end module {module}
""")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("abc_directory", type=Path, help="directory containing pot.f, SW.2p, SW.3p and BW.3p")
    generate(parser.parse_args().abc_directory)
