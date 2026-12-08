#!/usr/bin/env python3
"""Embed the published BeH2 and spin-free SiH2+ networks from their Figshare files."""

import argparse
import hashlib
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.generate_embedded_pes_parameters import (
    chunked_real_shaped_array, real_array, real_shaped_array, stable_format,
)


def read_parameters(source, system):
    """Verify the deposit and extract parameters in the released Fortran read order."""
    if system == "BeH2":
        digest = "d76f4db707a4046eab05b7d5cc3da570c073f555d64590b9eccfbd047a7a7f29"
        doi = "10.60893/figshare.jcp.30743939.v1"
    else:
        digest = "9b67c6c4ba681e4dfd8468f6cad59f86b7f72799e832e5ead75e683b7d2084f9"
        doi = "10.60893/figshare.jcp.26264141.v1"
    if hashlib.sha256(source.read_bytes()).hexdigest() != digest:
        raise ValueError(f"{source} differs from the authors' deposit {doi}")
    if system == "BeH2":
        with zipfile.ZipFile(source) as document:
            root = ET.fromstring(document.read("word/document.xml"))
        paragraphs = ("".join(p.itertext()).strip() for p in root.iter(
            "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}p"
        ))
        values = [p for p in paragraphs if re.fullmatch(r"[+-]?\d+(?:\.\d*)?(?:[Ee][+-]?\d+)?", p)]
    else:
        values = source.read_text().split()
    return values, digest, doi


def parameter_module(source, system, width, module):
    """Render one immutable three-output network using the library's array formatter."""
    values, digest, doi = read_parameters(source, system)
    lines = [
        f"!> @brief Store released neural network parameters for the {system} diabatic Hamiltonian.",
        f"! Source: https://doi.org/{doi}",
        f"! Source SHA-256: {digest}",
        f"module {module}",
        "    use chempeslib_kinds, only: wp",
        "    implicit none", "    private", "    public :: w1, b1, w2, b2, w3, b3",
    ]
    offset = 0
    for name, shape in (("w1", (width, 3)), ("b1", (width,)),
                        ("w2", (width, width)), ("b2", (width,)),
                        ("w3", (3, width)), ("b3", (3,))):
        count = shape[0] if len(shape) == 1 else shape[0] * shape[1]
        data = values[offset:offset + count]
        if len(data) != count:
            raise ValueError(f"Missing {name} parameters")
        offset += count
        if len(shape) == 1:
            lines.extend(real_array(name, data))
        else:
            render = chunked_real_shaped_array if count > 600 else real_shaped_array
            lines.extend(render(name, ",".join(map(str, shape)), data))
    if offset != len(values):
        raise ValueError("Unexpected trailing network parameters")
    lines.append(f"end module {module}")
    return stable_format("\n".join(lines) + "\n")


def main():
    """Generate or verify Fortran modules using the two unmodified downloaded files."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("beh2_docx", type=Path, help="AIP Figshare file 59970521")
    parser.add_argument("sih2p_weights", type=Path, help="AIP Figshare file 47605013")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    for system, width, source in (
        ("BeH2", 45, args.beh2_docx), ("SiH2p", 40, args.sih2p_weights),
    ):
        module = f"chempeslib_{system.lower()}_diabatic_parameters"
        output = ROOT / "chempeslib" / system / (module + ".f90")
        content = parameter_module(source, system, width, module)
        if args.check:
            if output.read_text() != content:
                parser.exit(1, f"{output} is out of date\n")
        else:
            output.write_text(content)


if __name__ == "__main__":
    main()
