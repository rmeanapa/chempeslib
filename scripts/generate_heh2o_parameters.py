"""Embed the three Hibridon Patkowski He–water coefficient files in their published cm^-1 convention."""

import argparse
import hashlib
from decimal import Decimal
from pathlib import Path


DIGESTS = {
    "h2o_coefd.dat": "6246822e27fc70e78a879d08e602364858d5d7a4135e19fb31e87fc2e967579b",
    "h2o_coefi.dat": "473514a0aa2148a395d9982fb356a30aa74aff5d57ef340bb6d86d6447f06aa7",
    "h2o_params.dat": "58f6451585cac64c4ccfe221c86f7a043e066dcc4c2d3949c321910a53928b92",
}
# These three scales are part of the calibration of the released HEH2OSAPT routine.
# Apply them to the fitted numbers once. The public conversion from cm^-1 to eV uses CODATA.
CM_PER_HARTREE = Decimal("219474.63")
KCAL_PER_HARTREE = Decimal("627.51")
ANGSTROM_PER_BOHR = Decimal("0.529177249")
OUTPUT = Path(__file__).resolve().parents[1] / "chempeslib/HeH2O/chempeslib_heh2o_sapt_parameters.f90"


def parameter(name, values, dims, integer=False):
    """Render a compact column-major constant array."""
    size = ", ".join(map(str, dims))
    shape = size.replace(" ", "")
    kind = "integer" if integer else "real(wp)"
    prefix = "reshape([ &" if len(dims) > 1 else "[ &"
    lines = [f"    {kind}, parameter :: {name}({shape}) = {prefix}"]
    literals = [str(x) if integer else ("0.0_wp" if not x else f"{x:.16e}_wp") for x in values]
    width = 14 if integer else 3
    for index in range(0, len(literals), width):
        lines.append("        & " + ", ".join(literals[index:index + width]) + ", &")
    lines[-1] = lines[-1][:-3] + (f"], [{size}])" if len(dims) > 1 else "]")
    return "\n".join(lines)


def generate(directory):
    """Read the released total dispersion/induction columns and both short-range parameter blocks."""
    rows = {}
    for name, digest in DIGESTS.items():
        data = (directory / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"unexpected Hibridon coefficient file: {name}")
        rows[name] = [line.split() for line in data.decode("ascii").replace("D", "E").splitlines() if line.strip()]
    harmonics = [(degree, order) for degree in range(9) for order in range(0, degree + 1, 2)]
    short = iter(rows["h2o_params.dat"])
    count, power = map(int, next(short))
    indices = [tuple(map(int, next(short)[1:3])) for _ in range(count)]
    exponent = [Decimal(next(short)[1]) for _ in range(count * (power + 1))]
    count, power = map(int, next(short))
    polynomial = []
    for radial_power in range(power + 1):
        block = [next(short) for _ in range(count)]
        orders = [tuple(map(int, r[:2])) for r in block]
        if radial_power == 0:
            polynomial_indices = orders
        elif orders != polynomial_indices:
            raise ValueError("angular indices differ between powers")
        polynomial.extend(Decimal(r[-1]) * CM_PER_HARTREE / KCAL_PER_HARTREE for r in block)
    long_range = {(l, m, n): Decimal(0) for l, m in harmonics for n in range(6, 13)}
    for name in ("h2o_coefd.dat", "h2o_coefi.dat"):
        for line in rows[name]:
            l, m, _, _, _, n = map(int, line[:6])
            long_range[l, abs(m), n] += Decimal(line[-1]) * CM_PER_HARTREE * ANGSTROM_PER_BOHR ** n
    arrays = [
        parameter("degree", [l for l, m in harmonics], [25], True),
        parameter("order", [m for l, m in harmonics], [25], True),
        parameter("exponent_index", [1 + harmonics.index(k) for k in indices], [4], True),
        parameter("exponent", exponent, [2, 4]),
        parameter("polynomial_index", [1 + harmonics.index(k) for k in polynomial_indices], [12], True),
        parameter("polynomial", polynomial, [12, 4]),
        parameter("dispersion_induction", [long_range[l, m, n] for n in range(6, 13) for l, m in harmonics], [25, 7]),
    ]
    return """!> @brief Store the angular and radial parameters of the Patkowski rigid-water–helium fit.
module chempeslib_heh2o_sapt_parameters
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: degree, order, exponent_index, exponent, polynomial_index, polynomial, dispersion_induction
""" + "\n".join(arrays) + "\nend module chempeslib_heh2o_sapt_parameters\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Hibridon tests/h2ohe directory at revision 27b7922")
    arguments = parser.parse_args()
    OUTPUT.write_text(generate(arguments.directory), encoding="utf-8")
