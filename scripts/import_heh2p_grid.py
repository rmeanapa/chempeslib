"""Embed the authors' four-state HeH2+ table in a standalone Fortran module."""
import argparse
import hashlib
import io
import lzma
import os
from pathlib import Path
import tempfile
import zipfile

import numpy as np


def generate(archive, target):
    """Preserve all eight published decimal places in seven printable base-64 digits."""
    with zipfile.ZipFile(archive) as source:
        data = source.read("Full_PES.dat.xz")
    if hashlib.sha256(data).hexdigest() != "81917f480ea3cb982437656ca517688b1ba6b8da64fad7ebb2e19d5c40214890":
        raise ValueError("Unexpected HeH2+ release table")
    with lzma.open(io.BytesIO(data), "rt") as stream:
        grid = np.loadtxt(stream).reshape(50, 91, 361, 13)
    rho = grid[:, 0, 0, 0]
    if not (np.all(grid[..., 0] == rho[:, None, None])
            and np.all(grid[..., 1] == np.arange(91)[None, :, None])
            and np.all(grid[..., 2] == np.arange(361))):
        raise ValueError("Unexpected hyperspherical grid")
    with tempfile.TemporaryDirectory(dir=target.parent) as staging:
        generated = Path(staging) / target.name
        with generated.open("w") as output:
            def line(text):
                print(text, file=output)
            line("! Generated from the released HeH2+ adiabatic energies and six transformation angles.")
            line("module chempeslib_heh2p_adt_grid")
            line("    use chempeslib_kinds, only: wp")
            line("    implicit none\n    private\n    public :: rho_grid, grid_row")
            line("    real(wp), parameter :: rho_grid(50) = [ &")
            for i in range(0, 50, 5):
                line("        " + ", ".join(f"{r:.8f}_wp" for r in rho[i:i+5]) + (", &" if i < 45 else " ]"))
            line("\n    contains\n")
            line("    !> @brief Return the encoded phi slice at one rho and theta.")
            line("    subroutine grid_row( ir, it, row )")
            line("        integer, intent(in) :: ir, it\n        character(25270), intent(out) :: row")
            line("        select case(ir)")
            for i in range(50):
                line(f"        case({i+1}); call plane_{i+1}(it, row)")
            line("        end select\n    end subroutine grid_row")
            for i, plane in enumerate(grid):
                line(f"\n    !> @brief Select a theta slice of radial plane {i+1}.")
                line(f"    subroutine plane_{i+1}( it, row )")
                line("        integer, intent(in) :: it\n        character(25270), intent(out) :: row")
                line("        select case(it)")
                for j, row in enumerate(plane):
                    scaled = np.rint(row[:, 3:] * 1e8).astype(np.int64)
                    if np.max(np.abs(scaled)) >= 2**41 or np.max(np.abs(scaled/1e8-row[:, 3:])) > 1e-13:
                        raise ValueError("Unrepresentable fit parameter")
                    unsigned = scaled + 2**41
                    digits = ((unsigned[..., None] >> np.arange(36, -1, -6)) & 63) + 48
                    text = digits.astype(np.uint8).tobytes().decode("ascii")
                    line(f"        case({j+1})")
                    # Keep every continuation and source line within the standard limits.
                    line("            row = &")
                    for k in range(0, len(text), 108):
                        line("                '" + text[k:k+108] + ("' // &" if k+108 < len(text) else "'"))
                line(f"        end select\n    end subroutine plane_{i+1}")
            line("end module chempeslib_heh2p_adt_grid")
        os.replace(generated, target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(args.archive, args.output)
