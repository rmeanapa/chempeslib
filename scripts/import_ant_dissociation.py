"""Reproduce the immutable HN2 spline and HBr fit tables from ANT 2023 revision B."""
import argparse
import hashlib
from pathlib import Path
import re
import struct
import subprocess
import tempfile

RELEASE = {
    "HN2": ("HN2.f", "5dcddae028789607dcbba4f154acc160d8ac390f41678ee8a0c205dab586c5e6"),
    "HBr": ("HBrpot.f", "28652b885959cc6d97d514a665a6a1cd9895377b4776b079fad1b3cd2b1e2032"),
}


def released_source(directory, system):
    """Authenticate the original fixed-form source before using it."""
    name, digest = RELEASE[system]
    path = (directory / name).resolve()
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Expected {name} from ANT 2023 revision B")
    return path


def array(name, values):
    """Emit a parameter array with round-trip binary64 precision."""
    items = [f"{x:.17e}_wp" for x in values]
    rows = [", ".join(items[i:i+3]) for i in range(0, len(items), 3)]
    return f"    real(wp), parameter :: {name}({len(items)}) = [ &\n        " + ", &\n        ".join(rows) + " ]"


def hn2(source):
    """Use the original one-time spline setup, retaining its rounded grid and mixed derivatives."""
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / "dump.f90").write_text("""program dump
    implicit none
    double precision c(2,40,2,10,3),wk(880),a(4),r(40),angle(10),v(40,10,3)
    integer nr,na
    common /coef/ c,wk,a
    common /parhnn/ nr,na,r,angle,v
    call prehn2
    write(*,'(es26.17e3)') r,angle,c
end program
""")
        subprocess.run(["gfortran", "-std=legacy", "-O0", "-ffixed-line-length-72", str(source), "dump.f90",
                        "-o", "dump"], cwd=work, check=True)
        vals = list(map(float, subprocess.check_output([work/"dump"], text=True).split()))
    if len(vals) != 4850:
        raise ValueError("Unexpected HN2 spline shape")
    public = "radius_grid, angle_grid, spline"
    tables = [array("radius_grid", vals[:40]), array("angle_grid", vals[40:50])]
    names = []
    for n in range(30):
        name = f"slab_{n+1}"
        tables.append(array(name, vals[50+160*n:50+160*(n+1)]))
        names.append(name)
    groups = [", ".join(names[i:i+6]) for i in range(0,len(names),6)]
    tables.append("    real(wp), parameter :: spline(2,40,2,10,3) = reshape([ &\n        "
                  + ", &\n        ".join(groups) + " ], [2, 40, 2, 10, 3])")
    return public, tables


def hbr(source):
    """Retain the eight distinct adiabatic fits and their original default-real literal precision."""
    text = source.read_text()
    columns = (1, 2, 4, 6, 7, 8, 10, 11)
    tables = []
    names = []
    for old, new, n in [("a2", "amplitude", 13), ("alp2", "width", 10),
                        ("xeq2", "center", 10), ("b2", "switch", 2)]:
        pattern = rf"(?im)^\s*{old}\(\s*(\d+),\s*(\d+)\)\s*=\s*([+\-\d.]+)\s*$"
        lookup = {(int(i),int(j)): struct.unpack("f",struct.pack("f",float(v)))[0]
                  for i,j,v in re.findall(pattern,text)}
        numbers = [lookup[i,j] for j in columns for i in range(1,n+1)]
        tables.append(array(new+"_flat", numbers))
        tables.append(f"    real(wp), parameter :: {new}({n},8) = reshape({new}_flat, [{n}, 8])")
        names.append(new)
    return ", ".join(names), tables


def generate(system, source):
    owner = "chempeslib_"+system.lower()+"_ant_parameters"
    public, tables = (hn2 if system == "HN2" else hbr)(source)
    return "\n".join(["! Generated from the released ANT 2023 revision B "+source.name+" (Apache-2.0).",
        "module "+owner, "    use chempeslib_kinds, only: wp", "    implicit none", "    private",
        "    public :: "+public, *tables, "end module "+owner, ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pot_directory", type=Path)
    args = parser.parse_args()
    for system in RELEASE:
        dest = Path(__file__).resolve().parents[1]/"chempeslib"/system/f"chempeslib_{system.lower()}_ant_parameters.f90"
        dest.write_text(generate(system, released_source(args.pot_directory, system)))
