"""Embed the original 2018 HCN/HNC fit tables for local builds and standalone export."""
import re
from zipfile import ZipFile

from scripts.import_reactive_fits import array


def parameters(archive_path):
    """Read the global fit and the active correction terms in the authors' own order."""
    with ZipFile(archive_path) as archive:
        def table(name, count):
            rows = archive.read("poten.151216/" + name).decode("ascii").splitlines()
            if int(rows[0]) != count or len(rows[1:]) != count:
                raise ValueError(f"Unexpected coefficient count in {name}")
            return [float(row.split()[1].replace("D", "E")) for row in rows[1:]]

        main = table("pot.fit", 277)
        corrections = [table("pot.fit." + name, 246) for name in ("bodc", "bodcd", "bodcc", "mvd1")]
        polynomial = archive.read("poten.151216/subwifin_rel.f90").decode("ascii")
        powers = re.findall(r"xp\((\d+)\)\s*\*xs1\*\*(\d+)\*xs2\*\*(\d+)\*xst\*\*(\d+)", polynomial)
        if [int(term[0]) for term in powers] != list(range(1, 247)):
            raise ValueError("Unexpected correction polynomial")
    lines = ["! Makhnev et al., doi:10.1021/acs.jpca.7b10483.s004, CC BY-NC 4.0.",
             "module chempeslib_cnh_makhnev_parameters", "    use chempeslib_kinds, only: wp",
             "    implicit none", "    private", "    public :: fit, dboc, dboc_d, dboc_c13, mvd1, powers",
             array("fit", main).rstrip()]
    for name, column in zip(("dboc", "dboc_d", "dboc_c13", "mvd1"), corrections):
        lines.append(array(name, column).rstrip())
    lines.append("    integer, parameter :: powers(3,246) = reshape([ &")
    for start in range(0, len(powers), 8):
        chunk = powers[start:start+8]
        suffix = ", &" if start+len(chunk) < len(powers) else " ], [3, 246])"
        lines.append("        "+", ".join(", ".join(term[1:]) for term in chunk)+suffix)
    return "\n".join(lines+["end module chempeslib_cnh_makhnev_parameters", ""])
