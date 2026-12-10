"""Generate local immutable LiFH AP parameters from the IIT Kanpur release."""
import re

from scripts.import_reactive_fits import array


def parameters(path):
    text = path.read_text(encoding="ascii").upper()
    term = r"DATA CF\( *(\d+)\)/([^/]+)/,IZ\( *(\d+)\)/(\d)/,JZ\( *(\d+)\)/(\d)/,KZ\( *(\d+)\)/(\d)/"
    terms = re.findall(term, text)
    if len(terms) != 98 or any([int(row[k]) for k in (0,2,4,6)] != [i]*4 for i,row in enumerate(terms,1)):
        raise ValueError("Unexpected LiFH AP seventh-degree polynomial")
    def values(items):
        return [float(s.replace("D","E")) for s in items]
    pairs = re.findall(r"PARAMETER\s*\(\s*(CF[0-3]|ALFA|BETA)\s*=\s*([^ )]+)\)", text)
    names = ("CF0", "CF1", "CF2", "CF3", "ALFA", "BETA")
    if [key for key, _ in pairs] != list(names)*3:
        raise ValueError("Unexpected LiF, FH, LiH pair tables")
    decay = re.findall(r"VEX[123]\s*=\s*(\S+)", text)
    if len(decay) != 3:
        raise ValueError("Unexpected LiFH AP damping factors")
    lines = ["! Parameters from the original IIT Kanpur LiHF_AP.f release.",
             "module chempeslib_lifh_ap_parameters", "    use chempeslib_kinds, only: wp",
             "    implicit none", "    private",
             "    public :: coef, powers, cf0, cf1, cf2, cf3, alfa, beta, decay",
             array("coef", values([t[1] for t in terms])).rstrip(), array("decay", values(decay)).rstrip()]
    for i, name in enumerate(names):
        lines.append(array(name.lower(), values([v for _,v in pairs[i::6]])).rstrip())
    lines.append("    integer, parameter :: powers(3,98) = reshape([ &")
    for i in range(0, 98, 8):
        block = terms[i:i+8]
        suffix = ", &" if i+len(block)<98 else " ], [3, 98])"
        lines.append("        "+", ".join(", ".join(t[k] for k in (3,5,7)) for t in block)+suffix)
    return "\n".join(lines+["end module chempeslib_lifh_ap_parameters", ""])
