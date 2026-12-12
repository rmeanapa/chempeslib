"""Read the six fitted LiH2+ parameter tables from the pinned Hernández et al. supplement."""
import re
import zlib

from scripts.format_fortran import format_source_text
from scripts.import_reactive_pips import constant_array

# Order of the Fortran listings in the publisher's supplement, pp. 21–54.
MODELS = (
    "LiH2p_1_1Ap_2023", "LiH2p_2_1Ap_2023", "LiH2p_1_1App_2023",
    "LiH2p_1_3Ap_2023", "LiH2p_2_3Ap_2023", "LiH2p_1_3App_2023",
)


def listings(pdf):
    """Decode the ASCII text-show operators used for the six printed Fortran routines."""
    lines = []
    for stream in re.findall(rb"stream\r?\n(.*?)\r?\n?endstream", pdf, re.S):
        try:
            content = zlib.decompress(stream)
        except zlib.error:
            continue
        for block in re.findall(rb"\bBT\b(.*?)\bET\b", content, re.S):
            fragments = re.findall(rb"\(((?:\\.|[^()\\])*)\)\s*Tj", block)
            line = b"".join(re.sub(rb"\\([()\\])", rb"\1", part) for part in fragments)
            lines.append(line.decode("latin1").strip().lower())
    blocks = re.split(r"(?m)^subroutine\s+fit3d\s*\(", "\n".join(lines))[1:]
    if len(blocks) != len(MODELS):
        raise ValueError("Expected six LiH2+ Fortran listings")
    return dict(zip(MODELS, ("subroutine fit3d(" + block for block in blocks)))


def parameters(model, listing):
    """Preserve the published precision, radial powers and H-exchange multiplicities."""
    bodies = re.split(r"(?m)^subroutine\s+(?:diat12|diat23|triabb)\s*\(", listing)
    if len(bodies) != 4:
        raise ValueError(f"Incomplete Fortran listing for {model}")
    module = "chempeslib_" + model.lower() + "_fit"
    code = f"module {module}\n    use chempeslib_kinds, only: wp\n    implicit none\n    private\n"
    for key, body in zip(("lih", "hh", "tri"), bodies[1:]):
        # Page and column wrapping change whitespace within the printed DATA records.
        body = re.sub(r"(?m)^\d+$", "", body.split("\nend\n", 1)[0])
        body = re.sub(r"[ \t]+", "", body)
        coeff = re.findall(r"datacf\((\d+)\)/([+.\de-]+d[+-]\d+)/", body)
        count = int(re.search(r"(?:dimensioncf|,cf)\((\d+)\)", body)[1])
        if [int(i) for i, _ in coeff] != list(range(1, count + 1)):
            raise ValueError(f"Incomplete {model} {key} coefficients")
        code += constant_array(key + "_coeff", [v.replace("d", "e") + "_wp" for _, v in coeff], "real(wp)")
        for index in (1, 2):
            v = re.search(rf"vex{index}=([+.\d-]+d[+-]\d+)", body)[1]
            code += f"    real(wp), parameter, public :: {key}_decay{index} = {v.replace('d','e')}_wp\n"
        if key != "tri":
            if float(re.search(r"e0=([+.\d-]+d[+-]\d+)", body)[1].replace("d", "e")) != 0:
                raise ValueError("Unexpected pair energy offset")
            continue
        for index, name in enumerate(("power_a", "power_hh", "power_b", "multiplicity"), 1):
            powers = re.findall(rf"i{index}\((\d+)\)/(\d+)/", body)
            if [int(i) for i, _ in powers] != list(range(1, count + 1)):
                raise ValueError(f"Incomplete {model} {name} table")
            code += constant_array(name, [v for _, v in powers], "integer")
    return format_source_text(code + f"end module {module}\n")
