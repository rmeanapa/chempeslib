"""Generate local fit parameters from the authors' unmodified F + NH3 Fortran evaluator."""
import argparse
import hashlib
import itertools
import re
from pathlib import Path
from tempfile import NamedTemporaryFile


RELEASE_SHA256 = "52791b5e5f1ff1f79858fb9d1b570ae3f0b9b66b31c98a8370d485ab1f47a3f5"
PARAMETER_MODULE = "chempeslib_fnh3_finn_parameters"
ASSIGNMENT = re.compile(
    r"^\s*(W|B|XRANGE|YRANGE)\(\s*([\d,\s]+)\)\s*=\s*([+-]?[\d.]+)[dD]0\s*$",
    flags=re.MULTILINE,
)


def parameter_arrays(source):
    """Decode every weight by its Fortran indices, checking dimensions and coverage."""
    values = {}
    for kind, indices, value in ASSIGNMENT.findall(source):
        key = (kind, tuple(int(index) for index in indices.split(",")))
        if key in values:
            raise ValueError(f"Repeated parameter {key}")
        values[key] = value + "_wp"

    def array(name, shape, source_index):
        # Fortran's column-major constructors vary the first subscript fastest.
        entries = []
        axes = [range(1, n + 1) for n in reversed(shape)]
        for reversed_index in itertools.product(*axes):
            index = tuple(reversed(reversed_index))
            key = source_index(*index)
            if key not in values:
                raise ValueError(f"Missing fitted parameter {key}")
            entries.append(values.pop(key))
        dim = ",".join(map(str, shape))
        # Keeping each block below 255 continuation lines also permits standard-mode builds.
        blocks = []
        for start in range(0, len(entries), 180):
            block = entries[start:start + 180]
            label = name + "_part_" + str(1 + start // 180)
            lines = [", ".join(block[j:j + 3]) for j in range(0, len(block), 3)]
            yield f"    real(wp), parameter :: {label}({len(block)}) = [ &\n        " + ", &\n        ".join(lines) + " ]"
            blocks.append(label)
        names = ", &\n        ".join(blocks)
        reshape_dim = ", ".join(map(str, shape))
        yield f"    real(wp), parameter :: {name}({dim}) = reshape([ &\n        {names} ], [{reshape_dim}])"

    declarations = []
    layer_shapes = [(20, 30), (30, 60), (60, 1)]
    for layer, (nin, nout) in enumerate(layer_shapes, 1):
        declarations.extend(array(f"weights_{layer}", (nin, nout, 3),
                                  lambda i, j, model: ("W", (i, j, layer, model))))
        declarations.extend(array(f"biases_{layer}", (nout, 3),
                                  lambda j, model: ("B", (j, layer, model))))
    declarations.extend(array("input_range", (2, 20, 3), lambda i, j, model: ("XRANGE", (i, j, model))))
    declarations.extend(array("output_range", (2, 3), lambda i, model: ("YRANGE", (i, model))))
    if values:
        raise ValueError("Unexpected additional fitted parameter")
    return "\n".join(declarations)


def materialize(source, output):
    """Write a complete, standalone parameter module for the exact archived fit."""
    source = Path(source)
    output = Path(output)
    content = source.read_bytes()
    if hashlib.sha256(content).hexdigest() != RELEASE_SHA256:
        raise ValueError("Source does not match the documented AB-CDE revision")
    declarations = parameter_arrays(content.decode("utf-8"))
    text = f"""! Weights and scaling parameters from AB-CDE PES/fnh3_finn.f, revision cf80441fe5d67993c1fd824d6f1c800f67bdb4b6.
! Original source SHA-256: {RELEASE_SHA256}
! Original terms: All Copyrights Reserved by the Original Authors. See FNH3_FI_NN_2019.license.
!> @brief Store the three fitted neural networks for the neutral F + ammonia potential.
module {PARAMETER_MODULE}
    use chempeslib_kinds, only: wp
    implicit none
    private
    public :: weights_1, biases_1, weights_2, biases_2, weights_3, biases_3, input_range, output_range
{declarations}
end module {PARAMETER_MODULE}
"""
    with NamedTemporaryFile(dir=output.parent, mode="w", encoding="utf-8", delete=False) as stream:
        temporary = Path(stream.name)
        try:
            stream.write(text)
            stream.flush()
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise
    try:
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Unmodified PES/fnh3_finn.f from the revision in the license record")
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name(PARAMETER_MODULE + ".f90"))
    args = parser.parse_args()
    materialize(args.source, args.output)
