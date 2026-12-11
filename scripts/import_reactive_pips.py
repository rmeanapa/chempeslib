"""Encode an author's straight-line PIP basis for the common Fortran evaluator."""

import re
import textwrap


def constant_array(name, values, fortran_type):
    """Split initializers to respect Fortran source and continuation limits."""
    values = list(map(str, values))

    def declaration(label, elements, public=False):
        rows = textwrap.wrap(", ".join(elements), 99, break_long_words=False, break_on_hyphens=False)
        access = ", public" if public else ""
        return (f"    {fortran_type}, parameter{access} :: {label}(*) = [ &\n"
                + " &\n".join("        " + row for row in rows) + " ]\n")

    parts = []
    labels = []
    for start in range(0, len(values), 440):
        label = f"{name}_{len(parts)+1}"
        parts.append(declaration(label, values[start:start+440]))
        labels.append(label)
    return "".join(parts) + declaration(name, labels, public=True)


def product_graph(source, pair_count):
    """Assign one node per expression, introducing binary products for higher powers."""
    nodes = {"1.d0": 1, **{f"x({i})": i+1 for i in range(1, pair_count+1)}}
    first, left, right = [1], [], []
    for procedure, output in (("evmono", "m"), ("evpoly", "p")):
        pattern = rf"^\s*subroutine {procedure}(?:\d*|_(?:dft|delta))\(.*?^\s*end\s+subroutine"
        section = re.search(pattern, source, re.MULTILINE | re.DOTALL).group()
        if procedure == "evmono":
            # Some releases name the Morse-coordinate argument "morse" instead of "x".
            argument = re.search(r"subroutine evmono(?:\d*|_(?:dft|delta))\(\s*(\w+)\s*,", section).group(1)
            section = re.sub(rf"\b{argument}\s*\(", "x(", section)
        section = re.sub(r"&\s*\n\s*&?", "", section)
        assignments = re.findall(rf"^\s*({output}\(\s*\d+\s*\))\s*=([^!\n]+)", section, re.MULTILINE)
        for target, expression in assignments:
            target = re.sub(r"\s", "", target)
            terms = []
            for term in re.findall(r"[+-]?[^+-]+", re.sub(r"\s", "", expression)):
                sign = -1 if term.startswith("-") else 1
                factors = []
                for factor in re.split(r"(?<!\*)\*(?!\*)", term.lstrip("+-")):
                    operand, _, power = factor.partition("**")
                    node = 1 if operand in ("1.0", "1.0d0") else nodes[operand]
                    factors.extend([node] * int(power or 1))
                while len(factors) > 2:
                    left.append(factors[0])
                    right.append(factors[1])
                    first.append(len(left)+1)
                    node = len(nodes)+1
                    nodes[("temporary", node)] = node
                    factors[:2] = [node]
                terms.append((sign*factors[0], factors[1] if len(factors) == 2 else 1))
            for lhs, rhs in terms:
                left.append(lhs)
                right.append(rhs)
            if target in nodes:
                raise ValueError(f"Repeated polynomial assignment to {target}")
            nodes[target] = len(nodes)+1
            first.append(len(left)+1)
    return nodes, first, left, right


def generate(name, natoms, basis_source, coefficient_source, target):
    """Emit immutable product rules and the published coefficients in their original order."""
    nodes, first, left, right = product_graph(basis_source.read_text().lower(), natoms*(natoms-1)//2)
    coefficients = coefficient_source.read_text().lower().split()
    indices = [nodes[f"p({i})"] for i in range(len(coefficients))]
    if indices[-1] != len(nodes):
        raise ValueError("The coefficient count differs from the size of the released basis")
    write_fit(name, basis_source.name, indices, coefficients, first, left, right, target)


def generate_delta(name, natoms, components, target):
    """Join the two independent PIPs at their shared Morse inputs, subtracting the released correction."""
    pairs = natoms*(natoms-1)//2
    first, left, right, indices, coefficients = [1], [], [], [], []
    for component, (basis_path, coefficient_path) in enumerate(components):
        nodes, pointers, lhs, rhs = product_graph(basis_path.read_text().lower(), pairs)
        shift = len(first)-1

        def remap(node):
            index = abs(node)
            if index > pairs+1:
                index += shift
            return -index if node < 0 else index

        first.extend(len(left)+pointer for pointer in pointers[1:])
        left.extend(map(remap, lhs))
        right.extend(map(remap, rhs))
        values = coefficient_path.read_text().lower().split()
        if nodes[f"p({len(values)-1})"] != len(nodes):
            raise ValueError(f"Coefficient count differs from {basis_path.name}")
        indices.extend(remap(nodes[f"p({i})"]) for i in range(len(values)))
        for value in values:
            if component:
                value = value[1:] if value.startswith("-") else "-"+value.lstrip("+")
            coefficients.append(value)
    write_fit(name, "basis_dft.f90 and basis_delta.f90", indices, coefficients, first, left, right, target)


def write_fit(name, source_label, indices, coefficients, first, left, right, target):
    constants = constant_array("basis", indices, "integer")
    constants += constant_array("coef", [v.replace("d", "e")+"_wp" for v in coefficients], "real(wp)")
    assignments = []
    for key, data in (("first", first), ("left", left), ("right", right)):
        for start in range(0, len(data), 8000):
            label = f"{key}_{start//8000+1}"
            stop = min(start+8000, len(data))
            constants += constant_array(label, data[start:stop], "integer").replace(", public", "")
            assignments.append(f"        {key}({start+1}:{stop}) = {label}")
    owner = f"chempeslib_{name.lower()}_fit"
    target.write_text(
        f"! Generated from the released ordered product rules of {source_label}.\nmodule {owner}\n"
        "    use chempeslib_kinds, only: wp\n    implicit none\n    private\n    public :: product_rules\n"
        f"    integer, parameter, public :: pointer_count = {len(first)}, term_count = {len(left)}\n"
        + constants + "\n    contains\n\n"
        "    !> @brief Assemble the immutable fit rules into contiguous evaluator workspaces.\n"
        "    pure subroutine product_rules( first, left, right )\n"
        "        integer, intent(out) :: first(pointer_count), left(term_count), right(term_count)\n"
        + "\n".join(assignments) + f"\n    end subroutine product_rules\nend module {owner}\n"
    )
