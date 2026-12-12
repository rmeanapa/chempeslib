#!/usr/bin/env python3
"""Generate the compact system index and detailed PES catalog in README."""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path
import re
import sys


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT))

from chempeslib.core.registry import SurfaceSource, discover_surface_sources


README = REPOSITORY_ROOT / "README.md"
FIXTURE = REPOSITORY_ROOT / "tests" / "data" / "all_surface_references.json"
SYSTEM_HEADING = "## Supported systems"
DETAIL_HEADING = "## Detailed potential energy surface catalog"
LEGACY_HEADING = "## Potential energy surface catalog"
SYSTEM_START_MARKER = "<!-- BEGIN GENERATED SYSTEM CATALOG -->"
SYSTEM_END_MARKER = "<!-- END GENERATED SYSTEM CATALOG -->"
DETAIL_START_MARKER = "<!-- BEGIN GENERATED PES CATALOG -->"
DETAIL_END_MARKER = "<!-- END GENERATED PES CATALOG -->"
SYSTEM_INDEX_GROUPS = (
    ("A–B", "AB"),
    ("C", "C"),
    ("D–G", "DEFG"),
    ("H", "H"),
    ("I–M", "IJKLM"),
    ("N", "N"),
    ("O–Z", "OPQRSTUVWXYZ"),
)
MODEL_FAMILIES = (
    (re.compile(r"CH2BrCl_VT_2012"), "Spin-coupled Valero–Truhlar bromochloromethane photodissociation"),
    (re.compile(r"HN2_KSW_1991"), "Diazenyl decay to H + N₂ on the Koizumi–Schatz–Walch"),
    (re.compile(r"HBr_VTJ_2008"), "HBr photodissociation on the spin-coupled Valero–Truhlar–Jasper"),
    (re.compile(r"LiFH_AP_IITK"), "Li + HF ⇌ LiF + H on the Aguado–Paniagua many-body"),
    (re.compile(r"CNH_Makhnev_2018"), "HCN ⇌ HNC isomerization on the corrected global MRCI"),
    (re.compile(r"H2Ni_LD_LEPS_1986"), "H₂ dissociative adsorption on rigid Ni(100), Lee–DePristo"),
    (re.compile(r"NH3_MBMW_1984"), "ammonia umbrella inversion, Maessen–Bopp–McLaughlin–Wolfsberg"),
    (re.compile(r"CH3_MHG_2006"), "CH + H₂ ⇌ CH₂ + H via the ground-state methyl radical"),
    (re.compile(r"OHCl_RSW_4C_1999"), "triplet O + HCl ⇌ OH + Cl, RSW 4C"),
    (re.compile(r"HC2O4m_PIP_2026"), "hydrogen oxalate intramolecular proton transfer"),
    (re.compile(r"CH5p_Qu_PIP_2024"), "fluxional methanium CCSD(T) PIP refit"),
    (re.compile(r"C2H6O_Ethanol_DeltaPIP_2022"), "Ethanol trans–gauche torsional isomerization CCSD(T) delta-PIP"),
    (re.compile(r"C3H7NO_NMA_DeltaPIP_2021"), "N-methylacetamide cis–trans amide isomerization CCSD(T) delta-PIP"),
    (re.compile(r"H2O2_APTY_2016"), "Hydrogen peroxide torsional isomerization (APTY)"),
    (re.compile(r"LiH2p_1_1Ap_2023"), "LiH₂⁺ hydrogen exchange, first singlet A prime"),
    (re.compile(r"LiH2p_2_1Ap_2023"), "LiH₂⁺ hydrogen exchange, second singlet A prime"),
    (re.compile(r"LiH2p_1_1App_2023"), "LiH₂⁺ hydrogen exchange, first singlet A double prime"),
    (re.compile(r"LiH2p_1_3Ap_2023"), "LiH₂⁺ hydrogen exchange, first triplet A prime"),
    (re.compile(r"LiH2p_2_3Ap_2023"), "LiH₂⁺ hydrogen exchange, second triplet A prime"),
    (re.compile(r"LiH2p_1_3App_2023"), "LiH₂⁺ hydrogen exchange, first triplet A double prime"),
    (re.compile(r"AsH3_AVQZ_DK_2019"), "Arsine umbrella inversion (AVQZ-DK ab initio fit)"),
    (re.compile(r"AsH3_VQZ_PP_F12_2019"), "Arsine umbrella inversion (VQZ-PP-F12 ab initio fit)"),
    (re.compile(r"AsH3_CYT18_2019"), "Arsine umbrella inversion (CYT18 spectroscopic fit)"),
    (re.compile(r"PH3_SAlTY_2015"), "Phosphine umbrella inversion (SAlTY spectroscopic fit)"),
    (re.compile(r"NH3_BYTe_2011"), "Ammonia umbrella inversion (BYTe spectroscopic fit)"),
    (re.compile(r"NH3_CoYuTe_2019"), "Ammonia umbrella inversion (CoYuTe spectroscopic fit)"),
    (re.compile(r"H3Op_eXeL_2020"), "Hydronium umbrella inversion (eXeL)"),
    (re.compile(r"H5O2p_PES110K"), "Zundel ion PES110K proton transfer and dissociation"),
    (re.compile(r"H5O2p_PES60K"), "Zundel ion PES60K proton transfer and dissociation"),
    (re.compile(r"N2Op_Quartet"), "quartet N₂O⁺ PIP neural network"),
    (re.compile(r"FHFm_CM"), "bifluoride proton-transfer and dissociation"),
    (re.compile(r"Na2Rb2_PIPNN"), "NaRb + NaRb ⇌ Na₂ + Rb₂ exchange"),
    (re.compile(r"HeH2p_ADT"), "four-state HeH₂⁺ diabatic matrix"),
    (re.compile(r"Li2H_Global_MSA"), "global Li + LiH and H + Li₂ reactive"),
    (re.compile(r"H3COp_LFC"), "H₃⁺ + CO proton-transfer"),
    (re.compile(r"CH3Cl2m_Tucker"), "chloride–methyl chloride identity substitution"),
    (re.compile(r"FNH3_FI_NN"), "fluorine–ammonia hydrogen abstraction"),
    (re.compile(r"HCO_Song"), "H + CO association and dissociation"),
    (re.compile(r"FH2_SW"), "Stark–Werner fluorine–hydrogen abstraction"),
    (re.compile(r"ClH2_BW4"), "spin-free Bian–Werner chlorine–hydrogen abstraction"),
    (re.compile(r"GRB_Singlet"), "singlet oxygen–acetylene reactive"),
    (re.compile(r"GRB_Triplet"), "triplet oxygen–acetylene reactive"),
    (re.compile(r"PPKT_Fit2"), "global H₃⁺ ground-state"),
    (re.compile(r"Koput|OY2T"), "ground-state spectroscopic"),
    (re.compile(r"HeH2O_SAPT"), "rigid-water–helium SAPT interaction"),
    (re.compile(r"CCpol23"), "many-body rigid-water cluster interaction"),
    (re.compile(r"VQZANOplus"), "HCN–HNC isomerization"),
    (re.compile(r"PES15K|HOT_WAT|AYT2"), "spectroscopic"),
    (re.compile(r"HeCO_SAPT"), "flexible CO–helium interaction"),
    (re.compile(r"Botschwina", re.IGNORECASE), "spectroscopic polynomial"),
    (re.compile(r"Murrell", re.IGNORECASE), "extended-Rydberg many-body"),
    (re.compile(r"R?CCSDT_F12|CC5", re.IGNORECASE), "coupled-cluster polynomial"),
    (re.compile(r"3x3_DPEM", re.IGNORECASE), "neural-network coupled"),
    (re.compile(r"sGDML", re.IGNORECASE), "symmetric gradient-domain machine-learning"),
    (re.compile(r"FI_?NN", re.IGNORECASE), "fundamental-invariant neural-network"),
    (re.compile(r"CXZ", re.IGNORECASE), "segmented neural-network"),
    (re.compile(r"(?:^|_)NN(?:_|$)", re.IGNORECASE), "neural-network"),
    (re.compile(r"BMKP", re.IGNORECASE), "BMKP global analytic"),
    (re.compile(r"Klos", re.IGNORECASE), "rare-gas--diatom analytic"),
    (re.compile(r"PIPNN", re.IGNORECASE), "PIP neural-network"),
    (re.compile(r"APRP", re.IGNORECASE), "anchor-points reactive"),
    (re.compile(r"VBMM", re.IGNORECASE), "valence-bond molecular-mechanics"),
    (re.compile(r"LEPS|(?:^|_)LEP(?:_|$)", re.IGNORECASE), "LEPS reactive"),
    (re.compile(r"(?:^|_)PIP(?:_|$)", re.IGNORECASE), "permutationally invariant polynomial"),
    (re.compile(r"Surfgen", re.IGNORECASE), "Surfgen multistate"),
    (re.compile(r"(?:^|_)EAM\d*(?:_|$)", re.IGNORECASE), "embedded-atom"),
    (re.compile(r"(?:^|_)VBO\d*(?:_|$)", re.IGNORECASE), "valence-bond-order"),
    (re.compile(r"RKHS", re.IGNORECASE), "RKHS-fitted"),
    (re.compile(r"DMBE_ES_SS", re.IGNORECASE), "energy-switched DMBE/spectroscopic"),
    (re.compile(r"DMBE", re.IGNORECASE), "double many-body expansion"),
    (re.compile(r"(?:^|_)MBE(?:_|$)", re.IGNORECASE), "many-body expansion"),
    (re.compile(r"(?:^|_)MBP(?:_|$)", re.IGNORECASE), "many-body polynomial"),
    (re.compile(r"(?:^|_)ZV(?:_|$)", re.IGNORECASE), "ZV analytic"),
    (re.compile(r"(?:^|_)DIM(?:_|$)", re.IGNORECASE), "diatomics-in-molecules"),
    (re.compile(r"(?:^|_)GEN(?:_|$)", re.IGNORECASE), "general analytic"),
)

SPECIAL_COMPOSITIONS = {
    "WaterCluster": "(H<sub>2</sub>O)<sub>n</sub>",
    "AlmHn": "Al<sub>m</sub>H<sub>n</sub>",
    "CH4_H2O_H2O": "CH<sub>4</sub>·(H<sub>2</sub>O)<sub>2</sub>",
    "COCO": "C<sub>2</sub>O<sub>2</sub>",
    "D2CO_H2": "D<sub>2</sub>CO–H<sub>2</sub>",
    "H2_H2O20": "H<sub>2</sub>·(H<sub>2</sub>O)<sub>20</sub>",
    "HDCO_H2": "HDCO–H<sub>2</sub>",
    "HOCO_Ar": "HOCO·Ar",
    "malonaldehyde": "C<sub>3</sub>H<sub>4</sub>O<sub>2</sub> (malonaldehyde)",
}
GENERIC_SYSTEMS = {"ALC", "MCH", "MXH", "YRH"}
CHARGED_SUFFIXES = {"p": "+", "m": "−"}


def initial_capital(text: str) -> str:
    """Capitalize a sentence without lowercasing scientific acronyms."""

    return text[:1].upper()+text[1:]


def chemical_composition(system_name: str) -> str:
    """Render a system identifier as a compact HTML chemical composition."""

    if system_name in SPECIAL_COMPOSITIONS:
        return SPECIAL_COMPOSITIONS[system_name]
    if system_name in GENERIC_SYSTEMS:
        return system_name
    charge = ""
    formula = system_name
    if formula[-1:] in CHARGED_SUFFIXES:
        charge = "<sup>{}</sup>".format(CHARGED_SUFFIXES[formula[-1]])
        formula = formula[:-1]
    tokens = re.findall(r"[A-Z][a-z]?|\d+|[mn]", formula)
    if "".join(tokens) != formula:
        return system_name+charge
    rendered = "".join(
        "<sub>{}</sub>".format(token)
        if token.isdigit() or token in {"m", "n"}
        else token
        for token in tokens
    )
    return rendered+charge


def surface_description(source: SurfaceSource) -> str:
    """Return a concise description for one callable PES or DPEM entry."""

    family = "analytic"
    for pattern, description in MODEL_FAMILIES:
        if pattern.search(source.surface_name):
            family = description
            break
    representation = (
        "diabatic representation"
        if source.entry_point == "dpem"
        else "potential"
    )
    return "{} {}".format(initial_capital(family), representation)


def surface_year(surface_name: str):
    """Return the newest four-digit year encoded in a surface name."""

    years = tuple(
        int(match.group(0))
        for match in re.finditer(r"(?<!\d)(?:19|20)\d{2}(?!\d)", surface_name)
    )
    return max(years) if years else None


def surface_sort_key(source: SurfaceSource):
    """Sort dated surfaces newest-first, then use a stable name fallback."""

    year = surface_year(source.surface_name)
    return (year is None, -(year or 0), source.surface_name.casefold())


def catalog_sources():
    """Return the callable catalog and its matching numerical records."""

    sources = tuple(
        source for source in discover_surface_sources() if source.is_surface
    )
    records = json.loads(FIXTURE.read_text())["surfaces"]
    keys = {
        "{}/{}".format(source.system_name, source.surface_name)
        for source in sources
    }
    if keys != set(records):
        raise ValueError("README catalog and numerical fixture differ")
    return sources, records


def generated_system_catalog() -> str:
    """Render a compact, grouped index of the supported compositions."""

    sources, _ = catalog_sources()
    surface_counts = defaultdict(int)
    for source in sources:
        surface_counts[source.system_name] += 1
    compositions = {
        system_name: chemical_composition(system_name)
        for system_name in surface_counts
    }
    plain_compositions = {
        system_name: re.sub(r"<[^>]+>", "", composition).lstrip("(")
        for system_name, composition in compositions.items()
    }
    system_names = sorted(
        surface_counts,
        key=lambda system_name: (
            plain_compositions[system_name].casefold(),
            system_name.casefold(),
        ),
    )
    lines = [
        "**{} supported systems · {} callable surfaces.** Each row shows a "
        "system composition and its surface count; exact Python "
        "keys and surface names are listed in the detailed catalog below.".format(
            len(system_names), len(sources)
        ),
    ]
    assigned_systems = []
    for label, initials in SYSTEM_INDEX_GROUPS:
        grouped_systems = [
            system_name
            for system_name in system_names
            if plain_compositions[system_name][:1].upper() in initials
        ]
        assigned_systems.extend(grouped_systems)
        lines.extend((
            "",
            "<details>",
            "<summary><strong>{}</strong> — {} systems</summary>".format(
                label, len(grouped_systems)
            ),
            "",
            "<table>",
            "<thead>",
            "<tr><th>System composition</th><th>Surfaces</th></tr>",
            "</thead>",
            "<tbody>",
        ))
        for system_name in grouped_systems:
            lines.append(
                '<tr><td>{}</td><td align="center">{}</td></tr>'.format(
                    compositions[system_name], surface_counts[system_name]
                )
            )
        lines.extend(("</tbody>", "</table>", "", "</details>"))
    if (
        len(assigned_systems) != len(system_names)
        or set(assigned_systems) != set(system_names)
    ):
        raise ValueError("system index groups do not cover each system exactly once")
    return "\n".join(lines)


def generated_catalog() -> str:
    """Render the grouped detailed surface table."""

    sources, records = catalog_sources()
    systems = defaultdict(list)
    for source in sources:
        systems[source.system_name].append(source)
    lines = [
        "The catalog exposes **{} callable surfaces**. Within each system, "
        "surface names containing a four-digit year are listed newest to "
        "oldest; entries without a year follow in alphabetical order. The "
        "final column gives the number of electronic surfaces represented by "
        "each callable PES or DPEM entry.".format(len(sources)),
        "",
        "<table>",
        "<thead>",
        "<tr><th>System composition</th><th>Surface name</th>"
        "<th>Surface description</th><th>Electronic surfaces</th></tr>",
        "</thead>",
        "<tbody>",
    ]
    for system_name in sorted(systems, key=str.casefold):
        system_sources = sorted(
            systems[system_name], key=surface_sort_key
        )
        for source_index, source in enumerate(system_sources):
            key = "{}/{}".format(source.system_name, source.surface_name)
            cells = []
            if source_index == 0:
                cells.append(
                    '<td rowspan="{}" valign="top"><strong>{}</strong></td>'.format(
                        len(system_sources), chemical_composition(system_name)
                    )
                )
            cells.append("<td><code>{}</code></td>".format(source.surface_name))
            cells.append("<td>{}</td>".format(surface_description(source)))
            cells.append(
                '<td align="center">{}</td>'.format(records[key]["nstates"])
            )
            lines.append("<tr>{}</tr>".format("".join(cells)))
    lines.extend(("</tbody>", "</table>"))
    return "\n".join(lines)


def section_bounds(text: str, heading: str):
    """Return the half-open bounds of a top-level README section."""

    start = text.index(heading)
    next_heading = text.find("\n## ", start+len(heading))
    return start, len(text) if next_heading < 0 else next_heading+1


def generated_system_section() -> str:
    """Return the complete compact supported-systems section."""

    return "\n".join(
        (
            SYSTEM_HEADING,
            "",
            "This compact index shows the chemical systems available in the "
            "library. The complete surface-level catalog appears at the end "
            "of this README.",
            "",
            SYSTEM_START_MARKER,
            "",
            generated_system_catalog(),
            "",
            SYSTEM_END_MARKER,
        )
    )


def generated_detail_section() -> str:
    """Return the complete detailed surface-catalog section."""

    return "\n".join(
        (
            DETAIL_HEADING,
            "",
            "This table groups every callable PES and DPEM entry by chemical "
            "composition. Each row gives the exact surface name used by the "
            "Python and standalone-export interfaces.",
            "",
            DETAIL_START_MARKER,
            "",
            generated_catalog(),
            "",
            DETAIL_END_MARKER,
        )
    )


def updated_readme(original: str) -> str:
    """Return README text with both generated catalog sections normalized."""

    text = original
    if SYSTEM_HEADING in text:
        start, end = section_bounds(text, SYSTEM_HEADING)
    elif LEGACY_HEADING in text:
        start, end = section_bounds(text, LEGACY_HEADING)
    else:
        raise ValueError("README must contain a supported-systems section")
    text = text[:start]+generated_system_section()+"\n\n"+text[end:]
    if DETAIL_HEADING in text:
        start, end = section_bounds(text, DETAIL_HEADING)
        text = text[:start]+text[end:]
    return text.rstrip()+"\n\n"+generated_detail_section()+"\n"


def main() -> int:
    """Write or verify the README system and PES catalogs."""

    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    original = README.read_text()
    updated = updated_readme(original)
    if arguments.check:
        if original != updated:
            print("outdated: README.md system or PES catalog")
            return 1
    else:
        README.write_text(updated)
        print("README catalog surfaces: {}".format(
            len(json.loads(FIXTURE.read_text())["surfaces"])
        ))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
