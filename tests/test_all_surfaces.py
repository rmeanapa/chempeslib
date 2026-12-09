"""Catalog-wide numerical regression tests for every callable PES."""

import concurrent.futures
import hashlib
import json
import math
import re
import shutil
import tempfile
import unittest
from pathlib import Path

from chempeslib.core.registry import discover_surface_sources
from scripts.capture_library_references import (
    REGRESSION_GEOMETRY_COUNT,
    capture_source,
)
from scripts.check_numerical_regression import (
    RELATIVE_TOLERANCE,
    absolute_tolerance,
)


class AllSurfaceRegressionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.repository = Path(__file__).resolve().parents[1]
        fixture = cls.repository / "tests" / "data" / \
            "all_surface_references.json"
        cls.references = json.loads(fixture.read_text())["surfaces"]
        cls.sources = {
            "{}/{}".format(source.system_name, source.surface_name): source.path
            for source in discover_surface_sources()
            if source.is_surface
        }

    def test_fixture_covers_the_callable_catalog(self) -> None:
        self.assertGreater(len(self.references), 0)
        self.assertEqual(set(self.references), set(self.sources))
        for key, reference in self.references.items():
            with self.subTest(surface=key):
                values_per_geometry = (
                    reference["nstates"]**2
                    if reference["entry_point"] == "dpem"
                    else reference["nstates"]
                )
                self.assertEqual(
                    len(reference["values"]),
                    REGRESSION_GEOMETRY_COUNT*values_per_geometry,
                )

    def test_fixture_tracks_the_authoritative_sources(self) -> None:
        for key, source in self.sources.items():
            with self.subTest(surface=key):
                digest = hashlib.sha256(source.read_bytes()).hexdigest()
                self.assertEqual(
                    self.references[key]["source_sha256"], digest
                )

    def test_legacy_storage_and_setup_constructs_are_absent(self) -> None:
        definitions = 0
        calls = 0
        common_blocks = 0
        block_data_units = 0
        entry_points = 0
        for source in (self.repository / "chempeslib").rglob("*.f90"):
            text = source.read_text(errors="replace")
            definitions += len(re.findall(
                r"(?im)^\s*subroutine\s+prepot[a-z0-9_]*\b",
                text,
            ))
            calls += len(re.findall(
                r"(?im)^\s*call\s+prepot[a-z0-9_]*\b",
                text,
            ))
            common_blocks += len(re.findall(r"(?im)^\s*common\b", text))
            block_data_units += len(re.findall(
                r"(?im)^\s*block\s+data\b",
                text,
            ))
            entry_points += len(re.findall(r"(?im)^\s*entry\b", text))
        self.assertEqual(definitions, 0)
        self.assertEqual(calls, 0)
        self.assertEqual(common_blocks, 0)
        self.assertEqual(block_data_units, 0)
        self.assertEqual(entry_points, 0)

    def test_public_evaluators_use_codata_conversions(self) -> None:
        rounded_boundary_factor = re.compile(
            r"(?i)(?:51\.422067(?:d0)?|23\.0609(?:d0)?|"
            r"8065\.7112013(?:d0)?|0?\.529177211d0|27\.211386d0)"
        )
        sensitive_fit_exceptions = {
            "C6H5SH/C6H5SH_APRP",
            "C6H5SH/C6H5SH_APRP_DPEM",
            "C7H8S/C7H8S_APRP",
            "C7H8S/C7H8S_APRP_DPEM",
            "C7H8S/C7H8S_III_APRP",
            "C7H8S/C7H8S_III_APRP_DPEM",
            "C7H8S/C7H8S_S22_APRP",
            "C7H8S/C7H8S_S22_APRP_DPEM",
            "C7H8S/C7H8S_IA_APRP",
            "C7H8S/C7H8S_IA_APRP_DPEM",
            "C7H8S/C7H8S_II_APRP",
            "C7H8S/C7H8S_II_APRP_DPEM",
            "C7H8S/C7H8S_S18_APRP",
            "C7H8S/C7H8S_S18_APRP_DPEM",
            "C7H8S/C7H8S_S20_APRP",
            "C7H8S/C7H8S_S20_APRP_DPEM",
            "C7H8S/C7H8S_S25_APRP",
            "C7H8S/C7H8S_S25_APRP_DPEM",
        }
        actual_exceptions = set()
        for key, source in self.sources.items():
            text = source.read_text(errors="replace")
            match = re.search(
                r"(?ims)^\s*(?:recursive\s+)?subroutine\s+evaluate\b.*?"
                r"^\s*end(?:\s+subroutine(?:\s+evaluate)?)?\s*$",
                text,
            )
            self.assertIsNotNone(match, key)
            evaluator = "\n".join(
                line.split("!", 1)[0] for line in match.group().splitlines()
            )
            with self.subTest(surface=key):
                self.assertNotRegex(evaluator, rounded_boundary_factor)
            if "use chempeslib_legacy_units" in evaluator.lower():
                actual_exceptions.add(key)
                self.assertIn(
                    "published_bohr_to_angstrom => legacy_bohr_to_angstrom",
                    evaluator.lower(),
                )
        self.assertEqual(actual_exceptions, sensitive_fit_exceptions)

    def test_matrix_products_use_intrinsic_matmul(self) -> None:
        legacy_helpers = re.compile(
            r"(?im)^\s*(?:subroutine|call)\s+"
            r"(?:mult|matmult|matvect|mproduct)\b"
        )
        for source in sorted(
            (self.repository / "chempeslib").rglob("*.f90")
        ):
            with self.subTest(source=source.name):
                self.assertIsNone(
                    legacy_helpers.search(source.read_text(errors="replace"))
                )

    def test_vector_operations_use_core_and_intrinsics(self) -> None:
        legacy_helpers = re.compile(
            r"(?im)^\s*(?:(?:real\([^)]*\)\s+)?function|subroutine|call)\s+"
            r"(?:anorm|crosprod|dotprod|sprod|xprod|xprod1)\b"
        )
        for source in sorted(
            (self.repository / "chempeslib").rglob("*.f90")
        ):
            with self.subTest(source=source.name):
                self.assertIsNone(
                    legacy_helpers.search(source.read_text(errors="replace"))
                )

    def test_symmetric_diagonalization_uses_core(self) -> None:
        legacy_helpers = re.compile(
            r"(?im)^\s*(?:subroutine|call)\s+(?:diagonalize|eign)\b|"
            r"^\s*call\s+dsyev\b"
        )
        for source in sorted(
            (self.repository / "chempeslib").rglob("*.f90")
        ):
            if source.parent.name == "core":
                continue
            with self.subTest(source=source.name):
                self.assertIsNone(
                    legacy_helpers.search(source.read_text(errors="replace"))
                )

    def test_spline_interpolation_uses_core(self) -> None:
        legacy_helpers = re.compile(
            r"(?im)^\s*(?:subroutine|call)\s+"
            r"(?:spline|splint|splnin)\b"
        )
        for source in sorted(
            (self.repository / "chempeslib").rglob("*.f90")
        ):
            if source.parent.name == "core":
                continue
            with self.subTest(source=source.name):
                self.assertIsNone(
                    legacy_helpers.search(source.read_text(errors="replace"))
                )

    def test_neural_network_and_dispersion_algorithms_use_core(self) -> None:
        local_activation = re.compile(
            r"(?im)^\s*function\s+tranfun\d*\s*\("
        )
        local_dispersion_kernel = re.compile(
            r"(?im)^\s*subroutine\s+edisp\s*\("
        )
        local_dispersion_table = re.compile(r"(?i)r2r4\s*\(\s*1\s*:\s*94")
        for key, source in self.sources.items():
            with self.subTest(surface=key):
                source_text = source.read_text(errors="replace")
                self.assertIsNone(local_activation.search(source_text))
                self.assertIsNone(local_dispersion_kernel.search(source_text))
                self.assertIsNone(local_dispersion_table.search(source_text))
                if re.search(r"(?im)^\s*subroutine\s+d3disp\s*\(", source_text):
                    self.assertIn("use chempeslib_dispersion", source_text)
                if "apply_activation(" in source_text or re.search(
                    r"(?im)^\s*subroutine\s+evaluate_network\s*\(",
                    source_text,
                ):
                    self.assertIn("use chempeslib_neural_network", source_text)

    def test_migrated_fits_have_no_initialization_lifecycle(self) -> None:
        targets = (
            self.repository / "chempeslib" / "H3" / "chempeslib_h3_2002_basis.f90",
            self.sources["ClH2/ClH2_LEPS_ALTG2_1996"],
            self.sources["ClH2/ClH2_LEPS_STSBLTG1_1989"],
            self.sources["ClH2/ClH2_LEPS_STSBLTG2_1989"],
            self.sources["ClH2/ClH2_LEPS_GTM4_1982"],
            self.sources["ClH2/ClH2_LEPS_TTGI1_1985"],
            self.sources["ClH2/ClH2_LEPS_TTGI2_1985"],
            *(self.sources["ClH2/{}".format(name)] for name in (
                "ClH2_LEPS_GTM1_1981",
                "ClH2_LEPS_GTM2_1981",
                "ClH2_LEPS_GTM3_1981",
                "ClH2_LEPS_KNPRY_1966",
                "ClH2_LEPS_PK1_1966",
                "ClH2_LEPS_PK2_1966",
                "ClH2_LEPS_SPK_1973",
            )),
            self.sources["OH2/OH2_LEPS_JW1977"],
            self.sources["OH2/OH2_LEPS_JWS1985"],
            self.sources["Cl2H/Cl2H_LEPS_KNPRY_1966"],
            self.sources["Cl2H/Cl2H_LEPS_BCMR_1983"],
            self.sources["Cl2H/Cl2H_LEPS_PK2_1987"],
            self.sources["Cl2H/Cl2H_LEPS_PK3_1987"],
            *(self.sources["FH2/{}".format(name)] for name in (
                "FH2_LEPS_M5SK_1966",
                "FH2_LEPS_M5_1991",
                "FH2_LEPS_NO1_1984",
                "FH2_LEPS_SK_1980",
            )),
            self.sources["F2H/F2H_LEPS_KNPRY_1966"],
            self.sources["BrH2/BrH2_LEPS_W_1959"],
            *(self.sources["BrHCl/BrHCl_LEPS{}".format(index)] for index in range(1, 4)),
            self.sources["IH2/IH2_LEPS_PPW1_1974"],
            self.sources["IH2/IH2_LEPS_KNPRY_1966"],
            self.sources["I2H/I2H_LEPS_PT1_1971"],
            self.sources["I2H/I2H_LEPS_PT2_1971"],
            self.sources["NH3/NH3_GEN_FFW1_2006"],
            self.sources["NH3/NH3_GEN_FFW1_2006_DPEM"],
            self.sources["NH3/NH3_GEN_FFW2_2007"],
            self.sources["NH3/NH3_GEN_FFW2_2007_DPEM"],
            self.sources["H2OBr/H2OBr_PIP"],
            *(self.sources["H3/{}".format(name)] for name in (
                "H3_GEN_A2_2002",
                "H3_GEN_A3_2002",
                "H3_GEN_A4_2002",
                "H3_GEN_CCI_2002",
            )),
            *(source for key, source in self.sources.items()
              if key.startswith("MCH/")),
            *(source for key, source in self.sources.items()
              if key.startswith("YRH/")),
            *(source for key, source in self.sources.items()
              if key.startswith("MXH/")),
            *(source for key, source in self.sources.items()
              if key.startswith("NaH2/")),
            *(source for key, source in self.sources.items()
              if key.startswith("LiFH/")),
            *(source for key, source in self.sources.items()
              if key.startswith("NaFH/")),
            self.sources["H3/H3_GEN_BKMP_1991"],
            self.sources["H3/H3_GEN_BH_2009"],
            self.sources["H3/H3_GEN_PK2_1964"],
            self.sources["BrH2/BrH2_LEPS_LTBZ2_1995"],
            self.sources["BrH2/BrH2_LEPS_LTBZ2_1995_DPEM"],
            self.sources["CH3OH/CH3OH_PIP"],
            self.sources["CH4_H2O_H2O/CH4_H2O_H2O_PIP"],
            self.sources["HOCO_Ar/HOCO_Ar_PIP"],
            self.sources["O2H/O2H_GEN"],
        )
        for source in targets:
            with self.subTest(source=source.name):
                self.assertNotRegex(
                    source.read_text(errors="replace"),
                    r"(?im)\b(?:prepot[a-z0-9_]*|initialize_h3_basis|"
                    r"initialize_only|first_time_data|first_time_diag)\b",
                )

    def test_triatomic_internal_kernels_use_shared_driver(self) -> None:
        targets = (
            self.sources["BrH2/BrH2_LEPS_W_1959"],
            *(self.sources["BrHCl/BrHCl_LEPS{}".format(index)] for index in range(1, 4)),
            *(self.sources["Cl2H/{}".format(name)] for name in (
                "Cl2H_LEPS_BCMR_1983",
                "Cl2H_LEPS_KNPRY_1966",
                "Cl2H_LEPS_PK2_1987",
                "Cl2H_LEPS_PK3_1987",
            )),
            *(self.sources["ClH2/{}".format(name)] for name in (
                "ClH2_LEPS_GTM1_1981",
                "ClH2_LEPS_GTM2_1981",
                "ClH2_LEPS_GTM3_1981",
                "ClH2_LEPS_KNPRY_1966",
                "ClH2_LEPS_PK1_1966",
                "ClH2_LEPS_PK2_1966",
                "ClH2_LEPS_SPK_1973",
            )),
            self.sources["F2H/F2H_LEPS_KNPRY_1966"],
            *(self.sources["FH2/{}".format(name)] for name in (
                "FH2_LEPS_M5SK_1966",
                "FH2_LEPS_M5_1991",
                "FH2_LEPS_NO1_1984",
                "FH2_LEPS_SK_1980",
            )),
            self.sources["I2H/I2H_LEPS_PT1_1971"],
            self.sources["I2H/I2H_LEPS_PT2_1971"],
            self.sources["IH2/IH2_LEPS_KNPRY_1966"],
            self.sources["IH2/IH2_LEPS_PPW1_1974"],
            self.sources["OH2/OH2_LEPS_JW1977"],
            self.sources["OH2/OH2_LEPS_JWS1985"],
        )
        self.assertEqual(len(targets), 26)
        for source in targets:
            with self.subTest(source=source.name):
                text = source.read_text(errors="replace")
                self.assertRegex(
                    text,
                    r"(?im)^\s*use\s+chempeslib_internal_coordinates,\s*"
                    r"only:\s*finalize_legacy_triatomic_surface,\s*&\s*$",
                )
                self.assertRegex(
                    text,
                    r"(?im)^\s*&\s*prepare_legacy_triatomic_coordinates\s*$",
                )
                self.assertRegex(
                    text,
                    r"(?im)^\s*call\s+prepare_legacy_triatomic_coordinates\("
                    r"x,\s*distances_bohr,\s*distance_jacobian\)\s*$",
                )
                self.assertRegex(
                    text,
                    r"(?im)^\s*call\s+finalize_legacy_triatomic_surface\(",
                )
                self.assertRegex(
                    text,
                    r"(?im)^\s*pure\s+subroutine\s+evaluate_internal\(",
                )
                self.assertNotRegex(text, r"(?im)^\s*(?:subroutine|call)\s+pot\b")

    def test_all_pair_distance_kernels_use_shared_geometry(self) -> None:
        distance_targets = (
            self.sources["C2H2N2O/C2H2N2O_PIPNN"],
            self.sources["C2H2O/C2H2O_PIPNN"],
            self.sources["CH2O/CH2O_PIPNN"],
            self.sources["CH2O2/CH2O2_PIPNN"],
            self.sources["CH4OCl/CH4OCl_PIPNN"],
            self.sources["CH4OF/CH4OF_PIPNN"],
            self.sources["ClH2O/ClH2O_PIPNN"],
            self.sources["FH2O/FH2O_PIPNN"],
            self.sources["FH2O/FH2O_SOC_PIPNN"],
            self.sources["H3ClO/H3ClO_PIPNN"],
            self.sources["H3S/H3S_PIPNN"],
            self.sources["HClOH/HClOH_PIPNN"],
            self.sources["HO3/HO3_PIPNN"],
            self.sources["K2Rb2/K2Rb2_PIPNN"],
            self.sources["N4/N4_1A_PIPNN"],
            self.sources["O2H3/O2H3_PIPNN"],
        )
        jacobian_targets = (
            self.sources["N2O2/N2O2_3A_PIP"],
            self.sources["N2O2/N2O2_3A_ZV"],
            self.sources["N4/N4_1A_PIP"],
            self.sources["N4/N4_1A_PIPNN"],
            self.sources["N4/N4_1A_PIP_2013"],
            self.sources["N4/N4_1A_ZV"],
            self.sources["O4/O4_quintet"],
            self.sources["O4/O4_quintet_ZV"],
            self.sources["O4/O4_singlet"],
            self.sources["O4/O4_singlet_ZV"],
            self.sources["O4/O4_triplet_ZV"],
            self.sources["O4/O4_triplet_v2"],
            self.sources["OH3/OH3_PIP_FFW1_2019"],
            self.sources["OH3/OH3_PIP_FFW1_2019_DPEM"],
            self.sources["OH3/OH3_PIP_FFW2_2022"],
            self.sources["OH3/OH3_PIP_FFW2_2022_DPEM"],
            self.sources["H3S/H3S_PIPNN"],
        )
        for source in distance_targets:
            with self.subTest(operation="distances", source=source.name):
                text = source.read_text(errors="replace")
                self.assertRegex(
                    text,
                    r"(?im)^\s*call\s+all_pair_distances\(",
                )
        for source in jacobian_targets:
            with self.subTest(operation="jacobian", source=source.name):
                text = source.read_text(errors="replace")
                self.assertRegex(
                    text,
                    r"(?im)^\s*call\s+all_pair_distance_jacobian\(",
                )
        coco = self.sources["COCO/COCO_PIPNN"].read_text(errors="replace")
        self.assertRegex(
            coco,
            r"(?im)^\s*call\s+all_pair_distances_and_jacobian\(",
        )
        self.assertRegex(
            coco,
            r"(?im)^\s*call\s+transform_internal_gradient_to_cartesian\(",
        )

    def test_distance_derivative_adapters_are_centralized(self) -> None:
        legacy_adapters = re.compile(
            r"(?im)^\s*subroutine\s+"
            r"(?:convert_xyz_to_r|grad_r_to_xyz|nac_r_to_xyz)\b"
        )
        manual_jacobian = re.compile(
            r"(?im)^\s*(?!\!)\w*drdx\s*\([^\n]*\)\s*=\s*"
            r"\([^\n]*-[^\n]*\)\s*/"
        )
        manual_chain_rule = re.compile(
            r"(?im)^\s*(?!\!)(?:dvdx|dedx|dgdx|cartesian_gradient)\s*"
            r"\([^\n]*\)\s*=\s*[^\n]*\+[^\n]*(?:drdx|dqdx|jacob)"
        )
        manual_flatten = re.compile(
            r"(?ims)^\s*do\s+\w+\s*=\s*1\s*,\s*(?:natom|natoms|[0-9]+)"
            r"[\s\S]{0,250}?\(\s*3\s*\*\s*\([^\n]*-\s*1\)\s*\+\s*1"
        )
        component_major_exceptions = {
            self.sources["CH5/CH5_GEN_J1_1987"],
            self.sources["CH5/CH5_GEN_J2_1987"],
        }
        for source in self.sources.values():
            text = source.read_text(errors="replace")
            with self.subTest(source=source.name, operation="adapters"):
                self.assertNotRegex(text, legacy_adapters)
            with self.subTest(source=source.name, operation="chain_rule"):
                self.assertNotRegex(text, manual_chain_rule)
            with self.subTest(source=source.name, operation="flatten"):
                self.assertNotRegex(text, manual_flatten)
            if source not in component_major_exceptions:
                with self.subTest(source=source.name, operation="jacobian"):
                    self.assertNotRegex(text, manual_jacobian)

    def test_every_surface_has_one_private_owner_module(self) -> None:
        for key, source in self.sources.items():
            with self.subTest(surface=key):
                owner = "chempeslib_{}_pes".format(
                    re.sub(r"[^a-z0-9_]", "_", source.stem.lower())
                )
                text = source.read_text()
                modules = re.findall(
                    r"^\s*module\s+{}\b".format(re.escape(owner)),
                    text,
                    flags=re.IGNORECASE | re.MULTILINE,
                )
                self.assertEqual(len(modules), 1)
                body = re.search(
                    r"^\s*module\s+{}\b(.*?)"
                    r"^\s*end\s+module\s+{}\b".format(
                        re.escape(owner), re.escape(owner)
                    ),
                    text,
                    flags=re.IGNORECASE | re.MULTILINE | re.DOTALL,
                )
                self.assertIsNotNone(body)
                self.assertRegex(body.group(1), r"(?im)^\s*private\s*$")
                self.assertRegex(
                    body.group(1),
                    r"(?im)^\s*public\s*::\s*evaluate\s*$",
                )

    def test_owner_only_surfaces_have_no_external_helpers(self) -> None:
        for key, source in self.sources.items():
            with self.subTest(surface=key):
                owner = "chempeslib_{}_pes".format(
                    re.sub(r"[^a-z0-9_]", "_", source.stem.lower())
                )
                text = source.read_text()
                module = re.search(
                    r"^\s*module\s+{}\b.*?"
                    r"^\s*end\s+module\s+{}\s*$".format(
                        re.escape(owner), re.escape(owner)
                    ),
                    text,
                    flags=re.IGNORECASE | re.MULTILINE | re.DOTALL,
                )
                self.assertIsNotNone(module)
                outside = text[:module.start()]+text[module.end():]
                adapter = re.search(
                    r"^!>\s*@brief\s+.*?Python-facing.*?\s+(?:PES|DPEM)\s+entry point\..*?"
                    r"^\s*end\s+subroutine(?:\s+(?:pes|dpem))?\s*$",
                    outside,
                    flags=re.IGNORECASE | re.MULTILINE | re.DOTALL,
                )
                self.assertIsNotNone(adapter)
                outside = outside[:adapter.start()]+outside[adapter.end():]
                if re.search(
                    r"^\s*(?:module\s+(?!procedure\b)|block\s+data\b)",
                    outside,
                    flags=re.IGNORECASE | re.MULTILINE,
                ):
                    continue
                self.assertNotRegex(
                    outside,
                    r"(?im)^\s*(?:subroutine|"
                    r"(?:(?:double\s+precision|real(?:\([^)]*\))?|"
                    r"integer)\s+)?function)\b",
                )

    def test_every_surface_matches_its_reference_outputs(self) -> None:
        compiler = shutil.which("gfortran")
        if compiler is None:
            self.skipTest("gfortran is not available")
        sources = [self.sources[key] for key in sorted(self.references)]
        with tempfile.TemporaryDirectory(
            prefix="chempeslib-all-surfaces-"
        ) as tmp:
            work_root = Path(tmp)
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
                results = list(pool.map(
                    lambda source: capture_source(
                        compiler, source, work_root
                    ),
                    sources,
                ))
        for result in results:
            with self.subTest(surface=result.key):
                self.assertFalse(result.error, result.error)
                expected_record = self.references[result.key]
                for field in ("entry_point", "natoms", "nstates", "signature"):
                    self.assertEqual(
                        result.record[field], expected_record[field]
                    )
                expected = expected_record["values"]
                actual = result.record["values"]
                self.assertEqual(len(actual), len(expected))
                for expected_value, actual_value in zip(expected, actual):
                    if expected_value == actual_value:
                        continue
                    expected_number = float(expected_value)
                    actual_number = float(actual_value)
                    if (
                        abs(expected_number) < 1.0e-300
                        and abs(actual_number) < 1.0e-300
                    ):
                        continue
                    self.assertTrue(math.isclose(
                        actual_number,
                        expected_number,
                        rel_tol=RELATIVE_TOLERANCE,
                        abs_tol=absolute_tolerance(result.key),
                    ))


if __name__ == "__main__":
    unittest.main()
