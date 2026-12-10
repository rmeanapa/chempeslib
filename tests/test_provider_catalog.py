"""Tests for the installed catalog used by all external bridges."""

import json
import unittest
from pathlib import Path

from chempeslib.core.catalog import get_surface_record, resolve_atom_symbols, surface_catalog


class ProviderCatalogTests(unittest.TestCase):
    def test_renamed_quintet_ozone_models(self):
        for suffix in ("2026", "AE_2026"):
            canonical = "O3_6_5app_" + suffix
            record = get_surface_record("O3", canonical)
            self.assertEqual(record.state_count, 6)
            self.assertTrue(record.analytic_gradient)
            for alias in ("O3_5app_" + suffix, "O3_6_5App_" + suffix):
                self.assertEqual(get_surface_record("O3", alias), record)

    def test_catalog_covers_every_callable_surface(self) -> None:
        records = surface_catalog()
        fixture = json.loads(
            (
                Path(__file__).resolve().parent
                / "data"
                / "all_surface_references.json"
            ).read_text()
        )["surfaces"]
        self.assertEqual(len(records), len(fixture))
        self.assertEqual(len({record.key for record in records}), len(fixture))

    def test_every_fixed_system_resolves_its_atom_symbols(self) -> None:
        for record in surface_catalog():
            if not record.variable_atom_count:
                with self.subTest(surface=record.key):
                    self.assertEqual(
                        len(resolve_atom_symbols(record)), record.atom_count
                    )

    def test_numerical_imports_do_not_advertise_analytic_gradients(self) -> None:
        expected = {
            "BeH2_2state_NN_2025_DPEM", "SiH2p_2state_NN_2024_DPEM", "CNH_VQZANOplus_2001",
            "H2S_AYT2_2016", "H2O_HOT_WAT_2020", "H2O_PES15K_2018", "HeCO_SAPT_1997",
        }
        numerical = {r.surface_name for r in surface_catalog() if not r.analytic_gradient}
        self.assertTrue(expected <= numerical, expected - numerical)

    def test_variable_system_accepts_explicit_symbols(self) -> None:
        record = next(
            item for item in surface_catalog() if item.system_name == "Aln"
        )
        self.assertEqual(resolve_atom_symbols(record, ["Al"] * 4), ("Al",) * 4)


if __name__ == "__main__":
    unittest.main()
