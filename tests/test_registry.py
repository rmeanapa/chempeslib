"""Tests for automatic CHEMPESLIB surface discovery."""

import json
import unittest
from pathlib import Path

from chempeslib.core.registry import (
    discover_surface_sources,
    duplicate_surface_sources,
)
from scripts.build_pes import SUPPORT_SOURCES


class RegistryTests( unittest.TestCase ):
    def test_discovers_library_sources( self ) -> None:
        sources = discover_surface_sources()
        self.assertGreater(len(sources), 300)
        self.assertGreater(len({source.system_name for source in sources}), 80)
        self.assertTrue(all(source.path.is_file() for source in sources))
        fixture = json.loads(
            (
                Path(__file__).resolve().parent
                / "data"
                / "all_surface_references.json"
            ).read_text()
        )["surfaces"]
        self.assertEqual(
            sum(source.entry_point == "pes" for source in sources),
            sum(record["entry_point"] == "pes" for record in fixture.values()),
        )
        self.assertEqual(
            sum(source.entry_point == "dpem" for source in sources),
            sum(record["entry_point"] == "dpem" for record in fixture.values()),
        )
        support_sources = {
            source.path.name for source in sources if not source.is_surface
        }
        declared_support_sources = {
            name for names in SUPPORT_SOURCES.values() for name in names
        }
        self.assertEqual(support_sources, declared_support_sources)

    def test_reports_competing_fixed_and_free_form_sources( self ) -> None:
        duplicates = duplicate_surface_sources(discover_surface_sources())
        self.assertEqual(duplicates, {})


if __name__ == "__main__":
    unittest.main()
