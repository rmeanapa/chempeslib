"""Tests for the compact system index and detailed README catalog."""

from types import SimpleNamespace
import unittest

from scripts.generate_readme_catalog import (
    README,
    generated_system_catalog,
    surface_sort_key,
    surface_year,
    updated_readme,
)


class ReadmeCatalogTests(unittest.TestCase):
    """Keep the generated README catalogs compact and deterministic."""

    def test_surface_year_uses_the_newest_encoded_year(self) -> None:
        """Recognize dated names without assigning dates to legacy names."""

        self.assertEqual(surface_year("PES_2019_revision_2024"), 2024)
        self.assertIsNone(surface_year("PES_LEGACY"))

    def test_dated_surfaces_sort_newest_first(self) -> None:
        """Place undated names after chronologically ordered dated names."""

        sources = [
            SimpleNamespace(surface_name="PES_LEGACY"),
            SimpleNamespace(surface_name="PES_2019"),
            SimpleNamespace(surface_name="PES_2025"),
        ]
        ordered = sorted(sources, key=surface_sort_key)
        self.assertEqual(
            [source.surface_name for source in ordered],
            ["PES_2025", "PES_2019", "PES_LEGACY"],
        )

    def test_system_catalog_contains_only_compact_system_cells(self) -> None:
        """Keep surface-level columns out of the upper README table."""

        catalog = generated_system_catalog()
        self.assertEqual(catalog.count("<th>System</th>"), 4)
        self.assertNotIn("Surface name", catalog)
        self.assertIn("<code>H3</code>", catalog)

    def test_committed_readme_matches_the_generator(self) -> None:
        """Require both generated sections to be current and normalized."""

        original = README.read_text()
        self.assertEqual(updated_readme(original), original)


if __name__ == "__main__":
    unittest.main()
