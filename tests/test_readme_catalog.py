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

    def test_system_catalog_has_composition_and_count_columns(self) -> None:
        """Keep the upper catalog readable and free of surface-level detail."""

        catalog = generated_system_catalog()
        self.assertIn("<th>System composition</th>", catalog)
        self.assertIn("<th>Available surfaces</th>", catalog)
        self.assertNotIn("<th>System</th><th>System</th>", catalog)
        self.assertNotIn("Surface name", catalog)
        self.assertIn("H<sub>3</sub>", catalog)

    def test_committed_readme_matches_the_generator(self) -> None:
        """Require both generated sections to be current and normalized."""

        original = README.read_text()
        self.assertEqual(updated_readme(original), original)


if __name__ == "__main__":
    unittest.main()
