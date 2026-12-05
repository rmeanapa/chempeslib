"""Tests for the compact system index and detailed README catalog."""

from types import SimpleNamespace
import re
import unittest

from scripts.generate_readme_catalog import (
    README,
    SYSTEM_INDEX_GROUPS,
    catalog_sources,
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

    def test_system_catalog_has_grouped_composition_counts(self) -> None:
        """Keep the upper catalog compact and free of surface-level detail."""

        catalog = generated_system_catalog()
        sources, _ = catalog_sources()
        system_names = {source.system_name for source in sources}
        rows = re.findall(
            r'<tr><td>(.*?)</td><td align="center">(\d+)</td></tr>',
            catalog,
        )
        self.assertEqual(catalog.count("<details>"), len(SYSTEM_INDEX_GROUPS))
        self.assertEqual(
            catalog.count("<th>System composition</th><th>Surfaces</th>"),
            len(SYSTEM_INDEX_GROUPS),
        )
        self.assertIn(
            "{} supported systems · {} callable surfaces".format(
                len(system_names), len(sources)
            ),
            catalog,
        )
        self.assertEqual(len(rows), len(system_names))
        self.assertEqual(len({composition for composition, _ in rows}), len(rows))
        self.assertEqual(sum(int(count) for _, count in rows), len(sources))
        self.assertIn('<td align="center">', catalog)
        self.assertNotIn("Surface name", catalog)
        self.assertIn("H<sub>3</sub>", catalog)
        self.assertIn("D<sub>2</sub>CO–H<sub>2</sub>", catalog)
        self.assertIn("HDCO–H<sub>2</sub>", catalog)
        c_group = catalog.split("<strong>C</strong>", 1)[1].split(
            "</details>", 1
        )[0]
        self.assertIn("C<sub>3</sub>H<sub>4</sub>O<sub>2</sub> (malonaldehyde)", c_group)

    def test_committed_readme_matches_the_generator(self) -> None:
        """Require both generated sections to be current and normalized."""

        original = README.read_text()
        self.assertEqual(updated_readme(original), original)


if __name__ == "__main__":
    unittest.main()
