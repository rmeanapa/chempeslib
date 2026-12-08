"""Tests for the clean-break ChemPESLib project identity."""

import unittest
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
FORMER_NAMESPACE = "chem" + "potpy"
PROVENANCE_FILES = {
    Path("CITATION.cff"),
    Path("HISTORY.txt"),
    Path("README.md"),
    Path("chempeslib/__init__.py"),
    Path("docs/EXTERNAL_DATA_MIGRATION.md"),
    Path("docs/MODERNIZATION.md"),
    Path("docs/PROJECT_IDENTITY.md"),
    Path("docs/releases/2.0.0.md"),
    Path("docs/releases/3.0.0.md"),
}
TEXT_SUFFIXES = {
    ".cff",
    ".f90",
    ".in",
    ".json",
    ".md",
    ".py",
    ".svg",
    ".txt",
    ".yaml",
    ".yml",
}
GENERATED_DIRECTORY_NAMES = {"build", "__pycache__"}


def is_generated_path( path: Path ) -> bool:
    """Return whether a repository-relative path is a generated artifact."""

    return any(
        part in GENERATED_DIRECTORY_NAMES or part.endswith(".egg-info")
        for part in path.parts
    )


class ProjectIdentityTests( unittest.TestCase ):
    def test_package_exposes_release_version( self ) -> None:
        import chempeslib
        from chempeslib._version import __version__

        self.assertEqual(chempeslib.__version__, __version__)

    def test_no_tracked_path_uses_the_former_namespace( self ) -> None:
        offenders = [
            str(path.relative_to(REPOSITORY_ROOT))
            for path in REPOSITORY_ROOT.rglob("*")
            if ".git" not in path.parts
            and not is_generated_path(path.relative_to(REPOSITORY_ROOT))
            and FORMER_NAMESPACE in path.name.lower()
        ]
        self.assertEqual(offenders, [])

    def test_active_sources_do_not_expose_the_former_namespace( self ) -> None:
        offenders = []
        for path in REPOSITORY_ROOT.rglob("*"):
            if not path.is_file():
                continue
            relative_path = path.relative_to(REPOSITORY_ROOT)
            if (
                ".git" in relative_path.parts
                or is_generated_path(relative_path)
                or relative_path in PROVENANCE_FILES
            ):
                continue
            if path.suffix.lower() not in TEXT_SUFFIXES and path.name not in {
                ".gitignore",
                "Makefile",
            }:
                continue
            if FORMER_NAMESPACE in path.read_text(errors="replace").lower():
                offenders.append(str(relative_path))
        self.assertEqual(offenders, [])


if __name__ == "__main__":
    unittest.main()
