"""Discover PES sources without relying on a hard-coded system list."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import re
from typing import Dict, Iterable, List, Optional, Tuple

SOURCE_SUFFIXES = {".f", ".f90", ".F", ".F90"}
NON_SYSTEM_DIRECTORIES = {"core"}
ENTRY_POINT_PATTERN = re.compile(
    r"^\s*(?:recursive\s+)?subroutine\s+(pes|dpem)\s*\(",
    re.IGNORECASE | re.MULTILINE,
)
SOURCE_FORM_OVERRIDES = {}


@dataclass(frozen=True)
class SurfaceSource:
    """Identify one Fortran source belonging to a CHEMPESLIB system."""

    system_name: str
    surface_name: str
    path: Path
    source_form: str
    entry_point: Optional[str]

    @property
    def is_surface( self ) -> bool:
        """Return whether the source exposes a CHEMPESLIB entry point."""

        return self.entry_point is not None


@lru_cache(maxsize=2048)
def _entry_point(path: Path, version: tuple) -> Optional[str]:
    """Cache only the entry-point name, invalidating on file edits and replacements."""
    match = ENTRY_POINT_PATTERN.search(path.read_text(errors="replace"))
    return match.group(1).lower() if match else None


def discover_surface_sources(
    package_root: Optional[Path] = None,
) -> Tuple[SurfaceSource, ...]:
    """Return every visible Fortran PES source in deterministic order."""

    root = package_root.resolve() if package_root is not None else Path(__file__).resolve().parents[2]
    sources = []
    for system_directory in sorted(root.iterdir()):
        if not system_directory.is_dir():
            continue
        if system_directory.name.startswith((".", "_")):
            continue
        if system_directory.name in NON_SYSTEM_DIRECTORIES:
            continue
        if not (system_directory / "__init__.py").is_file():
            continue
        for path in sorted(system_directory.iterdir()):
            if path.is_file() and path.suffix in SOURCE_SUFFIXES:
                stat = path.stat()
                version = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
                sources.append(
                    SurfaceSource(
                        system_name=system_directory.name,
                        surface_name=path.stem,
                        path=path,
                        source_form=SOURCE_FORM_OVERRIDES.get(
                            (system_directory.name, path.stem),
                            "free" if path.suffix.lower() == ".f90" else "fixed",
                        ),
                        entry_point=_entry_point(path, version),
                    )
                )
    return tuple(sources)


def duplicate_surface_sources(
    sources: Iterable[SurfaceSource],
) -> Dict[Tuple[str, str], Tuple[SurfaceSource, ...]]:
    """Return surfaces that have multiple competing source files."""

    grouped: Dict[Tuple[str, str], List[SurfaceSource]] = {}
    for source in sources:
        grouped.setdefault(
            (source.system_name, source.surface_name), []
        ).append(source)
    return {
        key: tuple(value)
        for key, value in grouped.items()
        if len(value) > 1
    }
