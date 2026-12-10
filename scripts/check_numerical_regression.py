#!/usr/bin/env python3
"""Reject numerical changes to any released CHEMPESLIB surface."""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import os
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT))

from chempeslib.core.catalog import RENAMED_SURFACE_KEYS
from chempeslib.core.registry import discover_surface_sources
from scripts.capture_library_references import BASELINE_VERSION, capture_source

DEFAULT_FIXTURE = REPOSITORY_ROOT / "tests" / "data" / \
    "all_surface_references.json"
METADATA_FIELDS = ("entry_point", "natoms", "nstates", "signature")
# Different supported compiler targets can round an identical operation at a
# procedure boundary differently even at -O0. The absolute limit covers the
# observed sub-nanoelectronvolt variation while remaining far below any
# chemically meaningful change; the relative limit remains stricter for
# larger values.
RELATIVE_TOLERANCE = 1.0e-11
ABSOLUTE_TOLERANCE = 5.0e-10
SURFACE_ABSOLUTE_TOLERANCES = {
    # The rebuilt CH2O fit contracts coefficients from an ill-conditioned
    # DGELSS problem. Compensated accumulation limits the observed supported-
    # compiler spread to 1.5e-8 eV across the 3,200-term expansion.
    "CH2O/CH2O_RKHS": 5.0e-8,
    # Intel and ARM GNU Fortran reduce the 36,000 sGDML kernel terms in a
    # different order. The largest observed difference is 3.862e-9 eV.
    "H3O2m/H3O2m_sGDML_2024": 5.0e-9,
    # x86 and ARM round a center distance one ULP apart before this
    # cancellation-sensitive 8,075-term RKHS contraction. The largest
    # observed output difference is 8.574e-10 eV.
    "H6/H6_paraH2_3B_RKHS_2022": 1.0e-9,
}
MAX_WORKFLOW_ANNOTATIONS = 50


def absolute_tolerance(key: str) -> float:
    """Return the reviewed cross-platform absolute tolerance for one PES."""

    return SURFACE_ABSOLUTE_TOLERANCES.get(key, ABSOLUTE_TOLERANCE)


def escape_workflow_command(value: str) -> str:
    """Escape text for the data field of a GitHub workflow command."""

    return value.replace("%", "%25").replace("\r", "%0D").replace(
        "\n", "%0A"
    )


def emit_workflow_annotations(diagnostics: List[str]) -> None:
    """Expose regression details as GitHub check annotations when in Actions."""

    if os.environ.get("GITHUB_ACTIONS") != "true":
        return
    for diagnostic in diagnostics[:MAX_WORKFLOW_ANNOTATIONS]:
        print(
            "::error title=CHEMPESLIB numerical regression::{}".format(
                escape_workflow_command(diagnostic)
            )
        )
    omitted = len(diagnostics) - MAX_WORKFLOW_ANNOTATIONS
    if omitted > 0:
        print(
            "::error title=CHEMPESLIB numerical regression::{}".format(
                "{} additional diagnostics omitted".format(omitted)
            )
        )


def load_fixture(path: Path) -> Tuple[Optional[int], Dict[str, dict]]:
    """Load the baseline version and surface mapping from one fixture."""

    try:
        document = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as error:
        raise ValueError("cannot read {}: {}".format(path, error)) from error
    surfaces = document.get("surfaces")
    if not isinstance(surfaces, dict) or not surfaces:
        raise ValueError("{} has no non-empty 'surfaces' mapping".format(path))
    version = document.get("baseline_version")
    if version is not None and not isinstance(version, int):
        raise ValueError("{} has an invalid baseline_version".format(path))
    return version, surfaces


def select_baseline(
    baseline_version: Optional[int],
    baseline: Dict[str, dict],
    current_version: Optional[int],
    current: Dict[str, dict],
) -> Tuple[Dict[str, dict], bool]:
    """Select the immutable baseline or one approved version transition.

    During a version transition, records deliberately changed in the current
    fixture use those approved values. Unchanged records retain values captured
    from the base revision on the same runner, which prevents a fixture created
    on one architecture from becoming another architecture's baseline.
    """

    if current_version != BASELINE_VERSION:
        raise ValueError(
            "current fixture must declare baseline_version {}".format(
                BASELINE_VERSION
            )
        )
    if baseline_version is None:
        return current, True
    # A pure upstream rename retains the protected values from the base revision.
    if any(old in baseline for old in RENAMED_SURFACE_KEYS):
        baseline = baseline.copy()
        for old, new in RENAMED_SURFACE_KEYS.items():
            if old in baseline:
                if new in baseline:
                    raise ValueError("base fixture has both names for {}".format(new))
                baseline[new] = baseline.pop(old)
    if baseline_version == BASELINE_VERSION-1:
        selected = dict(baseline)
        compared_fields = METADATA_FIELDS+("values",)
        for key, current_record in current.items():
            previous_record = baseline.get(key)
            if previous_record is None or any(
                previous_record.get(field) != current_record.get(field)
                for field in compared_fields
            ):
                selected[key] = current_record
        return selected, True
    if baseline_version != BASELINE_VERSION:
        raise ValueError(
            "base fixture uses unsupported baseline_version {}".format(
                baseline_version
            )
        )
    return baseline, False


def compare_records(
    key: str,
    actual: dict,
    expected: dict,
) -> Tuple[List[str], int]:
    """Return diagnostics and the number of numerical values compared."""

    diagnostics = []
    for field in METADATA_FIELDS:
        if actual.get(field) != expected.get(field):
            diagnostics.append(
                "{}: {} changed from {!r} to {!r}".format(
                    key, field, expected.get(field), actual.get(field)
                )
            )
    expected_values = expected.get("values")
    actual_values = actual.get("values")
    if not isinstance(expected_values, list) or not isinstance(
        actual_values, list
    ):
        diagnostics.append("{}: reference values are not arrays".format(key))
        return diagnostics, 0
    if len(actual_values) != len(expected_values):
        diagnostics.append(
            "{}: value count changed from {} to {}".format(
                key, len(expected_values), len(actual_values)
            )
        )
        return diagnostics, min(len(expected_values), len(actual_values))
    for index, (expected_text, actual_text) in enumerate(
        zip(expected_values, actual_values)
    ):
        try:
            expected_number = float(expected_text)
            actual_number = float(actual_text)
        except (TypeError, ValueError):
            diagnostics.append(
                "{}: value {} is not numeric: expected {!r}, got {!r}".format(
                    key, index, expected_text, actual_text
                )
            )
            continue
        if not math.isfinite(expected_number) or not math.isfinite(
            actual_number
        ):
            diagnostics.append(
                "{}: value {} is non-finite: expected {!r}, got {!r}".format(
                    key, index, expected_text, actual_text
                )
            )
            continue
        if expected_text == actual_text:
            continue
        if (
            abs(expected_number) < 1.0e-300
            and abs(actual_number) < 1.0e-300
        ):
            continue
        if not math.isclose(
            actual_number,
            expected_number,
            rel_tol=RELATIVE_TOLERANCE,
            abs_tol=absolute_tolerance(key),
        ):
            diagnostics.append(
                "{}: value {} changed from {} to {}".format(
                    key, index, expected_text, actual_text
                )
            )
    return diagnostics, len(expected_values)


def comparison_record(
    key: str,
    baseline: Dict[str, dict],
    current_fixture: Dict[str, dict],
) -> dict:
    """Return the protected record, including reviewed values for a new PES."""

    if key in baseline:
        return baseline[key]
    return current_fixture[key]


def main() -> int:
    """Compile every current PES and compare it with an immutable baseline."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--baseline",
        type=Path,
        required=True,
        help="reference fixture extracted from the base Git revision",
    )
    parser.add_argument(
        "--current-fixture",
        type=Path,
        default=DEFAULT_FIXTURE,
        help="current fixture, used only for newly added surfaces",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=min(4, os.cpu_count() or 1),
    )
    parser.add_argument("--runtime-checks", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    compiler = shutil.which("gfortran")
    if compiler is None:
        parser.error("gfortran is required")
    try:
        baseline_version, base_fixture = load_fixture(args.baseline.resolve())
        current_version, current_fixture = load_fixture(
            args.current_fixture.resolve()
        )
        baseline, bootstrapped = select_baseline(
            baseline_version,
            base_fixture,
            current_version,
            current_fixture,
        )
    except ValueError as error:
        parser.error(str(error))

    sources = {
        "{}/{}".format(item.system_name, item.surface_name): item.path
        for item in discover_surface_sources()
        if item.is_surface
    }
    diagnostics = []
    missing_current_records = sorted(set(sources) - set(current_fixture))
    stale_current_records = sorted(set(current_fixture) - set(sources))
    removed_baseline_surfaces = sorted(set(baseline) - set(sources))
    for key in missing_current_records:
        diagnostics.append("{}: missing from the current fixture".format(key))
    for key in stale_current_records:
        diagnostics.append("{}: current fixture has no matching PES".format(key))
    for key in removed_baseline_surfaces:
        diagnostics.append("{}: released PES was removed".format(key))
    if diagnostics:
        for diagnostic in diagnostics:
            print("FAIL {}".format(diagnostic))
        emit_workflow_annotations(diagnostics)
        return 1

    ordered_sources = [sources[key] for key in sorted(sources)]
    with tempfile.TemporaryDirectory(
        prefix="chempeslib-numerical-regression-"
    ) as tmp:
        work_root = Path(tmp)
        with concurrent.futures.ThreadPoolExecutor(
            max_workers=args.jobs
        ) as executor:
            results = list(executor.map(
                lambda source: capture_source(
                    compiler,
                    source,
                    work_root,
                    runtime_checks=args.runtime_checks,
                ),
                ordered_sources,
            ))

    numerical_values = 0
    new_surfaces = 0
    for result in results:
        if result.error:
            diagnostics.append(result.error)
            continue
        expected = comparison_record(
            result.key, baseline, current_fixture
        )
        if result.key not in baseline:
            new_surfaces += 1
        record_diagnostics, compared = compare_records(
            result.key, result.record, expected
        )
        diagnostics.extend(record_diagnostics)
        numerical_values += compared

    print("surfaces_checked: {}".format(len(results)))
    print("baseline_version: {}".format(BASELINE_VERSION))
    print("baseline_bootstrap: {}".format("yes" if bootstrapped else "no"))
    print("baseline_surfaces: {}".format(len(baseline)))
    print("new_surfaces: {}".format(new_surfaces))
    print("numerical_values_checked: {}".format(numerical_values))
    print("numerical_regressions: {}".format(len(diagnostics)))
    for diagnostic in diagnostics[:100]:
        print("FAIL {}".format(diagnostic))
    if len(diagnostics) > 100:
        print("FAIL ... {} additional diagnostics omitted".format(
            len(diagnostics) - 100
        ))
    emit_workflow_annotations(diagnostics)
    return 1 if diagnostics else 0


if __name__ == "__main__":
    raise SystemExit(main())
