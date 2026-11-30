#!/usr/bin/env python3
"""Run independent unittest modules concurrently in isolated processes."""

from __future__ import annotations

import argparse
import concurrent.futures
from dataclasses import dataclass
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Optional, Sequence, Tuple


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TEST_DIRECTORY = REPOSITORY_ROOT / "tests"


@dataclass(frozen=True)
class TestModuleResult:
    """Store one unittest module's process result and elapsed time."""

    module_name: str
    passed: bool
    duration_seconds: float
    output: str


def discover_test_modules(
    test_directory: Path = DEFAULT_TEST_DIRECTORY,
    pattern: str = "test_*.py",
) -> Tuple[str, ...]:
    """Return sorted import names for test files below one package directory."""

    package_name = test_directory.name
    return tuple(
        "{}.{}".format(package_name, path.stem)
        for path in sorted(test_directory.glob(pattern))
        if path.name != "__init__.py"
    )


def run_test_module(module_name: str) -> TestModuleResult:
    """Run one unittest module in a subprocess and capture its complete output."""

    started = time.monotonic()
    process = subprocess.run(
        [sys.executable, "-m", "unittest", module_name, "-v"],
        cwd=REPOSITORY_ROOT,
        capture_output=True,
        text=True,
    )
    output = "\n".join(
        part.rstrip() for part in (process.stdout, process.stderr) if part
    )
    return TestModuleResult(
        module_name=module_name,
        passed=process.returncode == 0,
        duration_seconds=time.monotonic()-started,
        output=output,
    )


def run_modules(
    module_names: Sequence[str],
    jobs: int,
) -> Tuple[TestModuleResult, ...]:
    """Run unittest modules concurrently and report each completed module."""

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as executor:
        futures = {
            executor.submit(run_test_module, module_name): module_name
            for module_name in module_names
        }
        for future in concurrent.futures.as_completed(futures):
            result = future.result()
            results.append(result)
            state = "PASS" if result.passed else "FAIL"
            print(
                "[{}] {} ({:.2f} s)".format(
                    state,
                    result.module_name,
                    result.duration_seconds,
                ),
                flush=True,
            )
            if not result.passed and result.output:
                print(result.output, flush=True)
    return tuple(sorted(results, key=lambda result: result.module_name))


def main( argv: Optional[Sequence[str]] = None ) -> int:
    """Discover and run test modules with a bounded number of workers."""

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "modules",
        nargs="*",
        help="optional unittest module names; all tests/test_*.py are the default",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=min(4, os.cpu_count() or 1),
        help="maximum concurrently running unittest modules",
    )
    parser.add_argument(
        "--pattern",
        default="test_*.py",
        help="discovery pattern used when no modules are listed",
    )
    arguments = parser.parse_args(argv)
    if arguments.jobs < 1:
        parser.error("--jobs must be positive")
    module_names = tuple(arguments.modules) or discover_test_modules(
        pattern=arguments.pattern
    )
    if not module_names:
        parser.error("no unittest modules matched the requested scope")
    started = time.monotonic()
    results = run_modules(module_names, arguments.jobs)
    failures = tuple(result for result in results if not result.passed)
    print("test_modules_run: {}".format(len(results)))
    print("test_modules_failed: {}".format(len(failures)))
    print("test_elapsed_seconds: {:.2f}".format(time.monotonic()-started))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
