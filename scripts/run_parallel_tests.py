#!/usr/bin/env python3
"""Run independent unittest modules concurrently in isolated processes."""

from __future__ import annotations

import argparse
import concurrent.futures
from contextlib import ExitStack
from dataclasses import dataclass
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from typing import Optional, Sequence, Tuple


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_TEST_DIRECTORY = REPOSITORY_ROOT / "tests"
FORTRAN_COMPILER_MARKER = re.compile(
    r"shutil\.which\(\s*['\"]gfortran['\"]\s*\)"
)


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


def is_compiler_test_module(module_name: str) -> bool:
    """Return whether one test module launches a GNU Fortran compiler."""

    source = REPOSITORY_ROOT.joinpath(*module_name.split(".")).with_suffix(".py")
    if not source.is_file():
        return False
    return FORTRAN_COMPILER_MARKER.search(
        source.read_text(errors="replace")
    ) is not None


def report_completed_test(future: concurrent.futures.Future) -> TestModuleResult:
    """Report and return one completed test-module result."""

    result = future.result()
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
    return result


def run_modules(
    module_names: Sequence[str],
    jobs: int,
    compiler_jobs: int = 1,
    *,
    shard: Optional[slice] = None,
) -> Tuple[TestModuleResult, ...]:
    """Run the requested slice of each lane, bounding compiler concurrency."""

    if jobs < 1:
        raise ValueError("jobs must be positive")
    if compiler_jobs < 1 or compiler_jobs > jobs:
        raise ValueError("compiler_jobs must be between one and jobs")
    compiler_modules = []
    regular_modules = []
    for module in module_names:
        if is_compiler_test_module(module):
            compiler_modules.append(module)
        else:
            regular_modules.append(module)
    if shard is not None:
        compiler_modules = sorted(compiler_modules)[shard]
        regular_modules = sorted(regular_modules)[shard]
        module_names = compiler_modules + regular_modules
    results = []
    with ExitStack() as stack:
        futures = {}
        if jobs == 1 or not compiler_modules or not regular_modules:
            workers = jobs if regular_modules else compiler_jobs
            executor = stack.enter_context(
                concurrent.futures.ThreadPoolExecutor(max_workers=workers)
            )
            futures.update({
                executor.submit(run_test_module, module_name): module_name
                for module_name in module_names
            })
        else:
            bounded_compiler_jobs = min(compiler_jobs, jobs-1)
            regular_executor = stack.enter_context(
                concurrent.futures.ThreadPoolExecutor(
                    max_workers=jobs-bounded_compiler_jobs
                )
            )
            compiler_executor = stack.enter_context(
                concurrent.futures.ThreadPoolExecutor(
                    max_workers=bounded_compiler_jobs
                )
            )
            futures.update({
                regular_executor.submit(run_test_module, module_name): module_name
                for module_name in regular_modules
            })
            futures.update({
                compiler_executor.submit(run_test_module, module_name): module_name
                for module_name in compiler_modules
            })
        for future in concurrent.futures.as_completed(futures):
            results.append(report_completed_test(future))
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
        "--compiler-jobs",
        type=int,
        default=1,
        help="maximum compiler-driving modules within the worker budget",
    )
    parser.add_argument(
        "--pattern",
        default="test_*.py",
        help="discovery pattern used when no modules are listed",
    )
    parser.add_argument(
        "--shard-count",
        type=int,
        default=1,
        help="number of shards across which to divide each test lane",
    )
    parser.add_argument(
        "--shard-index",
        type=int,
        default=0,
        help="zero-based index of the shard to run",
    )
    arguments = parser.parse_args(argv)
    if arguments.jobs < 1:
        parser.error("--jobs must be positive")
    if arguments.compiler_jobs < 1:
        parser.error("--compiler-jobs must be positive")
    if arguments.compiler_jobs > arguments.jobs:
        parser.error("--compiler-jobs cannot exceed --jobs")
    if arguments.shard_count < 1:
        parser.error("--shard-count must be positive")
    if not 0 <= arguments.shard_index < arguments.shard_count:
        parser.error("--shard-index must be at least zero and less than --shard-count")
    module_names = tuple(arguments.modules) or discover_test_modules(
        pattern=arguments.pattern
    )
    if not module_names:
        parser.error("no unittest modules matched the requested scope")
    shard = None
    if arguments.shard_count > 1:
        shard = slice(arguments.shard_index, None, arguments.shard_count)
    started = time.monotonic()
    results = run_modules(
        module_names,
        arguments.jobs,
        arguments.compiler_jobs,
        shard=shard,
    )
    if not results:
        parser.error("no unittest modules selected for shard {} of {} (zero-based)".format(
            arguments.shard_index, arguments.shard_count
        ))
    failures = tuple(result for result in results if not result.passed)
    print("test_modules_run: {}".format(len(results)))
    print("test_modules_failed: {}".format(len(failures)))
    print("test_elapsed_seconds: {:.2f}".format(time.monotonic()-started))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
