"""Tests for concurrent unittest-module orchestration."""

from contextlib import redirect_stderr, redirect_stdout
import io
import subprocess
import threading
import time
import unittest
from unittest.mock import patch

from scripts.run_parallel_tests import (
    DEFAULT_TEST_DIRECTORY,
    TestModuleResult,
    discover_test_modules,
    is_compiler_test_module,
    main,
    run_modules,
    run_test_module,
)


class ParallelTestRunnerTests( unittest.TestCase ):
    def test_discovers_sorted_test_modules( self ) -> None:
        modules = discover_test_modules(DEFAULT_TEST_DIRECTORY)
        self.assertEqual(modules, tuple(sorted(modules)))
        self.assertIn("tests.test_parallel_test_runner", modules)
        self.assertTrue(all(module.startswith("tests.test_") for module in modules))

    def test_identifies_compiler_driving_modules( self ) -> None:
        self.assertTrue(is_compiler_test_module("tests.test_all_surfaces"))
        self.assertTrue(is_compiler_test_module("tests.test_h4_bmkp_import"))
        self.assertFalse(is_compiler_test_module(
            "tests.test_parallel_test_runner"
        ))

    @patch("scripts.run_parallel_tests.is_compiler_test_module",
           side_effect=lambda name: name.startswith("compiler"))
    @patch("scripts.run_parallel_tests.run_test_module",
           side_effect=lambda name: TestModuleResult(name, True, 0.0, ""))
    def test_cli_shards_cover_each_lane_once( self, run, classify ) -> None:
        modules = ["compiler_d", "regular_b", "compiler_a", "regular_c",
                   "compiler_c", "regular_e", "compiler_b", "regular_a", "regular_d"]
        expected = (
            ["compiler_a", "compiler_d", "regular_a", "regular_d"],
            ["compiler_b", "regular_b", "regular_e"],
            ["compiler_c", "regular_c"],
        )
        for index, selected in enumerate(expected):
            with self.subTest(index=index), redirect_stdout(io.StringIO()):
                args = ["--jobs", "1", "--shard-count", "3", "--shard-index", str(index)]
                self.assertEqual(main(args + modules), 0)
                self.assertEqual([call.args[0] for call in run.call_args_list], selected)
                self.assertEqual(classify.call_count, len(modules))
                run.reset_mock()
                classify.reset_mock()

    @patch("scripts.run_parallel_tests.run_test_module",
           side_effect=lambda name: TestModuleResult(name, True, 0.0, ""))
    def test_unsharded_run_keeps_explicit_module_order( self, run ) -> None:
        modules = ["tests.test_parallel_test_runner", "tests.test_all_surfaces"]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(main(["--jobs", "1"] + modules), 0)
        self.assertEqual([call.args[0] for call in run.call_args_list], modules)

    def test_cli_rejects_invalid_and_empty_shards( self ) -> None:
        cases = (
            (["--shard-count", "0"], "--shard-count must be positive"),
            (["--shard-index", "-1"], "--shard-index must be"),
            (["--shard-count", "2", "--shard-index", "2"], "--shard-index must be"),
            (["--shard-count", "2", "--shard-index", "1"], "no unittest modules selected"),
        )
        for args, message in cases:
            with self.subTest(args=args), redirect_stderr(io.StringIO()) as errors:
                with self.assertRaises(SystemExit) as raised:
                    main(args + ["tests.test_parallel_test_runner"])
                self.assertEqual(raised.exception.code, 2)
                self.assertIn(message, errors.getvalue())

    @patch("scripts.run_parallel_tests.subprocess.run")
    def test_module_process_uses_current_python( self, run ) -> None:
        run.return_value = subprocess.CompletedProcess(
            args=(),
            returncode=0,
            stdout="standard output\n",
            stderr="test output\n",
        )
        result = run_test_module("tests.test_contract")
        self.assertTrue(result.passed)
        self.assertIn("standard output", result.output)
        self.assertIn("test output", result.output)
        command = run.call_args.args[0]
        self.assertEqual(command[1:4], ["-m", "unittest", "tests.test_contract"])

    @patch("scripts.run_parallel_tests.run_test_module")
    def test_parallel_result_propagates_failure( self, run ) -> None:
        run.side_effect = (
            TestModuleResult("tests.test_a", True, 0.1, ""),
            TestModuleResult("tests.test_b", False, 0.2, "failure"),
        )
        results = run_modules(("tests.test_a", "tests.test_b"), jobs=2)
        self.assertEqual([result.module_name for result in results], [
            "tests.test_a",
            "tests.test_b",
        ])
        self.assertFalse(results[1].passed)

    def test_compiler_modules_use_the_bounded_lane( self ) -> None:
        active_compilers = 0
        maximum_compilers = 0
        lock = threading.Lock()

        def run( module_name ):
            nonlocal active_compilers, maximum_compilers
            is_compiler = module_name.startswith("tests.test_compiler_")
            if is_compiler:
                with lock:
                    active_compilers += 1
                    maximum_compilers = max(maximum_compilers, active_compilers)
            time.sleep(0.02)
            if is_compiler:
                with lock:
                    active_compilers -= 1
            return TestModuleResult(module_name, True, 0.02, "")

        modules = (
            "tests.test_regular_a",
            "tests.test_regular_b",
            "tests.test_compiler_a",
            "tests.test_compiler_b",
        )
        with patch(
            "scripts.run_parallel_tests.is_compiler_test_module",
            side_effect=lambda module: "compiler" in module,
        ), patch(
            "scripts.run_parallel_tests.run_test_module",
            side_effect=run,
        ):
            run_modules(modules, jobs=4, compiler_jobs=1)
        self.assertEqual(maximum_compilers, 1)


if __name__ == "__main__":
    unittest.main()
