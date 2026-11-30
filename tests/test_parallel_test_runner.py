"""Tests for concurrent unittest-module orchestration."""

import subprocess
import unittest
from unittest.mock import patch

from scripts.run_parallel_tests import (
    DEFAULT_TEST_DIRECTORY,
    discover_test_modules,
    run_modules,
    run_test_module,
)


class ParallelTestRunnerTests( unittest.TestCase ):
    def test_discovers_sorted_test_modules( self ) -> None:
        modules = discover_test_modules(DEFAULT_TEST_DIRECTORY)
        self.assertEqual(modules, tuple(sorted(modules)))
        self.assertIn("tests.test_parallel_test_runner", modules)
        self.assertTrue(all(module.startswith("tests.test_") for module in modules))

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
        from scripts.run_parallel_tests import TestModuleResult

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


if __name__ == "__main__":
    unittest.main()
