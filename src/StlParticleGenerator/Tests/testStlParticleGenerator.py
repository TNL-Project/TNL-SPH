# /// script
# requires-python = ">=3.9"
# dependencies = []
# ///
# How to run:
# STL_PARTICLE_GENERATOR_EXECUTABLE=/path/to/stlParticleGenerator_cuda python3 testStlParticleGenerator.py

from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from typing import Iterator

import testStlParticleGeneratorCases as integration_cases
import testStlParticleGeneratorNumerics as numerical_cases
import testStlParticleGeneratorRealPipe as real_pipe_cases
import testStlParticleGeneratorReviewCli as review_cli_cases
import testStlParticleGeneratorReviewOutput as review_output_cases
from stl_particle_fixtures import expected_inside, write_binary_boxes
from stl_particle_test_common import cleanup_owned_directory
from vtk_particle_reader import read_particle_vtk


EXECUTABLE_VARIABLE = "STL_PARTICLE_GENERATOR_EXECUTABLE"
SELECTED_CASE: argparse.Namespace | None = None


class StlParticleGeneratorCliTest(unittest.TestCase):
    def setUp(self) -> None:
        executable = os.environ.get(EXECUTABLE_VARIABLE)
        if not executable:
            self.fail(f"{EXECUTABLE_VARIABLE} must resolve the built executable")
        self.executable = str(Path(executable).resolve(strict=True))
        temporary_directory = tempfile.TemporaryDirectory(prefix="stl-particle-cli-", dir="/tmp/opencode")
        self.addCleanup(cleanup_owned_directory, temporary_directory)
        self.output = Path(temporary_directory.name) / "particles.vtk"
        self.distant_stl = write_binary_boxes(
            Path(temporary_directory.name) / "distant.stl",
            [((10.0, 10.0, 10.0), (12.0, 12.0, 12.0))],
        )
        self.local_bounds = ((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))
        self.local_box = [self.local_bounds]
        self.local_stl = write_binary_boxes(
            Path(temporary_directory.name) / "local-inside.stl",
            self.local_box,
        )

    def invoke(self, arguments: list[str]) -> subprocess.CompletedProcess:
        return subprocess.run(
            [self.executable, *arguments],
            check=False,
            capture_output=True,
            text=True,
            timeout=10,
        )

    def valid_arguments(self) -> list[str]:
        return [
            "--input", str(self.distant_stl),
            "--output", str(self.output),
            "--spacing", "0.5",
            "--min", "-1", "-1", "-1",
            "--max", "1", "1", "1",
        ]

    def assert_failure(self, arguments: list[str], option_name: str) -> None:
        result = self.invoke(arguments)
        diagnostic = result.stdout + result.stderr
        self.assertNotEqual(result.returncode, 0, diagnostic)
        self.assertIn(option_name, diagnostic)
        self.assertFalse(self.output.exists(), diagnostic)

    def test_cli_help_and_valid_option_boundary(self) -> None:
        help_result = self.invoke(["--help"])
        self.assertEqual(help_result.returncode, 0, help_result.stderr)
        for option in ("--input", "--output", "--spacing", "--min", "--max", "--seed"):
            self.assertIn(option, help_result.stdout)
        self.assert_failure(self.valid_arguments() + ["--help"], "--help")

        valid_arguments = self.valid_arguments() + ["--seed", "0", "0", "0"]
        valid_arguments[valid_arguments.index("--input") + 1] = str(self.local_stl)
        valid_result = self.invoke(valid_arguments)
        valid_diagnostic = valid_result.stdout + valid_result.stderr
        self.assertEqual(valid_result.returncode, 0, valid_diagnostic)
        self.assertNotIn("unknown", valid_diagnostic.lower())
        self.assertNotIn("missing", valid_diagnostic.lower())
        parsed = read_particle_vtk(self.output)
        expected = expected_inside(self.local_bounds, 0.5, self.local_box)
        self.assertEqual(set(parsed.points), expected)

    def test_cli_missing_and_empty_required_options(self) -> None:
        self.assert_failure([], "--input")
        for option in ("--input", "--output", "--spacing", "--min", "--max"):
            with self.subTest(missing=option):
                arguments = self.valid_arguments()
                option_index = arguments.index(option)
                arity = 3 if option in ("--min", "--max") else 1
                del arguments[option_index:option_index + arity + 1]
                self.assert_failure(arguments, option)
        for option in ("--input", "--output"):
            with self.subTest(empty=option):
                arguments = self.valid_arguments()
                arguments[arguments.index(option) + 1] = ""
                self.assert_failure(arguments, option)

    def test_cli_unknown_and_incorrect_arity(self) -> None:
        self.assert_failure(self.valid_arguments() + ["--unknown-option"], "--unknown-option")
        for option, values in (("--spacing", []), ("--min", ["0", "0"]),
                               ("--min", ["0", "0", "0", "0"]),
                               ("--max", ["1", "1"]), ("--seed", ["0", "0"])):
            with self.subTest(option=option, arity=len(values)):
                prefix = self.valid_arguments()
                if option != "--seed":
                    existing = prefix.index(option)
                    del prefix[existing:existing + 4]
                self.assert_failure(prefix + [option, *values], option)
        self.assert_failure(self.valid_arguments() + ["--seed"], "--seed")

    def test_cli_invalid_numbers_and_bounds(self) -> None:
        for spacing in ("0", "-1", "nan", "inf", "-inf"):
            with self.subTest(spacing=spacing):
                arguments = self.valid_arguments()
                arguments[arguments.index("--spacing") + 1] = spacing
                self.assert_failure(arguments, "--spacing")
        for option, value in (("--min", "nan"), ("--max", "inf"),
                              ("--min", "-inf"), ("--max", "-inf")):
            with self.subTest(option=option, value=value):
                arguments = self.valid_arguments()
                first_value = arguments.index(option) + 1
                arguments[first_value] = value
                self.assert_failure(arguments, option)
        for maximum in ("-1 -1 -1", "0 0 -2", "-2 -2 -2"):
            with self.subTest(ordered_maximum=maximum):
                arguments = self.valid_arguments()
                option_index = arguments.index("--max")
                arguments[option_index + 1:option_index + 4] = maximum.split()
                self.assert_failure(arguments, "--min")
        for option, values in (("--min", ["0", "0", "0"]), ("--seed", ["0", "0", "0"])):
            with self.subTest(nonfinite_list=option):
                base = self.valid_arguments()
                if option == "--min":
                    base[base.index(option) + 2] = "nan"
                    self.assert_failure(base, option)
                else:
                    self.assert_failure(base + [option, *values[:2], "nan"], option)

    def test_cli_insufficient_extent_and_overflow(self) -> None:
        arguments = self.valid_arguments()
        option_index = arguments.index("--max")
        arguments[option_index + 1:option_index + 4] = ["-0.75", "0", "0"]
        self.assert_failure(arguments, "lattice")
        for name, minimum, maximum, spacing in (
            ("dimension", "0 0 0", "2147483650 2 2", "1"),
            ("total", "0 0 0", "50000 50000 2", "1"),
            ("extent", "-1e308 -1 -1", "1e308 1 1", "1"),
        ):
            with self.subTest(overflow=name):
                arguments = self.valid_arguments()
                min_index = arguments.index("--min")
                max_index = arguments.index("--max")
                spacing_index = arguments.index("--spacing")
                arguments[min_index + 1:min_index + 4] = minimum.split()
                arguments[max_index + 1:max_index + 4] = maximum.split()
                arguments[spacing_index + 1] = spacing
                self.assert_failure(arguments, "lattice")


def _flatten_suite(suite: unittest.TestSuite) -> Iterator[unittest.TestCase]:
    for test in suite:
        if isinstance(test, unittest.TestSuite):
            yield from _flatten_suite(test)
        else:
            yield test


def load_tests(
    loader: unittest.TestLoader,
    standard_tests: unittest.TestSuite,
    pattern: str | None,
) -> unittest.TestSuite:
    del pattern
    suite = unittest.TestSuite()
    suite.addTests(standard_tests)
    suite.addTests(loader.loadTestsFromModule(integration_cases))
    suite.addTests(loader.loadTestsFromModule(numerical_cases))
    suite.addTests(loader.loadTestsFromModule(real_pipe_cases))
    suite.addTests(loader.loadTestsFromModule(review_cli_cases))
    suite.addTests(loader.loadTestsFromModule(review_output_cases))
    if SELECTED_CASE is None:
        return suite
    prefix = f"test_{SELECTED_CASE.case}_"
    return unittest.TestSuite(test for test in _flatten_suite(suite) if test._testMethodName.startswith(prefix))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--case", choices=("cli", "default", "seed", "validation", "numeric", "realpipe"))
    SELECTED_CASE, remaining = parser.parse_known_args()
    unittest.main(verbosity=2, argv=[sys.argv[0], *remaining])
