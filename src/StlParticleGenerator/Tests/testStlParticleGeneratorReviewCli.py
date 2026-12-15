"""Executable regressions for raw CLI tokens and guarded lattice hazards."""

from __future__ import annotations

import math
from pathlib import Path
import struct
from typing import Final

from stl_particle_fixtures import Bounds, write_binary_boxes
from stl_particle_test_common import GeneratorIntegrationTest
from vtk_particle_reader import FLOAT32_MAX, read_particle_vtk


REMOTE_BOUNDS: Final[Bounds] = ((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))


class ReviewCliTest(GeneratorIntegrationTest):
    def setUp(self) -> None:
        super().setUp()
        self.remote_stl = write_binary_boxes(
            self.root / "tiny-remote.stl",
            [((10.0, 10.0, 10.0), (12.0, 12.0, 12.0))],
        )
        self.local_stl = write_binary_boxes(
            self.root / "local-inside.stl",
            [((-1.0, -1.0, -1.0), (1.0, 1.0, 1.0))],
        )

    def arguments(self, output: Path, bounds: Bounds = REMOTE_BOUNDS) -> list[str]:
        return self.generation_arguments(self.remote_stl, output, bounds=bounds)

    def assert_cli_failure(
        self, arguments: list[str], output: Path, option_name: str
    ) -> str:
        result = self.invoke(arguments)
        diagnostic = result.stdout + result.stderr
        self.assertNotEqual(result.returncode, 0, diagnostic)
        self.assertIn(option_name, result.stderr, diagnostic)
        self.assertFalse(output.exists(), diagnostic)
        self.assertNotIn("Output VTK:", diagnostic)
        return diagnostic

    def test_cli_bare_seed_before_another_option_is_never_unseeded(self) -> None:
        output = self.root / "bare-seed-mid-command.vtk"
        arguments = self.arguments(output)
        arguments.insert(arguments.index("--max"), "--seed")
        diagnostic = self.assert_cli_failure(arguments, output, "--seed")
        self.assertNotIn("Seeded: no", diagnostic)

    def test_cli_real_lists_have_exact_arity_before_normalization(self) -> None:
        cases = (
            ("min", ()),
            ("max", ()),
            ("min", ("0", "0")),
            ("max", ("1", "1", "1", "1")),
            ("seed", ()),
            ("seed", ("0", "0", "0", "0")),
        )
        for option, values in cases:
            with self.subTest(option=option, arity=len(values)):
                output = self.root / f"arity-{option}-{len(values)}.vtk"
                arguments = self.arguments(output)
                option_name = f"--{option}"
                if option == "seed":
                    arguments[arguments.index("--max"):arguments.index("--max")] = [
                        option_name,
                        *values,
                    ]
                else:
                    start = arguments.index(option_name) + 1
                    end = start
                    while end < len(arguments) and not arguments[end].startswith("--"):
                        end += 1
                    arguments[start:end] = values
                self.assert_cli_failure(arguments, output, option_name)

    def test_cli_numeric_tokens_are_consumed_completely(self) -> None:
        cases = (
            ("spacing", "1junk"),
            ("spacing", "nan-token"),
            ("min", "-1junk"),
            ("max", "1junk"),
            ("max", "nan-token"),
            ("seed", "0junk"),
            ("seed", "nan-token"),
        )
        for index, (option, token) in enumerate(cases):
            with self.subTest(option=option, token=token):
                output = self.root / f"full-token-{index}.vtk"
                arguments = self.arguments(output)
                option_name = f"--{option}"
                if option == "seed":
                    arguments.extend([option_name, token, "0", "0"])
                else:
                    arguments[arguments.index(option_name) + 1] = token
                self.assert_cli_failure(arguments, output, option_name)

    def test_cli_scalar_trailing_text_names_the_numeric_option(self) -> None:
        output = self.root / "scalar-trailing-text.vtk"
        arguments = self.arguments(output)
        spacing_value = arguments.index("--spacing") + 1
        arguments[spacing_value + 1:spacing_value + 1] = ["trailing"]
        self.assert_cli_failure(arguments, output, "--spacing")

    def test_cli_signed_scientific_permutation_and_repetition(self) -> None:
        output = self.root / "valid-permutation.vtk"
        arguments = [
            "--seed", "-5e-1", "-0.5", "-5E-1",
            "--max", "+1e0", "1", "1.0",
            "--output", str(output),
            "--spacing", "+1e0",
            "--input", str(self.local_stl),
            "--min", "-1e0", "-1", "-1.0",
            "--spacing", "0.25",
        ]
        parsed = self.assert_generated(arguments, output)
        expected = {
            (x, y, z)
            for x in (-0.5, 0.5)
            for y in (-0.5, 0.5)
            for z in (-0.5, 0.5)
        }
        self.assertEqual(set(parsed.points), expected)

    def test_numeric_high_coordinate_cell_hazard_is_rejected(self) -> None:
        output = self.root / "high-coordinate-cell-hazard.vtk"
        bounds = ((100000006.0, 0.0, 0.0), (100000014.0, 4.0, 4.0))
        arguments = self.arguments(output, bounds)
        arguments[arguments.index("--spacing") + 1] = "4"
        self.assert_cli_failure(arguments, output, "lattice")

    def test_numeric_float_max_lattice_center_is_rejected(self) -> None:
        output = self.root / "float-max-center.vtk"
        bounds = (
            (FLOAT32_MAX / 2, 0.0, 0.0),
            (3 * FLOAT32_MAX / 2, FLOAT32_MAX, FLOAT32_MAX),
        )
        arguments = self.arguments(output, bounds)
        arguments[arguments.index("--spacing") + 1] = str(FLOAT32_MAX)
        self.assert_cli_failure(arguments, output, "lattice")

    def test_numeric_fused_center_counterexample_retains_all_69_host_float_centers(self) -> None:
        spacing = 4.967625350325899e36
        origin = 2.4838126751629495e36
        bounds = ((0.0, 0.0, 0.0), (3.427661491724871e38, spacing, spacing))
        output = self.root / "fused-center-69.vtk"
        mesh = write_binary_boxes(
            self.root / "fused-enclosing.stl",
            [((0.0, 0.0, 0.0), (FLOAT32_MAX, spacing, spacing))],
        )
        arguments = self.arguments(output, bounds)
        arguments[arguments.index("--input") + 1] = str(mesh)
        arguments[arguments.index("--spacing") + 1] = str(spacing)

        # Given the exact enclosing closed STL and valid host-preflight lattice.
        result = self.invoke(arguments)
        diagnostic = result.stdout + result.stderr
        # When the real CLI runs, neither contraction nor a sentinel may corrupt output.
        self.assertEqual(result.returncode, 0, diagnostic)
        self.assertTrue(output.is_file(), diagnostic)
        for text in ("Grid: 69 x 1 x 1", "Seeded: no", "Rejected: 0", "Retained: 69"):
            self.assertIn(text, result.stdout, diagnostic)
        parsed = read_particle_vtk(output)

        def host_float(value: float) -> float:
            return struct.unpack("=f", struct.pack("=f", value))[0]

        expected = {
            (host_float(origin + index * spacing), host_float(origin), host_float(origin))
            for index in range(69)
        }
        self.assertEqual(len(expected), 69)
        self.assertNotEqual(host_float(origin + 68 * spacing), FLOAT32_MAX)
        self.assertEqual(len(parsed.points), 69)
        self.assertEqual(set(parsed.points), expected)
        for point in parsed.points:
            for axis, value in enumerate(point):
                self.assertTrue(math.isfinite(value), point)
                self.assertNotEqual(value, FLOAT32_MAX, point)
                self.assertGreaterEqual(value, bounds[0][axis], point)
                self.assertLessEqual(value, bounds[1][axis], point)
