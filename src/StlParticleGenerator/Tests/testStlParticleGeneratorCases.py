"""End-to-end analytical Default/Seed/Validation cases for the real CUDA executable."""

from __future__ import annotations

import math
from pathlib import Path
import struct
from typing import Callable, Final

from stl_particle_fixtures import (
    Bounds,
    OUTER_BOX,
    Point,
    hollow_inside_points,
    lattice_centers,
    solid_inside_points,
    write_binary_boxes,
)
from stl_particle_test_common import GeneratorIntegrationTest


CAVITY_POINT: Final[Point] = (1.5, 1.5, 1.5)
EXTERIOR_SEED: Final[Point] = (-0.5, -0.5, -0.5)
SPHERE_BOUNDS: Final[Bounds] = ((-2.0, -2.0, -2.0), (2.0, 2.0, 2.0))
EXAMPLE_DIRECTORY: Final = Path(__file__).resolve().parents[1] / "example"
EXPECTED_SPHERE_COUNTS: Final = {"oneSphere": 4224, "twoSpheres": 28880}


class DefaultGenerationTest(GeneratorIntegrationTest):
    def test_default_nested_boxes_exact_inside_set(self) -> None:
        # Given two same-orientation nested boxes and their analytical inside-parity centers.
        expected = hollow_inside_points()
        self.assertEqual(len(expected), 26)
        output = self.root / "nested-default.vtk"
        # When the real CLI generates without a seed.
        arguments = self.generation_arguments(self.hollow_stl, output)
        result = self.invoke(arguments)
        # Then every point and the reported allocation/rejection counts match the independent oracle.
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        from vtk_particle_reader import read_particle_vtk

        parsed = read_particle_vtk(output)
        self.assertEqual(len(parsed.points), len(expected))
        self.assertEqual(set(parsed.points), expected)
        for text in ("Triangles: 24", "Grid: 5 x 5 x 5", "Seeded: no", "Rejected: 99", "Retained: 26"):
            self.assertIn(text, result.stdout)
        self.assertIn(str(output), result.stdout)

    def test_default_no_hit_writes_valid_zero_points(self) -> None:
        # Given a closed remote cube that cannot be inside any requested center.
        mesh = write_binary_boxes(
            self.root / "remote-empty.stl",
            [((10.0, 10.0, 10.0), (12.0, 12.0, 12.0))],
        )
        output = self.root / "remote-zero.vtk"
        # When generation runs without a seed.
        result = self.invoke(self.generation_arguments(mesh, output, bounds=OUTER_BOX))
        # Then zero retained points is a successful, fully formed empty VTK with a warning.
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        from vtk_particle_reader import read_particle_vtk

        parsed = read_particle_vtk(output)
        self.assertEqual(parsed.points, ())
        self.assertEqual(parsed.offsets, (0,))
        self.assertEqual(parsed.connectivity, ())
        self.assertIn("Rejected: 27", result.stdout)
        self.assertIn("Retained: 0", result.stdout)
        self.assertIn("zero", result.stderr.lower())
        self.assertIn("warning", result.stderr.lower())

    def assert_example_radial_regions(
        self,
        name: str,
        required: Callable[[float], bool],
        forbidden: Callable[[float], bool],
    ) -> None:
        def quantized(point: Point) -> Point:
            coordinates = [struct.unpack("<f", struct.pack("<f", value))[0] for value in point]
            return coordinates[0], coordinates[1], coordinates[2]

        # Given the exact canonical lattice and independently selected radial regions.
        lattice = {quantized(point) for point in lattice_centers(SPHERE_BOUNDS, 0.1)}
        required_points = {point for point in lattice if required(math.hypot(*point))}
        forbidden_points = {point for point in lattice if forbidden(math.hypot(*point))}
        output = self.root / f"{name}-outer-inside.vtk"
        arguments = self.generation_arguments(
            EXAMPLE_DIRECTORY / f"{name}.stl",
            output,
            bounds=SPHERE_BOUNDS,
            spacing=0.1,
        )

        # When the real CLI runs without a seed.
        parsed = self.assert_generated(arguments, output)
        actual = set(parsed.points)
        self.assertEqual(len(actual), len(parsed.points))
        self.assertEqual(len(actual), EXPECTED_SPHERE_COUNTS[name])

        # Then deep requested regions are present and unmistakable exterior/core points are absent.
        missing = sorted(required_points - actual)
        unexpected = sorted(actual & forbidden_points)
        self.assertFalse(missing, f"{name}: missing required interior points, first: {missing[:5]}")
        self.assertFalse(unexpected, f"{name}: retained forbidden points, first: {unexpected[:5]}")

    def test_default_one_sphere_retains_only_inner_volume(self) -> None:
        self.assert_example_radial_regions(
            "oneSphere",
            required=lambda radius: radius < 0.95,
            forbidden=lambda radius: radius >= 1.0,
        )

    def test_default_two_spheres_retain_only_concentric_shell(self) -> None:
        self.assert_example_radial_regions(
            "twoSpheres",
            required=lambda radius: 1.05 < radius < 1.95,
            forbidden=lambda radius: radius < 0.95 or radius >= 2.0,
        )


class SeededGenerationTest(GeneratorIntegrationTest):
    def assert_seed_points(self, name: str, seed: Point, expected: set[Point]) -> None:
        output = self.root / f"{name}.vtk"
        arguments = self.generation_arguments(self.hollow_stl, output, seed=seed)
        parsed = self.assert_generated(arguments, output)
        self.assertEqual(set(parsed.points), expected)
        self.assertEqual(len(parsed.points), len(expected))

    def test_seed_selects_connected_inside_component(self) -> None:
        # Given the 26-point inside-parity shell and an active seed on that shell.
        expected = hollow_inside_points()
        self.assertEqual(len(expected), 26)
        # When seeded generation runs, the complete inside component remains.
        self.assert_seed_points("seed-inside", (0.5, 0.5, 0.5), expected)

    def test_seed_midpoint_tie_selects_inside_component(self) -> None:
        # Given an exact midpoint seed that snaps toward the active +X center.
        expected = hollow_inside_points()
        # When generation runs, its connected component is the same inside-parity shell.
        self.assert_seed_points("seed-midpoint-tie", (0.0, 0.5, 0.5), expected)

    def test_seed_inclusive_extrema_clamp_to_inside_component(self) -> None:
        # Given a full inside cube and seeds exactly on the inclusive requested boundaries.
        expected = solid_inside_points()
        self.assertEqual(len(expected), 27)
        for name, seed in (("seed-minimum", (0.0, 0.0, 0.0)), ("seed-maximum", (3.0, 3.0, 3.0))):
            with self.subTest(seed=seed):
                # When clamped to active boundary centers, both select all inside centers.
                output = self.root / f"{name}-inside.vtk"
                arguments = self.generation_arguments(self.solid_stl, output, seed=seed, bounds=OUTER_BOX)
                parsed = self.assert_generated(arguments, output)
                self.assertEqual(set(parsed.points), expected)


class ValidationGenerationTest(GeneratorIntegrationTest):
    def test_validation_solid_and_outside_seeds_fail_without_vtk(self) -> None:
        for name, seed, diagnostic_part in (
            ("invalid-a", CAVITY_POINT, "snapped seed center is solid"),
            ("invalid-b", (-1.01, -1.0, -1.0), "inside the inclusive requested bounds"),
        ):
            with self.subTest(seed=seed):
                output = self.root / f"{name}.vtk"
                arguments = self.generation_arguments(self.hollow_stl, output, seed=seed)
                self.assert_failed_without_output(arguments, output, diagnostic_part)

    def test_validation_wrong_seed_arity_fails_without_vtk(self) -> None:
        output = self.root / "wrong-seed-arity.vtk"
        arguments = self.generation_arguments(self.hollow_stl, output, seed=EXTERIOR_SEED)
        del arguments[-1]
        self.assert_failed_without_output(arguments, output, "--seed")

    def test_validation_missing_and_bad_stl_fail_without_vtk(self) -> None:
        bad_stl = self.root / "bad.stl"
        bad_stl.write_bytes(b"not a binary STL")
        for name, input_path, diagnostic_part in (
            ("missing-stl", self.root / "missing.stl", "open"),
            ("bad-stl", bad_stl, "length"),
        ):
            with self.subTest(input=input_path):
                output = self.root / f"{name}.vtk"
                arguments = self.generation_arguments(input_path, output)
                self.assert_failed_without_output(arguments, output, diagnostic_part)

    def test_validation_unwritable_output_fails_without_claiming_success(self) -> None:
        output = self.root / "missing-directory" / "particles.vtk"
        arguments = self.generation_arguments(self.hollow_stl, output)
        self.assert_failed_without_output(arguments, output, "output")

    def test_validation_failed_generation_preserves_existing_output(self) -> None:
        output = self.root / "existing-output.vtk"
        original = b"unrelated existing content"
        output.write_bytes(original)
        arguments = self.generation_arguments(self.hollow_stl, output, seed=CAVITY_POINT)
        result = self.invoke(arguments)
        diagnostic = result.stdout + result.stderr
        self.assertNotEqual(result.returncode, 0, diagnostic)
        self.assertIn("solid", diagnostic)
        self.assertNotIn("Output VTK:", diagnostic)
        self.assertEqual(output.read_bytes(), original)
