"""End-to-end analytical Default/Seed/Validation cases for the real CUDA executable."""

from __future__ import annotations

from typing import Final

from stl_particle_fixtures import OUTER_BOX, Point, hollow_points, solid_points
from stl_particle_test_common import GeneratorIntegrationTest


CAVITY_POINT: Final[Point] = (1.5, 1.5, 1.5)
EXTERIOR_SEED: Final[Point] = (-0.5, -0.5, -0.5)


class DefaultGenerationTest(GeneratorIntegrationTest):
    def test_default_hollow_shell_exact_non_solid_set(self) -> None:
        # Given an independently triangulated hollow shell and its analytical non-solid centers.
        expected = hollow_points()
        self.assertEqual(len(expected), 99)
        output = self.root / "hollow-default.vtk"
        # When the real CLI generates without a seed.
        arguments = self.generation_arguments(self.hollow_stl, output)
        result = self.invoke(arguments)
        # Then every point and the reported allocation/rejection counts match the independent oracle.
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        from vtk_particle_reader import read_particle_vtk

        parsed = read_particle_vtk(output)
        self.assertEqual(len(parsed.points), len(expected))
        self.assertEqual(set(parsed.points), expected)
        for text in ("Triangles: 24", "Grid: 5 x 5 x 5", "Seeded: no", "Rejected: 26", "Retained: 99"):
            self.assertIn(text, result.stdout)
        self.assertIn(str(output), result.stdout)

    def test_default_all_solid_writes_valid_zero_points(self) -> None:
        # Given a solid cube whose requested equal bounds contain only solid centers.
        self.assertEqual(solid_points(), set())
        output = self.root / "solid-zero.vtk"
        # When generation runs without a seed.
        result = self.invoke(self.generation_arguments(self.solid_stl, output, bounds=OUTER_BOX))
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


class SeededGenerationTest(GeneratorIntegrationTest):
    def assert_seed_points(self, name: str, seed: Point, expected: set[Point]) -> None:
        output = self.root / f"{name}.vtk"
        arguments = self.generation_arguments(self.hollow_stl, output, seed=seed)
        parsed = self.assert_generated(arguments, output)
        self.assertEqual(set(parsed.points), expected)
        self.assertEqual(len(parsed.points), len(expected))

    def test_seed_exterior_disconnected_from_cavity(self) -> None:
        # Given the exterior center just outside the shell and 99 default non-solid points.
        expected = hollow_points() - {CAVITY_POINT}
        self.assertEqual(len(expected), 98)
        # When seeded generation runs, only the 98-point exterior component remains.
        self.assert_seed_points("seed-exterior", EXTERIOR_SEED, expected)

    def test_seed_cavity_and_midpoint_tie(self) -> None:
        # Given the single non-solid cavity center and a midpoint seed that snaps toward +X.
        expected = {CAVITY_POINT}
        for name, seed in (("seed-cavity", CAVITY_POINT), ("seed-midpoint-tie", (1.0, 1.5, 1.5))):
            with self.subTest(seed=seed):
                self.assert_seed_points(name, seed, expected)

    def test_seed_inclusive_extrema_clamp_to_exterior(self) -> None:
        # Given seeds exactly on the inclusive requested minimum and maximum boundaries.
        expected = hollow_points() - {CAVITY_POINT}
        for name, seed in (("seed-minimum", (-1.0, -1.0, -1.0)), ("seed-maximum", (4.0, 4.0, 4.0))):
            with self.subTest(seed=seed):
                # When clamped to boundary centers, both select the exterior 98-point component.
                self.assert_seed_points(name, seed, expected)


class ValidationGenerationTest(GeneratorIntegrationTest):
    def test_validation_solid_and_outside_seeds_fail_without_vtk(self) -> None:
        for name, seed, diagnostic_part in (
            ("invalid-a", (0.5, 0.5, 0.5), "snapped seed center is solid"),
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
        arguments = self.generation_arguments(self.hollow_stl, output, seed=(0.5, 0.5, 0.5))
        result = self.invoke(arguments)
        diagnostic = result.stdout + result.stderr
        self.assertNotEqual(result.returncode, 0, diagnostic)
        self.assertIn("solid", diagnostic)
        self.assertNotIn("Output VTK:", diagnostic)
        self.assertEqual(output.read_bytes(), original)
