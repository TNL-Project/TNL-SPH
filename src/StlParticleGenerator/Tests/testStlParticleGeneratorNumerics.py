"""Numerical and negative executable regressions with independent geometry oracles."""

from __future__ import annotations

from pathlib import Path
import struct
from typing import Final

from stl_particle_fixtures import Bounds, Box, Point, write_binary_boxes
from stl_particle_test_common import GeneratorIntegrationTest
from vtk_particle_reader import read_particle_vtk


NON_DIVISIBLE_BOUNDS: Final[Bounds] = ((0.0, 0.0, 0.0), (3.25, 2.5, 1.75))
CROPPED_BOX: Final[Box] = ((0.0, 0.0, -10.0), (2.0, 2.0, 1.0))
SURFACE_BOX: Final[Box] = ((0.0, 0.0, 0.0), (1.0, 1.0, 2.0))
OVERLAP_A: Final[Box] = ((0.0, 0.0, 0.0), (1.0, 1.0, 2.0))
OVERLAP_B: Final[Box] = ((0.0, 0.0, 1.0), (1.0, 1.0, 3.0))
OVERLAP_BOXES: Final = (OVERLAP_A, OVERLAP_B)
FULL_CUBE: Final[Box] = ((0.0, 0.0, 0.0), (2.0, 2.0, 2.0))


class NumericalGenerationTest(GeneratorIntegrationTest):
    def assert_exact_points(
        self,
        mesh: Path,
        bounds: Bounds,
        spacing: float,
        expected: set[Point],
        grid: str,
        rejected: int,
        name: str,
    ) -> None:
        output = self.root / f"{name}.vtk"
        arguments = self.generation_arguments(mesh, output, bounds=bounds)
        arguments[arguments.index("--spacing") + 1] = str(spacing)
        result = self.invoke(arguments)
        diagnostic = result.stdout + result.stderr
        self.assertEqual(result.returncode, 0, diagnostic)
        self.assertIn(str(output), result.stdout)
        parsed = read_particle_vtk(output)
        self.assertEqual(len(parsed.points), len(expected))
        self.assertEqual(set(parsed.points), expected)
        for text in (
            f"Grid: {grid}",
            "Seeded: no",
            f"Rejected: {rejected}",
            f"Retained: {len(expected)}",
        ):
            self.assertIn(text, result.stdout)

    def test_numeric_non_divisible_enclosing_mesh_has_exact_six_centers(self) -> None:
        # Given a closed cube enclosing all six exact non-divisible lattice centers.
        mesh = write_binary_boxes(self.root / "enclosing.stl", [NON_DIVISIBLE_BOUNDS])
        expected = {
            (x, y, 0.875)
            for x in (0.625, 1.625, 2.625)
            for y in (0.75, 1.75)
        }
        # When the real CLI runs, all six centers are selected as inside.
        self.assert_exact_points(mesh, NON_DIVISIBLE_BOUNDS, 1.0, expected, "3 x 2 x 1", 0, "non-divisible")

    def test_numeric_full_mesh_crop_retains_crossings_below_requested_z(self) -> None:
        # Given a cube extending from Z=-10 through Z=1 and requested Z=0..2.
        mesh = write_binary_boxes(self.root / "cropped.stl", [CROPPED_BOX])
        expected = {(x, y, 0.5) for x in (0.5, 1.5) for y in (0.5, 1.5)}
        # When all full-mesh crossings are used, the four lower centers are inside.
        self.assert_exact_points(mesh, ((0.0, 0.0, 0.0), (2.0, 2.0, 2.0)), 1.0, expected, "2 x 2 x 2", 4, "cropped")

    def test_numeric_entry_and_interior_are_inside_exit_is_excluded(self) -> None:
        # Given centers exactly on Z=0 entry, Z=1 interior, and Z=2 exit.
        mesh = write_binary_boxes(self.root / "surface.stl", [SURFACE_BOX])
        expected = {(0.5, 0.5, 0.0), (0.5, 0.5, 1.0)}
        # When half-open crossing pairs are applied, the exact exit center is excluded.
        self.assert_exact_points(mesh, ((0.0, 0.0, -0.5), (1.0, 1.0, 2.5)), 1.0, expected, "1 x 1 x 3", 1, "surface")

    def test_numeric_shared_triangulation_diagonals_retain_all_64_inside_points(self) -> None:
        # Given h=0.5 centers, including rays that pass through shared face diagonals.
        mesh = write_binary_boxes(self.root / "diagonal.stl", [FULL_CUBE])
        expected = {
            (x, y, z)
            for x in (0.25, 0.75, 1.25, 1.75)
            for y in (0.25, 0.75, 1.25, 1.75)
            for z in (0.25, 0.75, 1.25, 1.75)
        }
        # When crossing ties are counted once through the CLI, all 64 inside centers remain.
        self.assert_exact_points(mesh, FULL_CUBE, 0.5, expected, "4 x 4 x 4", 0, "diagonal")

    def test_numeric_overlap_uses_global_even_odd_parity(self) -> None:
        # Given independently closed overlapping boxes, not a Boolean-union solid.
        mesh = write_binary_boxes(self.root / "overlap.stl", list(OVERLAP_BOXES))
        expected = {(0.5, 0.5, 0.5), (0.5, 0.5, 2.5)}
        # When global sorted crossing parity is used, the two non-overlap centers remain inside.
        self.assert_exact_points(mesh, ((0.0, 0.0, 0.0), (1.0, 1.0, 3.0)), 1.0, expected, "1 x 1 x 3", 1, "overlap")

    def test_numeric_malformed_meshes_fail_case_specifically_without_vtk(self) -> None:
        # Given byte-valid containers altered independently at the STL trust boundary.
        original = self.solid_stl.read_bytes()
        truncated = self.root / "truncated.stl"
        truncated.write_bytes(original[:-1])
        nonfinite_data = bytearray(original)
        struct.pack_into("<f", nonfinite_data, 96, float("nan"))
        nonfinite = self.root / "nonfinite.stl"
        nonfinite.write_bytes(nonfinite_data)
        repeated_data = bytearray(original)
        repeated_data[108:120] = repeated_data[96:108]
        repeated = self.root / "repeated.stl"
        repeated.write_bytes(repeated_data)
        collinear_data = bytearray(original)
        struct.pack_into("<3f", collinear_data, 108, 1.0, 0.0, 0.0)
        struct.pack_into("<3f", collinear_data, 120, 2.0, 0.0, 0.0)
        collinear = self.root / "collinear.stl"
        collinear.write_bytes(collinear_data)
        open_data = bytearray(original[:-50])
        struct.pack_into("<I", open_data, 80, 11)
        open_mesh = self.root / "open.stl"
        open_mesh.write_bytes(open_data)
        for name, mesh, diagnostic_part in (
            ("truncated", truncated, "length"),
            ("nonfinite", nonfinite, "non-finite"),
            ("repeated", repeated, "repeated"),
            ("collinear", collinear, "collinear"),
            ("open", open_mesh, "edge incidence"),
        ):
            with self.subTest(name=name):
                output = self.root / f"malformed-{name}.vtk"
                arguments = self.generation_arguments(mesh, output)
                self.assert_failed_without_output(arguments, output, diagnostic_part)

    def test_numeric_dev_full_write_failure_has_no_success_claim(self) -> None:
        # Given the platform's real write-failure sink.
        output = Path("/dev/full")
        if not output.exists():
            self.skipTest("/dev/full is unavailable")
        # When the actual CLI cannot flush/close VTK, it must fail without a success line.
        result = self.invoke(self.generation_arguments(self.hollow_stl, output))
        diagnostic = result.stdout + result.stderr
        self.assertNotEqual(result.returncode, 0, diagnostic)
        self.assertIn("output", diagnostic.lower())
        self.assertNotIn("Output VTK:", diagnostic)
