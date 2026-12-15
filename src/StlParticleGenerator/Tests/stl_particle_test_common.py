"""Shared ownership, fixture, and subprocess helpers for executable integration tests."""

from __future__ import annotations

import os
from pathlib import Path
import subprocess
import tempfile
from typing import Final
import unittest

from stl_particle_fixtures import HOLLOW_BOUNDS, INNER_BOX, OUTER_BOX, Point, write_binary_boxes
from vtk_particle_reader import ParticleVtk, read_particle_vtk


EXECUTABLE_VARIABLE: Final = "STL_PARTICLE_GENERATOR_EXECUTABLE"
OWNED_TEMPORARY_PREFIXES: Final = ("stl-particle-cli-", "stl-particle-e2e-")


def cleanup_owned_directory(directory: tempfile.TemporaryDirectory) -> None:
    """Remove only a TemporaryDirectory owned by this test under /tmp/opencode."""
    path = Path(directory.name).resolve()
    temporary_root = Path("/tmp/opencode").resolve()
    if path.parent != temporary_root or not path.name.startswith(OWNED_TEMPORARY_PREFIXES):
        raise AssertionError(f"refusing to clean unowned temporary path {path}")
    directory.cleanup()


class GeneratorIntegrationTest(unittest.TestCase):
    def setUp(self) -> None:
        executable = os.environ.get(EXECUTABLE_VARIABLE)
        if not executable:
            self.fail(f"{EXECUTABLE_VARIABLE} must resolve the built executable")
        self.executable = str(Path(executable).resolve(strict=True))
        temporary = tempfile.TemporaryDirectory(prefix="stl-particle-e2e-", dir="/tmp/opencode")
        self.addCleanup(cleanup_owned_directory, temporary)
        self.root = Path(temporary.name)
        self.hollow_stl = write_binary_boxes(self.root / "hollow.stl", [OUTER_BOX, INNER_BOX])
        self.solid_stl = write_binary_boxes(self.root / "solid.stl", [OUTER_BOX])

    def invoke(self, arguments: list[str]) -> subprocess.CompletedProcess:
        return subprocess.run(
            [self.executable, *arguments],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )

    def generation_arguments(
        self,
        input_path: Path,
        output_path: Path,
        seed: Point | None = None,
        bounds: tuple[Point, Point] = HOLLOW_BOUNDS,
        spacing: float = 1.0,
    ) -> list[str]:
        minimum, maximum = bounds
        arguments = [
            "--input", str(input_path),
            "--output", str(output_path),
            "--spacing", str(spacing),
            "--min", *(str(value) for value in minimum),
            "--max", *(str(value) for value in maximum),
        ]
        if seed is not None:
            arguments.extend(["--seed", *(str(value) for value in seed)])
        return arguments

    def assert_generated(self, arguments: list[str], output: Path) -> ParticleVtk:
        result = self.invoke(arguments)
        diagnostic = result.stdout + result.stderr
        self.assertEqual(result.returncode, 0, diagnostic)
        self.assertTrue(output.is_file(), diagnostic)
        self.assertIn(str(output), result.stdout)
        return read_particle_vtk(output)

    def assert_failed_without_output(
        self,
        arguments: list[str],
        output: Path,
        diagnostic_part: str,
    ) -> str:
        result = self.invoke(arguments)
        diagnostic = result.stdout + result.stderr
        self.assertNotEqual(result.returncode, 0, diagnostic)
        self.assertIn(diagnostic_part, diagnostic)
        self.assertFalse(output.exists(), diagnostic)
        self.assertNotIn("Output VTK:", diagnostic)
        return diagnostic
