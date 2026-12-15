"""Real pipe-D20-L200 CUDA regression with independent STL and VTK oracles."""

from __future__ import annotations

import math
from pathlib import Path
import struct
from typing import Final

from stl_particle_test_common import GeneratorIntegrationTest
from vtk_particle_reader import read_particle_vtk


PIPE_INPUT: Final = Path(
    "/home/haladto1/playground/initializer/LBM3/cases/poiseuilleFlow/pipeD20L200STL.STL"
)
EXPECTED_LOCAL_BOUNDS: Final = ((-12.5, -12.5, -100.0), (12.5, 12.5, 100.0))


class RealPipeGenerationTest(GeneratorIntegrationTest):
    def test_realpipe_seeded_wall_has_exact_160_point_lattice(self) -> None:
        # Given the real 376-triangle mesh, independently parsed including full bounds.
        if not PIPE_INPUT.is_file():
            self.skipTest(f"external LBM3 pipe fixture is unavailable: {PIPE_INPUT}")
        mesh_bytes = PIPE_INPUT.read_bytes()
        triangle_count = struct.unpack_from("<I", mesh_bytes, 80)[0]
        self.assertEqual(triangle_count, 376)
        self.assertEqual(len(mesh_bytes), 84 + 50 * triangle_count)
        vertices = [
            struct.unpack_from("<3f", mesh_bytes, offset)
            for triangle in range(triangle_count)
            for offset in (
                84 + 50 * triangle + 12,
                84 + 50 * triangle + 24,
                84 + 50 * triangle + 36,
            )
        ]
        minimum = tuple(min(vertex[axis] for vertex in vertices) for axis in range(3))
        maximum = tuple(max(vertex[axis] for vertex in vertices) for axis in range(3))
        self.assertEqual((minimum, maximum), EXPECTED_LOCAL_BOUNDS)
        expected_xy = {
            (x, y)
            for x in (-7.5, -2.5, 2.5, 7.5)
            for y in (-7.5, -2.5, 2.5, 7.5)
            if math.hypot(x, y) >= 10.0
        }
        self.assertEqual(len(expected_xy), 4)
        z_layers = tuple(-97.5 + index * 5.0 for index in range(40))
        expected = {(x, y, z) for x, y in expected_xy for z in z_layers}
        self.assertEqual(len(expected), 160)

        # When the exact required real-pipe invocation runs on CUDA.
        output = self.root / "pipeD20L200.vtk"
        arguments = [
            "--input", str(PIPE_INPUT),
            "--output", str(output),
            "--spacing", "5",
            "--min", "-10", "-10", "-100",
            "--max", "10", "10", "100",
            "--seed", "7.5", "7.5", "0",
        ]
        result = self.invoke(arguments)

        # Then stdout and every consumed VTK byte satisfy the independent analytical oracle.
        diagnostic = result.stdout + result.stderr
        self.assertEqual(result.returncode, 0, diagnostic)
        for text in (
            "Triangles: 376",
            "Grid: 4 x 4 x 40",
            "Seeded: yes",
            "Rejected: 480",
            "Retained: 160",
        ):
            self.assertIn(text, result.stdout)
        self.assertIn(f"Output VTK: {output}", result.stdout)
        parsed = read_particle_vtk(output)
        self.assertEqual(len(parsed.points), 160)
        self.assertEqual(len(set(parsed.points)), 160)
        self.assertEqual(set(parsed.points), expected)
        self.assertTrue(all(math.hypot(x, y) >= 10.0 and abs(z) < 100.0 for x, y, z in parsed.points))
