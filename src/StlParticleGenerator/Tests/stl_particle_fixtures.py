"""Independent binary-STL fixtures and analytical lattice classification for CLI tests."""

from __future__ import annotations

import math
from pathlib import Path
import struct
from typing import Final, Tuple


Point = Tuple[float, float, float]
Triangle = Tuple[Point, Point, Point]
Box = Tuple[Point, Point]
Bounds = Tuple[Point, Point]

HOLLOW_BOUNDS: Final[Bounds] = ((-1.0, -1.0, -1.0), (4.0, 4.0, 4.0))
OUTER_BOX: Final[Box] = ((0.0, 0.0, 0.0), (3.0, 3.0, 3.0))
INNER_BOX: Final[Box] = ((1.0, 1.0, 1.0), (2.0, 2.0, 2.0))
UNIT_SPACING: Final = 1.0


class FixtureError(Exception):
    """A generated fixture does not satisfy the independent geometry contract."""


def box_triangles(box: Box) -> list[Triangle]:
    """Triangulate an axis-aligned box with the GeometryTests surface layout."""
    minimum, maximum = box
    x0, y0, z0 = minimum
    x1, y1, z1 = maximum
    vertices = [
        (x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
        (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1),
    ]
    faces = [
        (0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7),
        (0, 1, 5), (0, 5, 4), (1, 2, 6), (1, 6, 5),
        (2, 3, 7), (2, 7, 6), (3, 0, 4), (3, 4, 7),
    ]
    return [(vertices[face[0]], vertices[face[1]], vertices[face[2]]) for face in faces]


def _canonical_edge(first: Point, second: Point) -> tuple[Point, Point]:
    def canonical(vertex: Point) -> Point:
        return tuple(0.0 if value == 0.0 else value for value in vertex)

    ordered = sorted((canonical(first), canonical(second)))
    return ordered[0], ordered[1]


def _require_closed_incidence(triangles: list[Triangle]) -> None:
    incidence: dict[tuple[Point, Point], int] = {}
    for triangle in triangles:
        for first, second in ((0, 1), (1, 2), (2, 0)):
            edge = _canonical_edge(triangle[first], triangle[second])
            incidence[edge] = incidence.get(edge, 0) + 1
    if not triangles or any(count != 2 for count in incidence.values()):
        raise FixtureError("fixture must have exactly two triangles on every undirected edge")


def write_binary_boxes(path: Path, boxes: list[Box]) -> Path:
    """Write zero-normal binary STL after checking exact closed-edge incidence."""
    triangles = [triangle for box in boxes for triangle in box_triangles(box)]
    _require_closed_incidence(triangles)
    with path.open("xb") as stream:
        stream.write(bytes(80))
        stream.write(struct.pack("<I", len(triangles)))
        for triangle in triangles:
            coordinates = [value for vertex in triangle for value in vertex]
            stream.write(struct.pack("<12fH", 0.0, 0.0, 0.0, *coordinates, 0))
    return path


def lattice_centers(bounds: Bounds, spacing: float) -> set[Point]:
    """Compute centers independently from the documented centered-floor lattice rule."""
    minimum, maximum = bounds
    axes: list[list[float]] = []
    for axis in range(3):
        length = maximum[axis] - minimum[axis]
        count = math.floor(length / spacing)
        origin = minimum[axis] + (length - count * spacing + spacing) / 2.0
        axes.append([origin + index * spacing for index in range(count)])
    return {
        (x, y, z)
        for z in axes[2]
        for y in axes[1]
        for x in axes[0]
    }


def expected_non_solid(bounds: Bounds, spacing: float, boxes: list[Box]) -> set[Point]:
    """Classify centers from sorted Z-crossing pairs without invoking production code."""
    retained: set[Point] = set()
    for x, y, z in lattice_centers(bounds, spacing):
        crossings: list[float] = []
        for minimum, maximum in boxes:
            if minimum[0] < x < maximum[0] and minimum[1] < y < maximum[1]:
                crossings.extend((minimum[2], maximum[2]))
        crossings.sort()
        solid = any(
            crossings[index] <= z < crossings[index + 1]
            for index in range(0, len(crossings), 2)
        )
        if not solid:
            retained.add((x, y, z))
    return retained


def expected_inside(bounds: Bounds, spacing: float, boxes: list[Box]) -> set[Point]:
    """Complement the raw non-solid parity with the public inside-volume selection."""
    return lattice_centers(bounds, spacing) - expected_non_solid(bounds, spacing, boxes)


def hollow_inside_points() -> set[Point]:
    return expected_inside(HOLLOW_BOUNDS, UNIT_SPACING, [OUTER_BOX, INNER_BOX])


def solid_inside_points() -> set[Point]:
    return expected_inside(OUTER_BOX, UNIT_SPACING, [OUTER_BOX])
