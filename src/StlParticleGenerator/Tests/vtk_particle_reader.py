"""Strict reader for the positions-only VTK 5.1 emitted by TNL VTKWriter."""

from __future__ import annotations

import math
from pathlib import Path
import struct
from typing import Final, NamedTuple, Tuple


Point = Tuple[float, float, float]
FLOAT32_MAX: Final = 3.4028234663852886e38


class VtkFormatError(Exception):
    """The output is not the exact valid binary particle topology required here."""


class ParticleVtk(NamedTuple):
    points: Tuple[Point, ...]
    offsets: Tuple[int, ...]
    connectivity: Tuple[int, ...]


def _expect(data: bytes, cursor: int, expected: bytes) -> int:
    end = cursor + len(expected)
    if data[cursor:end] != expected:
        actual = data[cursor:min(end, len(data))]
        raise VtkFormatError(f"expected {expected!r} at byte {cursor}, found {actual!r}")
    return end


def _points_declaration(data: bytes, cursor: int) -> tuple[int, int]:
    line_end = data.find(b"\n", cursor)
    if line_end < 0:
        raise VtkFormatError("unterminated POINTS declaration")
    try:
        fields = data[cursor:line_end].decode("ascii").split()
    except UnicodeDecodeError as error:
        raise VtkFormatError("POINTS declaration is not ASCII") from error
    if len(fields) != 3 or fields[0] != "POINTS" or fields[2] != "float":
        raise VtkFormatError("POINTS declaration must be 'POINTS <count> float'")
    try:
        count = int(fields[1])
    except ValueError as error:
        raise VtkFormatError("POINTS count is not an integer") from error
    if count < 0 or fields[1] != str(count):
        raise VtkFormatError("POINTS count must be a canonical nonnegative integer")
    return count, line_end + 1


def _unpack(data: bytes, cursor: int, count: int, code: str) -> tuple[tuple, int]:
    item_size = struct.calcsize(code)
    payload_size = count * item_size
    end = cursor + payload_size
    if end > len(data):
        raise VtkFormatError(f"truncated {code} payload: need {payload_size} bytes at {cursor}")
    values = struct.unpack_from(f">{count}{code}", data, cursor) if count else ()
    return values, end


def parse_particle_vtk(data: bytes) -> ParticleVtk:
    """Parse all points/topology and reject fields, sentinels, truncation, and trailing data."""
    cursor = _expect(
        data,
        0,
        b"# vtk DataFile Version 5.1\nTNL DATA\nBINARY\nDATASET POLYDATA\n",
    )
    count, cursor = _points_declaration(data, cursor)
    flat_points, cursor = _unpack(data, cursor, 3 * count, "f")
    points = tuple(
        (flat_points[index], flat_points[index + 1], flat_points[index + 2])
        for index in range(0, len(flat_points), 3)
    )
    for point in points:
        if any(not math.isfinite(value) or value == FLOAT32_MAX for value in point):
            raise VtkFormatError(f"non-finite or FLT_MAX retained point: {point!r}")

    topology_header = f"\nVERTICES {count + 1} {count}\nOFFSETS vtktypeint64\n".encode("ascii")
    cursor = _expect(data, cursor, topology_header)
    offsets, cursor = _unpack(data, cursor, count + 1, "q")
    cursor = _expect(data, cursor, b"CONNECTIVITY vtktypeint64\n")
    connectivity, cursor = _unpack(data, cursor, count, "q")
    if cursor != len(data):
        raise VtkFormatError(f"unexpected field or trailing data at byte {cursor} of {len(data)}")
    if offsets != tuple(range(count + 1)):
        raise VtkFormatError(f"VERTICES offsets are not [0..{count}]: {offsets!r}")
    if connectivity != tuple(range(count)):
        raise VtkFormatError(f"VERTICES connectivity is not [0..{count - 1}]: {connectivity!r}")
    return ParticleVtk(points, offsets, connectivity)


def read_particle_vtk(path: Path) -> ParticleVtk:
    with path.open("rb") as stream:
        return parse_particle_vtk(stream.read())
