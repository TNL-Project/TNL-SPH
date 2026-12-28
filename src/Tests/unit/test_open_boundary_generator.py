"""Geometry checks for the open-boundary particle generator."""

from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np
import suite.bootstrap  # noqa: F401 -- sys.path hook: makes src/tools importable

_DP = 0.1
_SEARCH_RADIUS = 0.25
_PREFIX = "patch"


def prepare():
    """Import VTK-dependent code once, following the unit-suite skip policy."""
    try:
        import vtk
        from vtk.numpy_interface import dataset_adapter as dsa

        import generateOpenBoundaryParticles as generator
    except ImportError as error:
        reason = f"{type(error).__name__}: {error}"
        return {"SKIP": reason}
    return {"SKIP": None, "vtk": vtk, "dsa": dsa, "generator": generator}


def _write_patch(ctx, points, normal, path):
    """Write a temporary legacy VTK patch with the required point arrays."""
    vtk = ctx["vtk"]
    vtk_points = vtk.vtkPoints()
    vtk_points.SetNumberOfPoints(len(points))
    for i, point in enumerate(points):
        vtk_points.SetPoint(i, point)

    normals = vtk.vtkFloatArray()
    normals.SetName("Normals")
    normals.SetNumberOfComponents(3)
    normals.SetNumberOfTuples(len(points))
    areas = vtk.vtkFloatArray()
    areas.SetName("Areas")
    areas.SetNumberOfComponents(1)
    areas.SetNumberOfTuples(len(points))
    for i in range(len(points)):
        normals.SetTuple3(i, *normal)
        areas.SetTuple1(i, 0.01)

    polydata = vtk.vtkPolyData()
    polydata.SetPoints(vtk_points)
    polydata.GetPointData().AddArray(normals)
    polydata.GetPointData().AddArray(areas)
    writer = vtk.vtkPolyDataWriter()
    writer.SetFileName(str(path))
    writer.SetInputData(polydata)
    writer.SetFileTypeToASCII()
    writer.Write()


def _read_patch(ctx, path):
    """Read points and the first normal through the same VTK adapter as the tool."""
    reader = ctx["vtk"].vtkPolyDataReader()
    reader.SetFileName(str(path))
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.Update()
    wrapped = ctx["dsa"].WrapDataObject(reader.GetOutput())
    return np.array(wrapped.Points), np.array(wrapped.PointData["Normals"][0])


def _run_patch(ctx, points, normal):
    """Generate one patch and return its setup, particles, and loaded geometry."""
    with tempfile.TemporaryDirectory() as tmp:
        source = Path(tmp) / "source.vtk"
        output = Path(tmp) / "particles.vtk"
        _write_patch(ctx, points, normal, source)
        loaded_points, loaded_normal = _read_patch(ctx, source)
        setup = {
            "dp": _DP,
            "search_radius": _SEARCH_RADIUS,
            "density": 1000.0,
            f"{_PREFIX}_filename": str(source),
        }
        ctx["generator"].generate_open_boundary_particles(
            setup, _PREFIX, output_filename=str(output)
        )
        generated, _ = _read_patch(ctx, output)
    return setup, generated, loaded_points, loaded_normal


def _vector(setup, name):
    return np.array(
        [setup[f"{_PREFIX}_{name}_{axis}"] for axis in "xyz"], dtype=float
    )


def _compare(label, got, expected):
    if not np.allclose(got, expected, rtol=0.0, atol=1e-6):
        return f"{label}: expected {np.asarray(expected).tolist()}, got {np.asarray(got).tolist()}"
    return None


def _check_geometry(setup, points, normal):
    """Check the descriptor against the loaded interface geometry."""
    p_min = np.min(points, axis=0)
    p_max = np.max(points, axis=0)
    position = p_min - np.dot(p_min - points[0], normal) * normal
    for label, got, expected in (
        ("position1", _vector(setup, "position"), position),
        ("interface size", _vector(setup, "size"), p_max - p_min),
    ):
        failure = _compare(label, got, expected)
        if failure is not None:
            return failure
    return None


def check_vtk_available(ctx):
    """Report VTK availability; geometry checks are clean no-ops without it."""
    if ctx["SKIP"] is not None:
        print(f"vtk module missing - open_boundary_generator checks skipped ({ctx['SKIP']})")
        return None
    print(f"vtk {ctx['vtk'].vtkVersion.GetVTKVersion()} detected - generator checks active")
    return None


def check_axis_aligned_descriptor(ctx):
    """An x-normal patch keeps its interface extents."""
    if ctx["SKIP"] is not None:
        return None
    points = np.array(
        [[1.0, 0.0, 0.0], [1.0, 2.0, 0.0], [1.0, 0.0, 3.0], [1.0, 2.0, 3.0]]
    )
    setup, _, loaded_points, loaded_normal = _run_patch(ctx, points, [1.0, 0.0, 0.0])
    return _check_geometry(setup, loaded_points, loaded_normal)


def check_rotated_descriptor_has_full_extents(ctx):
    """A 45-degree patch has an on-plane position1 and nonzero in-plane extents."""
    if ctx["SKIP"] is not None:
        return None
    origin = np.array([0.2, -0.1, 0.5])
    tangent = np.array([1.0, 1.0, 0.0]) / np.sqrt(2.0)
    points = np.array(
        [origin + u * tangent + [0.0, 0.0, z] for u, z in ((-1, 0), (0, 1), (2, 0), (2, 1))]
    )
    normal = np.array([1.0, -1.0, 0.0]) / np.sqrt(2.0)
    setup, _, loaded_points, loaded_normal = _run_patch(ctx, points, normal)
    return _check_geometry(setup, loaded_points, loaded_normal)


def check_tiny_normal_signs_preserve_geometry(ctx):
    """Tiny signed normal components do not trigger extent loss or axis swaps."""
    if ctx["SKIP"] is not None:
        return None
    points = np.array(
        [[-2.0, -0.3, 0.5], [1.0, -0.3, 0.5], [-2.0, -0.3, 2.5], [1.0, -0.3, 2.5]]
    )
    for normal in ([1e-8, 1.0, 0.0], [-1e-8, -1.0, 0.0]):
        setup, _, loaded_points, loaded_normal = _run_patch(ctx, points, normal)
        failure = _check_geometry(setup, loaded_points, loaded_normal)
        if failure is not None:
            return f"normal {normal}: {failure}"
    return None


def check_particle_preservation(ctx):
    """Buffer generation preserves the expected particle layers and count."""
    if ctx["SKIP"] is not None:
        return None
    points = np.array(
        [[0.0, 2.0, 0.0], [1.0, 2.0, 0.0], [0.0, 2.0, 4.0], [1.0, 2.0, 4.0]]
    )
    setup, generated, loaded_points, loaded_normal = _run_patch(ctx, points, [0.0, -1.0, 0.0])

    layers = int(np.ceil(_SEARCH_RADIUS / _DP))
    expected = np.vstack(
        [loaded_points - layer * _DP * loaded_normal for layer in range(layers)]
    )
    expected -= 0.5 * _DP * loaded_normal
    failure = _compare("generated particles", generated, expected)
    if failure is not None:
        return failure
    if setup[f"{_PREFIX}_n"] != len(points) * layers:
        return f"particle count changed: expected {len(points) * layers}, got {setup[f'{_PREFIX}_n']}"

    return None
