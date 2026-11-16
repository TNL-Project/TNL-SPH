# STL Particle Generator

`stlParticleGenerator_cuda` is a standalone CUDA command-line tool that samples the fluid space around a binary STL solid. You give it a mesh, an axis-aligned box, and a spacing; it builds a centered Cartesian lattice inside the box, decides which centers lie inside the solid, and writes the remaining centers to a binary legacy VTK file as particles. An optional seed point restricts the output to the single fluid region connected to that seed.

The tool lives in tnl-sph and links only TNL. The surface classification arithmetic is a standalone port of the proven LBM3 voxelizer, but no LBM3 header is included and no LBM3 code is linked. Particles are stored with `TNL::Particles::ParticlesCellList` and written with `TNL::Particles::Writers::VTKWriter`. The output contains positions only; no density, velocity, or any other physical field is created, and the tool has no coupling to any SPH solver.

## How it works in brief

One run follows this pipeline, in order:

```
required CLI options
  -> binary STL validation (structure + edge closure)
  -> full-mesh Z-ray crossings (count, scan, store, sort)
  -> non-solid mask (sorted interval parity per lattice column)
  -> optional 6-connected seed component filter
  -> TNL particle fill, sentinel removal, compaction
  -> binary positions-only VTK (atomic replace)
```

For every lattice center the tool asks one question: does this center lie inside the solid? It answers by counting ray crossings, not by healing or repairing the mesh. A vertical ray is fired upward (along +Z) through each lattice column; every surface triangle the ray pierces records a crossing height. Sorting the heights and pairing them in order yields solid intervals; a center inside an interval is solid, everything else is fluid. Without a seed, every fluid center becomes a particle. With a seed, only the fluid centers reachable from the seed through face-adjacent fluid centers survive.

Two properties of this pipeline are worth stating up front. First, the requested bounds only select which particles are generated; the mesh itself is never clipped or trimmed before classification, so a box that cuts through the solid produces a correctly cropped sample. Second, the classification is a sampling of the input surface at the chosen resolution, and this is its entire contract: it is not mesh healing, not a rendering raytracer, and not Boolean CSG. The next section explains exactly what that means.

## The algorithm in detail

### The sampled lattice

For each axis independently, with requested extent `L = max - min` and spacing `h`:

```
N  = floor(L / h)                    (must be >= 1)
c0 = min + (L - N*h + h) / 2
ci = c0 + i * h                      for i = 0 .. N-1
```

The centers are inset so that the uncovered remainder `(L - N*h)` splits evenly on both sides. The per-axis count must be at least one: an extent that cannot fit a single center is rejected. `origin = (c0x, c0y, c0z)`, and the lattice has `N_x * N_y * N_z` centers in total, indexed x-fastest as `i + Nx * (j + Ny * k)`.

Worked example: bounds `[0,0,0] .. [3.25, 2.5, 1.75]` with `h = 1` give `N = (3, 2, 1)` and exactly six centers:

| Axis | L | N | c0 | Centers |
|---|---|---|---|---|
| x | 3.25 | 3 | 0.625 | 0.625, 1.625, 2.625 |
| y | 2.50 | 2 | 0.75 | 0.75, 1.75 |
| z | 1.75 | 1 | 0.875 | 0.875 |

This count rule is an intentional, documented difference from LBM3. LBM3's grid builder computes a coarse skeleton count `int(L / (2h))` and doubles it ([gridBuilderFunctions.h](../../../LBM3/include/gridBuilderFunctions.h), `gridBuilderFunctions.h:29-39`), which forces an even fine count. This tool uses `N = floor(L/h)` directly. When `L` divides evenly by `h` the two rules agree; when it does not, this tool can place one more center per axis than the LBM3 skeleton rule would. The six-point example above is a tested fixture of this tool's convention, not a claim of LBM3 lattice equivalence for non-divisible domains.

The lattice math runs in double precision on the host. Every center is also preflight-checked in float (see [Numerical hardening](#numerical-hardening-keeping-host-and-device-consistent)), because the particle positions and the cell-list indexing downstream run in float.

### Binary STL validation

The reader in [StlReader.hpp](StlReader.hpp) accepts one binary STL file and nothing else. The standard layout is an 80-byte header, a little-endian `uint32` triangle count, then 50 bytes per triangle. The file size must equal `84 + 50 * T` exactly, the triangle count must be nonzero, and the flattened coordinate count `3 * T` must fit an `int`. Each 50-byte record is decoded numerically, one little-endian float word at a time: the three normal floats first, then the nine vertex floats. The two attribute bytes at the end of each record are the only skipped bytes. Assembling a 32-bit word from four bytes and converting it to `float` is a value conversion, not a record overlay: no whole-record struct cast, `memcpy`, or layout assumption exists anywhere in the reader.

Per-triangle checks:

- all nine coordinates must be finite;
- the three vertices must be pairwise distinct;
- the triangle must have nonzero area (cross product of two edges in double precision).

After the per-triangle pass, the whole mesh undergoes an edge-closure check. Every triangle contributes three undirected edges keyed by exact float coordinates, with signed zero canonicalized (`-0.0` becomes `+0.0`) on the validation copies and endpoints sorted. The stored records themselves keep the raw decoded bits, negative zero included. Each distinct edge must be incident to exactly two triangles. This is deliberately called an edge-closed triangle-soup check: it verifies combinatorial closure at exact coordinates, and nothing more. Facet orientation, normal consistency, and manifoldness beyond edge incidence are not attested. Input normals never influence this check or any other decision; how they are stored is described in the next section. There is no welding, tolerance merging, or repair of any kind; a mesh that fails the check is an error, not a best-effort input. The check sorts `3T` edges, so it costs `O(T log T)` on the host.

### The typed triangle mesh

After validation, the mesh lives on the device as one typed array. The numeric types come from [Geometry.h](Geometry.h):

- `FloatPoint` is `TNL::Containers::StaticVector< 3, float >`, a three-component float point vector.
- `MeshTriangle` holds `TNL::Containers::StaticArray< 3, FloatPoint > vertices{}` plus `FloatPoint storedNormal{}`: three decoded vertices and the decoded record normal.
- `TriangleMesh` owns a single `DeviceArray< MeshTriangle > triangles`; `MeshView` is its const view type. There is exactly one owner and no second representation: counts derive from `mesh.triangles.getSize()`, and there are no separate per-coordinate arrays and no separate triangle-count member.

Each stored vertex keeps its original decoded bit pattern, including negative zero. Signed zero is canonicalized only on the separate validation copies used for the topology keys described above. The stored normal is inert metadata: it is decoded and retained exactly as it arrived, but it is never validated for vertex validity, normalized, consulted for solidity or orientation, or written to the VTK output. NaN and infinite normals are therefore accepted input by design. This acceptance does not extend to vertices: a non-finite vertex coordinate is a read failure. Every plane normal used by the ray stage is computed from the shifted triangle vertices, never from the STL normal field.

Host code never indexes the CUDA array directly. The ray preflight and the native tests copy the device mesh into a host `Array< MeshTriangle, Devices::Host >` first; those copies are transient validation aids, not a second mesh.

Point arithmetic uses TNL's numeric containers where that keeps the code readable: the shifted vertices are computed with `StaticVector` subtraction, plane normals with `TNL::Containers::VectorProduct`, and each such expression is materialized immediately into a local `FloatPoint` value. These vector forms evaluate the same per-component float expressions as the scalar code they replaced; no matrix types or new approximate kernels are involved.

### Ray crossings on the GPU

The core of [RayVoxelizer.hpp](RayVoxelizer.hpp) computes, for each lattice column `(i, j)`, the heights at which a `+Z` ray at `(c0x + i*h, c0y + j*h)` crosses the mesh. The mesh is always the complete input mesh; bounds never trim it first.

The intersection test uses fixed-point integer arithmetic, ported from LBM3's `voxelizerFunctions.h:5-65` (the function `getRayHitYesNo`). In this tool the query is `getRayHitYesNo( RayIndex, Weights, const ProjectedTriangle& )`: the ray's lattice position, the three running edge-function weights, and the projected triangle (its projected vertices plus its three fixed-point edges) each travel as one grouped value instead of a long ungrouped list of scalar arguments. These are small `detail` aggregates over plain `int` and `int64` members (`RayIndex`, `ProjectedPoint`, `FixedEdge`, `Weights`, `ProjectedTriangle`), deliberately not floating-point vector or matrix geometry; the fixed-point domain stays integer. Each vertex is shifted by the lattice origin, scaled by `500 / h`, rounded to an integer, doubled, and offset by one. One spacing therefore equals 1000 fixed-point units, rays sit at even coordinates `1000*i, 1000*j`, and projected vertices are odd. A vertex that lands exactly on a lattice plane can never coincide with a ray. Edge functions (`wab`, `wbc`, `wca` in `int64`) are evaluated against the projected triangle and updated incrementally per column step. A projected signed area of zero (a triangle parallel to the ray) contributes no crossings.

The tie handling is where most naive voxelizers double-count or drop surface hits. When a ray lands exactly on a projected edge or vertex, the strict interior test (`all w > 0`) and rejection test (`any w < 0`) both decline to answer, and `getRayHitYesNo` resolves the tie with integer sign comparisons: the triangle is translated so the ray sits at the origin, and the position of the opposite vertex relative to the shared edge decides. Because each exact edge has exactly two incident triangles (guaranteed by the reader's closure check), the rules assign the crossing to exactly one of them. A ray grazing a shared face diagonal likewise produces a single crossing. The result is deterministic, orientation-independent, and free of duplicate face or diagonal hits.

For each hit, the crossing height comes from the triangle's plane equation:

```
z = az - (nx * (rayX - ax) + ny * (rayY - ay)) / nz      clamped to [minZ, maxZ]
```

If the plane has no Z slope (`nz == 0`), the recorded height is the midpoint of the triangle's Z extent, which lies within `[minZ, maxZ]` by construction; the clamp governs the computed plane heights. The height converts to a crossing cell with `k = ceil(z / h)` in float, guarded to be finite and inside int range; a violation raises a device flag that the host turns into an overflow error.

The crossings are stored in CSR form. A first kernel pass counts hits per column atomically, an exclusive scan produces `int64` offsets (with `N_x * N_y + 1` entries, the total hit count checked against int capacity), and a second pass stores the `k` values. A final per-column kernel sorts each column's crossings ascending with an insertion sort. Before any pairing, the host copies the offsets back and validates them: offsets must start at zero, be nondecreasing, end exactly at the crossing array size, and every column's count must be even. An odd count is a hard error; the tool never guesses how to pair an unbalanced column.

### Solid classification: sorted intervals

Given the sorted crossings, a center `(i, j, k)` is solid if and only if some consecutive pair `(kStart, kEnd)` in its column satisfies:

```
kStart <= k < kEnd
```

The interval is half-open, which fixes the boundary cases: a center exactly on an entry face is solid, and a center exactly on an exit face is fluid. A column with no crossings at all is entirely fluid. This is the global even-odd parity rule applied along the ray, the same rule LBM3's marker functions use (`markerFunctions.h:18-55`): pairing sorted crossings in order means a center inside an even number of nested or overlapping shells is fluid. Two overlapping solids are therefore not merged; the parity of their combined crossings decides, which differs from a Boolean union. Facet orientation plays no role anywhere in this decision.

The output of this stage is a dense device mask, one byte per lattice center: 1 for fluid, 0 for solid.

Both this mask kernel and the particle fill decompose a linear center index through the one shared helper, `LatticeGeometry::cellIndices( linear )` in [Geometry.hpp](Geometry.hpp). It returns a small `CellIndices` value: with `planeSize = N_x * N_y`, first `k = linear / planeSize`, then `planeOffset = linear - k * planeSize`, then `j = planeOffset / N_x` and `i = planeOffset - j * N_x`. The ray mask consumes `k` and `planeOffset` (the ray within the plane); the particle fill consumes `i`, `j`, `k`. The seed-region filter keeps its own host-side walk and is not part of this helper.

### The optional seed: snapping and connectivity

Without `--seed`, the mask is final: every fluid center becomes a particle, including centers enclosed in internal cavities. There is no exterior-by-default behavior.

With `--seed <x y z>`, the seed must be finite and lie inside the inclusive requested bounds on every axis. It is snapped to the nearest center per axis:

```
idx = floor((seed - c0) / h + 0.5)      then clamped to [0, N-1]
```

The `+0.5` inside `floor` means exact half-cell ties move toward the higher index. If the snapped center turns out to be solid, the run fails outright; the tool does not search for a nearby fluid center. The snapped component is then computed on the host in [RegionFilter.hpp](RegionFilter.hpp): the mask is copied to host (this copy happens only in seeded mode), the snapped center is the BFS start, and a queue walks every fluid center reachable through the six face directions (plus/minus x, y, z) with explicit per-axis bounds checks. Only the visited component is kept.

The hollow-shell fixture shows all three behaviors at once. Take a closed outer cube spanning `[0,3]^3` with an internal cavity `[1,2]^3`, requested bounds `[-1,4]^3`, and `h = 1`. The lattice is 5 x 5 x 5 with centers at `{-0.5, 0.5, 1.5, 2.5, 3.5}` per axis. The shell wall occupies the 27 centers whose coordinates all lie in `{0.5, 1.5, 2.5}`, minus the single center `(1.5, 1.5, 1.5)` that sits in the open cavity: 26 solid centers. Of the remaining 99 fluid centers, 98 surround the shell and 1 is the cavity center. The wall is exactly one center thick, so the cavity center has no six-neighbor path to the exterior, and the three runs give:

- no seed: 99 particles (all fluid centers, cavity included);
- exterior seed: 98 particles;
- cavity seed (for example `1.5 1.5 1.5`): 1 particle.

These are the sampling-level consequences of the geometry, not tuned constants: a thinner wall (below the spacing) would leak, and a thicker wall would move the split.

### From mask to particles: the TNL lifecycle

The particle system is `TNL::Particles::ParticlesCellList` over `DefaultConfig<3, Cuda, float, int, int>`: three dimensions, CUDA device, float positions, integer indices. [ParticleOutput.hpp](ParticleOutput.hpp) drives it through its actual lifecycle:

1. `setSize(totalPointCount)` allocates the point, swap, permutation, and cell-list arrays. It does not activate anything.
2. `setNumberOfParticles(totalPointCount)` then makes all centers active, and the removal counter is set to zero.
3. `setOrigin`, `setDimensions`, and `setSearchRadius` configure the cell list, using float conversions of the lattice origin, the integer dimensions, and the spacing. The cell size equals the spacing, so each center maps to exactly one cell.
4. A `forAll` kernel fills every point with its float center, in the x-fastest lattice order, decomposing each linear index through the same shared `cellIndices` helper the mask uses.
5. A reduction pass rejects centers: it skips points already carrying the `FLT_MAX` sentinel, writes `FLT_MAX` into the x coordinate of each rejected center, and sums the count into the removal counter.
6. `searchForNeighbors()` is called exactly once. In this TNL API that call is the compaction entry point, not decorative neighbor computation: it recomputes cell indices (sentinel points get an invalid cell marker), builds the sort permutation that pushes removed particles to the end, shrinks the active count by the removal count, reorders the points so active particles occupy the front, and rebuilds the cell lists. The tool then verifies that the active count equals `total - rejected` and fails loudly on any mismatch.

The no-argument domain-removal routine from the TNL base class is deliberately not used; it removes a ring of cells around the domain boundary, which is not what this tool wants. The sentinel-based removal is exact.

### Output file and atomic replacement

`writeParticlesVTK` writes through `TNL::Particles::Writers::VTKWriter` in binary legacy format, and the TNL writer is the normative definition of that output. Conceptually the file is:

```
# vtk DataFile Version 5.1
TNL DATA
BINARY
DATASET POLYDATA
POINTS <active> float        <- big-endian float32 x y z, active particles only
VERTICES / OFFSETS / CONNECTIVITY    <- big-endian 64-bit ints, one vertex per particle
```

The writer copies the CUDA point array to the host and emits only the active particles, so rejected centers and `FLT_MAX` sentinels never reach the file. Positions are the only data; there are no field sections.

The write is atomic. A temporary file named `.<output-name>.tmp.<pid>.<counter>` is created with `O_CREAT | O_EXCL` in the destination's own directory (up to 128 attempts with an atomic counter; a non-collision open error fails the run). The output stream is then opened through `/proc/self/fd/<fd>`, which binds the stream to the already-reserved inode, so no pathname substitution or competing truncation can redirect it. After a flush and a close, both checked for errors, the temporary is renamed over the destination. On any failure after the temporary exists, its destructor removes it. A failed run therefore leaves an existing destination file byte-for-byte untouched, and a successful run replaces it in one rename.

Two consequences for users: the output's parent directory must already exist (the tool never creates directories), and an existing destination must be a regular file (replacing a directory or device node is an error).

## Using the tool

### Building

From the tnl-sph worktree, already configured (see the repository's `AGENTS.md` for the initial CMake configure):

```sh
cmake --build build --target stlParticleGenerator_cuda --parallel 2
```

Two parallel jobs is a hard project rule; template-heavy CUDA builds get killed by the OOM killer above that. To also build the direct CUDA test executables used by CTest:

```sh
cmake --build build --parallel 2 \
  --target stlParticleGenerator_cuda stlParticleGeneratorGeometryTests_cuda stlParticleGeneratorParticleTests_cuda
```

The executable lands at `build/src/StlParticleGenerator/stlParticleGenerator_cuda` (the build tree mirrors the source tree).

### Command-line contract

| Option | Value | Required | Meaning |
|---|---|---|---|
| `--input` | string | yes | input binary STL file |
| `--output` | string | yes | output binary legacy VTK file |
| `--spacing` | real | yes | Cartesian spacing `h`, positive and finite |
| `--min` | `x y z` | yes | requested domain minimum |
| `--max` | `x y z` | yes | requested domain maximum |
| `--seed` | `x y z` | no | seed point for one connected fluid region |

Parsing rules, all of them enforced before any geometry runs:

- `--help` works only as the sole command-line argument: it prints the option list plus a `--help` line and exits zero. A `--help` mixed with other arguments is a failure, with a specific message saying it must be the sole argument.
- Every numeric token must parse completely (`std::from_chars`, general format). Trailing junk like `5x`, empty values, or `+-3` are rejected. One optional leading `+` is accepted, which `std::from_chars` by itself would refuse. Scientific notation (`1e-3`) is fine.
- `--min`, `--max`, and `--seed` consume exactly the next three non-option tokens. A wrong count (including a bare `--seed` with nothing after it) is an error; a malformed or short `--seed` fails the run rather than silently meaning "no seed".
- `--spacing` takes exactly one value and rejects a trailing second value.
- Repeated options: the first occurrence wins. TNL stores parsed parameters in an unordered map whose insert does not overwrite an existing key, so `--spacing 5 --spacing 7` runs with 5.
- The tool rewrites the argument list internally before handing it to TNL's list parser: after each list option's values, a sacrificial token is inserted so that the option following a list is not swallowed (this TNL fork's list parser skips one token after list values). The observable effect is simply that options may appear in any order.
- Values that parse as `nan` or `inf` pass token validation but are rejected when options are read: spacing must be positive and finite, and all list values must be finite.

Not supported, by design: ASCII STL, multiple STL files, mesh repair or welding, exterior-region inference without a seed, multiple seeds, 18- or 26-connectivity, wall layers, SPH fields of any kind, solver coupling, refinement or multigrid machinery, unit conversion, and configuration files.

### A worked example: the LBM3 pipe

From the parent workspace that contains both the `tnl-sph` checkout and its `LBM3` sibling (here `/home/haladto1/playground/initializer`), with `tnl-sph` built:

```sh
tnl-sph/build/src/StlParticleGenerator/stlParticleGenerator_cuda \
  --input /home/haladto1/playground/initializer/LBM3/cases/poiseuilleFlow/pipeD20L200STL.STL \
  --output /tmp/opencode/pipe-fluid.vtk \
  --spacing 5 \
  --min -10 -10 -100 \
  --max 10 10 100 \
  --seed 0 0 0
```

The input is given as an absolute path because the two checkouts are siblings: a relative `LBM3/...` path only resolves when the current directory is that parent workspace, and it does not resolve from inside `tnl-sph` itself.

Expected output:

```text
Triangles: 376
Grid: 4 x 4 x 40
Seeded: yes
Snapped seed index: 2, 2, 20
Snapped seed center: 2.5, 2.5, 2.5
Rejected: 160
Retained: 480
Output VTK: /tmp/opencode/pipe-fluid.vtk
```

Why these numbers: the pipe mesh spans `[-12.5, 12.5] x [-12.5, 12.5] x [-100, 100]` with 376 triangles. The requested box `[-10,10] x [-10,10] x [-100,100]` with `h = 5` produces a 4 x 4 x 40 lattice; the XY centers are `{-7.5, -2.5, 2.5, 7.5}` and the Z centers are `-97.5 + 5k` for `k = 0..39`. These bounds deliberately avoid centers exactly on the nominal radius-10 circular wall, so no surface-tie case affects the count. The seed snaps to index `(2, 2, 20)`, center `(2.5, 2.5, 2.5)`, inside the passage. Twelve of the sixteen XY columns satisfy `x^2 + y^2 < 100`, so the connected fluid region holds `12 * 40 = 480` particles; the remaining 160 centers are solid annulus and are rejected. The output is a single binary VTK file.

For this exact sample the file has been decoded byte by byte: it is 13,590 bytes total, consisting of a 77-byte `POINTS 480 float` header, 5,760 bytes of big-endian XYZ float data (480 points), then `VERTICES 481 480` topology with big-endian 64-bit offsets `0..480` and connectivity `0..479`, and nothing else: no field sections and no trailing bytes. Different point counts change the header line, the counts, and the total size, so treat these numbers as sample-specific facts, not constants of the format.

The generic invocation, from the tnl-sph worktree:

```sh
build/src/StlParticleGenerator/stlParticleGenerator_cuda \
  --input <binary-stl> --output <vtk> --spacing <h> \
  --min <x> <y> <z> --max <x> <y> <z> [--seed <x> <y> <z>]
```

The output path's parent directory must exist before the run; `/tmp/opencode` is used above as an existing scratch location.

### Console report and exit codes

A successful run prints the triangle count, the lattice dimensions, whether a seed was used (and if so, the snapped index and center), the rejected and retained counts, and the output path, then exits zero. Retained particles are what the VTK file contains; rejected counts every center dropped for being solid or (in seeded mode) not connected to the seed. A run without a seed that retains zero particles still succeeds and writes a valid empty VTK, with a warning on stderr.

Any failure prints `StlParticleGenerator generation failed: <reason>` on stderr and exits nonzero. Failures never leave a partial output file: an existing destination keeps its bytes, and temporary files are removed.

### Validation and error cases

| Input | Result |
|---|---|
| missing / unknown / wrongly typed option | parse failure |
| wrong list arity (`--min 1 2`), bare `--seed` | parse failure |
| partially parsed or non-finite reals | parse or option-read failure |
| non-positive or non-finite spacing | failure before geometry |
| `min >= max` on any axis, non-finite bounds or extent | failure |
| extent too small for one center | failure |
| lattice dimension or total count beyond int capacity | overflow failure |
| center without a usable float representation (including exactly `FLT_MAX`) | failure before allocation |
| STL missing, shorter than 84 bytes, size != `84 + 50*T`, zero triangles, truncated record | read failure |
| non-finite, repeated, or collinear triangle vertices | read failure |
| exact undirected edge with incidence != 2 | closure failure |
| XY lattice dimension above 1000001, fixed-point projection beyond checked bounds | overflow failure |
| odd per-column crossing count | hard error, never mis-paired |
| seed outside inclusive bounds, non-finite, or snapped to a solid center | failure; no nearby-fluid search |
| output parent missing, destination not a regular file, unwritable, stream failure | failure; existing file preserved |

### Units and numeric types

All inputs (spacing, bounds, seed) are in the same units as the STL file's coordinates. Nothing is converted or scaled. Precision is not one blanket choice; three numerical domains cooperate, each fixed where the source fixes it:

| Stage | Type |
|---|---|
| CLI values, lattice math, seed snapping, region filtering | double (host) |
| STL file fields, stored `MeshTriangle` vertices and stored normals, shifted device geometry, plane normals from shifted vertices, crossing-height evaluation | float32 |
| projected ray coordinates and edge-function weights (`RayIndex`, `ProjectedTriangle`, `Weights`) | int / int64 fixed-point |
| crossing cells, lattice indices | int |
| CSR offsets | int64 |
| mask | one byte per center |
| particle positions and VTK points | float32 (big-endian in the file) |

The three domains meet at well-defined seams. Host lattice and validation computations run in double, including the reader's collinearity test, which is computed from exact float-to-double values of the (signed-zero-canonicalized) validation copies. Device geometry works in float: vertices are shifted by the float grid origin, and plane normals come from float cross products of the shifted vertices. The ray domain is fixed-point: those shifted float vertices are projected to integers (`round(v * 500/h) * 2 + 1`), and all edge-function and weight arithmetic runs in `int64` from there. The float-to-integer projection is a rounding step by design; the tie rules described earlier, not float exactness, decide what happens at shared edges.

### Numerical hardening: keeping host and device consistent

The lattice is computed in double on the host, but particle positions and TNL's cell indexing run in float on the device. TNL computes a particle's cell as `floor((position - origin) / spacing)` in float arithmetic. The release build compiles CUDA code with fast-math options (FMA contraction, approximate division, flush-to-zero), and under those options the device could evaluate that expression differently than the host would: a center that passes host validation could round to a different float, or land in a different or invalid cell, on the device.

Two guards close that gap:

1. A host preflight ([Geometry.hpp](Geometry.hpp)) verifies every center before allocation: its float conversion must be finite, must not equal `FLT_MAX` (the reserved removal sentinel), and must map to a cell inside the configured dimensions when the cell index is computed in float, exactly mirroring TNL's expression.
2. The tool's CMake applies `-fmad=false -prec-div=true -ftz=false` to its own CUDA compilations, after the inherited release fast-math options, so the device evaluates the index arithmetic the way the host preflight modeled it. The flags are scoped to this tool's targets only.

The motivating regression is now a test: with `h = 4.967625350325899e36` and an extent that yields a 69 x 1 x 1 lattice, center 68 converts to the float just below `FLT_MAX` (`0x7f7ffffe`). Before the scoped flags, fast-math device arithmetic rounded it to `FLT_MAX` while the host got `0x7f7ffffe`, so host and device disagreed about a valid center. With the flags, both compute `0x7f7ffffe` (207 compared coordinates in the test), and both all-keep (69 retained) and all-reject (0 retained) masks behave identically on host and device. The point to take away is the mechanism, not the history: the preflight decides validity, and the compile options make the device agree with it.

### Tests and what they prove

The focused CTest suite covers everything described above:

```sh
ctest --test-dir build -R '^StlParticleGenerator\.(Geometry|Particles|Cli|Default|Seed|Validation|Numeric|RealPipe)$' \
  --output-on-failure --parallel 2
```

Eight test groups are registered: `Geometry` and `Particles` (direct CUDA assertion executables built from `Tests/GeometryTests.cu` and `Tests/ParticleTests.cu` in [Tests/](Tests/)), and `Cli`, `Default`, `Seed`, `Validation`, `Numeric`, and `RealPipe` (Python standard-library `unittest` cases dispatched by `Tests/testStlParticleGenerator.py`). The Python tests need no packages beyond the standard library, and the production binary never calls Python.

The native geometry executable pins the typed storage directly. A 12-record cube fixture carries twelve distinct arbitrary normal triplets, including a NaN payload (`0x7fc12345U`), positive and negative infinity, and vertex components set to negative zero. Every component is compared raw bit-for-bit with C++20 `std::bit_cast`: exactly 108 vertex plus 36 stored-normal comparisons, 144 in total, counted by the test itself. The same arbitrary-normal mesh is then classified against the analytic cube oracle and must stay exactly 27 solid (masked-off) and 98 non-solid (active) centers, proving stored normals cannot move the classification. The shared index helper has its own fixture: ten explicitly authored `(linear, i, j, k, planeOffset)` tuples on a 2 x 3 x 4 lattice, including six nonzero-k cases, each round-tripped through the x-fastest `linearIndex`. The native particle executable deliberately keeps its own explicit index decomposition and expected coordinate sets rather than calling the production helper, so it stays an independent oracle for the particle stage.

A CUDA memory check of the particle test executable:

```sh
compute-sanitizer --tool memcheck --target-processes all --error-exitcode=1 \
  build/src/StlParticleGenerator/stlParticleGeneratorParticleTests_cuda
```

Observed on the current source: all 8 groups pass, in six to seven seconds total on the local test GPU. The `RealPipe` case asserts the exact 480-point set described in the example above. These results cover this tool's own suite; they make no claims about the project's cluster, infrastructure, or solver regression tiers, which were not run for this tool.

### Cost and memory behavior

- STL edge closure: host sort of `3T` edges, `O(T log T)`.
- Ray construction: two device passes over triangles times their covered columns, plus a per-column insertion sort whose cost depends on the hit count of that column (small for typical surfaces).
- Peak device memory is dominated by the mask (one byte per lattice center), the crossing array (one int per hit), the CSR offsets, and the typed mesh: one `DeviceArray< MeshTriangle >` whose numeric payload is 3 vertices x 3 floats + 3 normal floats = 12 float components per triangle, plus whatever padding the layout adds. Use `sizeof( MeshTriangle )` for the actual allocated record size rather than assuming a constant. All twelve numeric floats live on the device; there is no second scalar mesh. Host memory is not zero, though: the reader decodes into a host triangle array before assigning it to the device owner, and the ray preflight copies the device mesh to the host for validation. Those copies are transient, not a parallel representation.
- Seeded mode copies the dense mask to the host and runs a BFS that is linear in the number of lattice centers (one state byte and one queue slot per visited cell). Unseeded mode never copies the mask to the host for filtering.
- Particle compaction and VTK writing delegate to TNL calls; no asymptotic claims are made beyond them.
- Observed runtimes on the test fixtures (hundreds of centers) are on the order of seconds. Treat that as QA evidence, not a benchmark.

### Limitations and self-check

- A wall thinner than the spacing can vanish from the sample: if its two crossings fall between adjacent centers, no center becomes solid and fluid connects through it. Choose `h` relative to the thinnest feature you care about.
- The seed is snapped to the nearest center, and the retained region is whatever is six-connected at the sampling resolution. A narrow neck closed at this resolution disconnects regions; a seed whose snapped center is solid is an error, not a search.
- The input must be one finite, edge-closed triangle soup (exactly two triangles per exact undirected edge). Orientation is not attested, and stored normals are inert metadata: retained as decoded but never used for geometry, classification, or output. No repair is attempted.
- Surface and tie behavior is deterministic but resolution-dependent: faces exactly through centers, shared diagonals, and thin features are resolved by the rules above at the chosen `h`, not by geometric tolerance.
- Unseeded output includes enclosed cavities. There is no exterior default and no automatic cavity detection.
- All inputs must share the STL file's units.
- Extreme lattices are rejected by fixed guards (int capacities, the 1000001 XY dimension bound, fixed-point projection limits around `5e8` scaled units, float representability) rather than silently mis-sampled.

### Source map and provenance

```
src/StlParticleGenerator/
├── CMakeLists.txt            targets, scoped CUDA arithmetic options, CTest registrations
├── stlParticleGenerator.cu   CLI prevalidation and normalization, orchestration, console report
├── Geometry.h / .hpp         lattice types; typed mesh types (FloatPoint, MeshTriangle,
│                             TriangleMesh, MeshView); CellIndices / cellIndices; centers;
│                             host float preflight
├── StlReader.h / .hpp        binary STL numeric decoding (vertices plus inert stored normals)
│                             and edge-closure validation
├── RayVoxelizer.h / .hpp     CUDA Z-ray crossings with grouped ray-query data, CSR storage,
│                             non-solid mask
├── RegionFilter.h / .hpp     seed snapping and 6-connected component filter
├── ParticleOutput.h / .hpp   TNL particle lifecycle, compaction, atomic VTK writer
└── Tests/                    GeometryTests.cu and ParticleTests.cu assertion executables plus
                              the Python unittest cases
```

Provenance of the ideas, for reviewers tracing the arithmetic:

- Ray tie handling and crossing arithmetic: port of [voxelizerFunctions.h](../../../LBM3/include/voxelizerFunctions.h) `:5-65` (`getRayHitYesNo`), restructured onto this tool's typed triangle mesh with grouped ray-query values; the count/scan/store/sort passes follow the same scheme.
- Interval membership `kStart <= k < kEnd`: mirrors [markerFunctions.h](../../../LBM3/include/markerFunctions.h) `:18-55` (`markWallCells`).
- Centered origin formula: same offset shape as [gridBuilderFunctions.h](../../../LBM3/include/gridBuilderFunctions.h) `:29-42`, with this tool's own count rule (documented above).
- Binary STL record layout: the standard `84 + 50*T` format; the reader is a standalone implementation with stricter validation.
- Mesh and point numerics: TNL containers, specifically `StaticVector`/`StaticArray` for `FloatPoint` and `MeshTriangle`, and `VectorProduct` for plane normals. No matrix types are used for data storage.
- Particle storage, compaction, and output: TNL, specifically [Particles.hpp](../../build/_deps/tnl-src/src/TNL/Particles/Particles.hpp) (`setSize` allocates only), [ParticlesCellList.hpp](../../build/_deps/tnl-src/src/TNL/Particles/ParticlesCellList.hpp) (`searchForNeighbors` compaction), and [VTKWriter.hpp](../../build/_deps/tnl-src/src/TNL/Particles/Writers/VTKWriter.hpp) (file layout).

No LBM3 header is included and no LBM3 target is linked; only the arithmetic listed above was ported, and this README is the user-facing record of the algorithm and its constraints.
