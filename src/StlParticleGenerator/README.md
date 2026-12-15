# STL Particle Generator

`stlParticleGenerator_cuda` is a standalone CUDA command-line tool that samples fluid volumes enclosed by binary STL boundaries. You give it an oriented mesh, an axis-aligned box, and a spacing; it builds a centered Cartesian lattice inside the box, selects centers inside the boundary volume by even-odd parity, and writes those centers to a binary legacy VTK file as particles. An optional seed point restricts the output to a single connected inside region.

### Building

From the tnl-sph worktree, already configured (see the repository's `AGENTS.md` for the initial CMake configure):

```sh
cmake --build build --target stlParticleGenerator_cuda 
```
```sh
cmake --build build stlParticleGeneratorGeometryTests_cuda stlParticleGeneratorParticleTests_cuda
```

The executable lands at `build/src/StlParticleGenerator/stlParticleGenerator_cuda` (the build tree mirrors the source tree).

### Command-line contract

```sh
build/src/StlParticleGenerator/stlParticleGenerator_cuda \
  --input <binary-stl> --output <vtk> --spacing <h> \
  --min <x> <y> <z> --max <x> <y> <z> [--seed <x> <y> <z>]
```

| Option | Value | Required | Meaning |
|---|---|---|---|
| `--input` | string | yes | input binary STL file |
| `--output` | string | yes | output binary legacy VTK file |
| `--spacing` | real | yes | Cartesian spacing `h`, positive and finite |
| `--min` | `x y z` | yes | requested domain minimum |
| `--max` | `x y z` | yes | requested domain maximum |
| `--seed` | `x y z` | no | seed point for one connected inside region |


### Canonical enclosing spheres

The repository includes the exact nested-wall sphere fixtures used to verify this contract. No seed is needed:

```sh
build/src/StlParticleGenerator/stlParticleGenerator_cuda \
  --input src/StlParticleGenerator/example/oneSphere.stl \
  --output /tmp/opencode/oneSphereFluid.vtk \
  --spacing 0.1 --min -2 -2 -2 --max 2 2 2

build/src/StlParticleGenerator/stlParticleGenerator_cuda \
  --input src/StlParticleGenerator/example/twoSpheres.stl \
  --output /tmp/opencode/twoSpheresFluid.vtk \
  --spacing 0.1 --min -2 -2 -2 --max 2 2 2
```


