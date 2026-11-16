// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include "Geometry.h"

namespace TNL::StlParticleGenerator {

RayCrossings
buildRayCrossings( const TriangleMesh& mesh, const LatticeGeometry& lattice );

DeviceMaskArray
buildNonSolidMask( const RayCrossings& rayCrossings, const LatticeGeometry& lattice );

DeviceMaskArray
buildInsideMask( const RayCrossings& rayCrossings, const LatticeGeometry& lattice );

}  // namespace TNL::StlParticleGenerator

#include "RayVoxelizer.hpp"

