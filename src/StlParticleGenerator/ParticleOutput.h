// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include <string>

#include <TNL/Devices/Cuda.h>
#include <TNL/Particles/DefaultConfig.h>
#include <TNL/Particles/ParticlesCellList.h>

#include "Geometry.h"

namespace TNL::StlParticleGenerator {

using ParticleSystem = TNL::Particles::ParticlesCellList<
   TNL::Particles::DefaultConfig< 3, TNL::Devices::Cuda, float, int, int >,
   TNL::Devices::Cuda >;

struct ParticleGenerationStats
{
   Index allocatedPointCount = 0;
   Index rejectedPointCount = 0;
   Index retainedPointCount = 0;
};

// keepMask uses x-fastest lattice indices: 1 retains a center and 0 rejects it.
ParticleGenerationStats
createCartesianParticles( const LatticeGeometry& lattice, const DeviceMaskArray& keepMask, ParticleSystem& particles );

void
writeParticlesVTK( const ParticleSystem& particles, const std::string& filename );

}  // namespace TNL::StlParticleGenerator

#include "ParticleOutput.hpp"
