// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include <optional>

#include "Geometry.h"

namespace TNL::StlParticleGenerator {

Dimensions
snappedSeedIndex( const LatticeGeometry& lattice, const Point& seed );

// Keep all non-solid cells without a seed, or only the seed's six-face-connected component.
DeviceMaskArray
filterNonSolidRegion( DeviceMaskArray nonSolidMask,
                      const LatticeGeometry& lattice,
                      const std::optional< Point >& seed = std::nullopt );

}  // namespace TNL::StlParticleGenerator

#include "RegionFilter.hpp"
