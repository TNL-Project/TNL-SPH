// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include <string>

#include "Geometry.h"

namespace TNL::StlParticleGenerator {

TriangleMesh
readBinaryStl( const std::string& path );

}  // namespace TNL::StlParticleGenerator

#include "StlReader.hpp"
