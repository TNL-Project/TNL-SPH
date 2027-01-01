// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include <array>
#include <vector>

#include <TNL/Devices/Host.h>

#include "Geometry.h"

namespace TNL::StlParticleGenerator::detail {

using HostTriangleArray = TNL::Containers::Array< MeshTriangle, TNL::Devices::Host, Index >;

struct ExactVertex
{
   std::array< float, 3 > coordinates{};

   void
   canonicalizeSignedZero();

   bool
   operator==( const ExactVertex& ) const = default;

   bool
   operator<( const ExactVertex& other ) const;
};

struct ExactEdge
{
   ExactVertex first;
   ExactVertex second;
   Index triangleIndex = 0;
   bool followsOriginalDirection = true;

   bool
   operator==( const ExactEdge& other ) const;

   bool
   operator<( const ExactEdge& other ) const;
};

ExactEdge
makeExactEdge( ExactVertex first, ExactVertex second, Index triangleIndex );

void
validateExactEdgeIncidence( std::vector< ExactEdge >& edges );

HostTriangleArray
selectOuterTriangles( const HostTriangleArray& triangles, const std::vector< ExactEdge >& edges );

}  // namespace TNL::StlParticleGenerator::detail

#include "MeshComponents.hpp"
