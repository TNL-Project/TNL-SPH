// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include <cstdint>

#include <TNL/Containers/Array.h>
#include <TNL/Containers/StaticArray.h>
#include <TNL/Containers/StaticVector.h>
#include <TNL/Devices/Cuda.h>

namespace TNL::StlParticleGenerator {

using Index = int;
using Real = double;
using Device = TNL::Devices::Cuda;
using Point = TNL::Containers::StaticArray< 3, Real >;
using Dimensions = TNL::Containers::StaticArray< 3, Index >;

template< typename Value >
using DeviceArray = TNL::Containers::Array< Value, Device, Index >;
using DeviceRealArray = DeviceArray< Real >;
using DeviceFloatArray = DeviceArray< float >;
using DeviceIndexArray = DeviceArray< Index >;
using CrossingOffset = std::int64_t;
using DeviceOffsetArray = DeviceArray< CrossingOffset >;
using DeviceMaskArray = DeviceArray< std::uint8_t >;

struct Bounds3
{
   Point minimum{ 0.0, 0.0, 0.0 };
   Point maximum{ 0.0, 0.0, 0.0 };
};

struct CellIndices
{
   Index i;
   Index j;
   Index k;
   Index planeOffset;
};

struct LatticeGeometry
{
   Bounds3 bounds{};
   Real spacing = 0.0;
   Dimensions dimensions{ 0, 0, 0 };
   Point origin{ 0.0, 0.0, 0.0 };
   Index totalPointCount = 0;

   __cuda_callable__ Real center( Index axis, Index centerIndex ) const;
   __cuda_callable__ Index linearIndex( Index i, Index j, Index k ) const;
   __cuda_callable__ CellIndices cellIndices( Index linear ) const;
};

using FloatPoint = TNL::Containers::StaticVector< 3, float >;

struct MeshTriangle
{
   TNL::Containers::StaticArray< 3, FloatPoint > vertices{};
   FloatPoint storedNormal{};
};

struct TriangleMesh
{
   DeviceArray< MeshTriangle > triangles;
};

using MeshView = DeviceArray< MeshTriangle >::ConstViewType;

// Offsets have N_x * N_y + 1 entries; integer k cells are sorted within every column.
struct RayCrossings
{
   DeviceOffsetArray offsets;
   DeviceIndexArray crossings;
};

LatticeGeometry
makeLatticeGeometry( const Bounds3& bounds, Real spacing );

}  // namespace TNL::StlParticleGenerator

#include "Geometry.hpp"
