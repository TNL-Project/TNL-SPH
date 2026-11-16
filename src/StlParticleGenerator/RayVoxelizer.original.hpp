// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include "RayVoxelizer.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

#include <TNL/Algorithms/AtomicOperations.h>
#include <TNL/Algorithms/parallelFor.h>
#include <TNL/Algorithms/scan.h>
#include <TNL/Devices/Host.h>

namespace TNL::StlParticleGenerator {
namespace detail {

struct RayGrid
{
   float originX;
   float originY;
   float originZ;
   float spacing;
   Index xCount;
   Index yCount;
   DeviceIndexArray::ViewType numericError{};
};

struct CountHit
{
   DeviceIndexArray::ViewType counts;

   __cuda_callable__ void
   operator()( const Index ray, const Index )
   {
      TNL::Algorithms::AtomicOperations< Device >::add( counts[ ray ], 1 );
   }
};

struct StoreHit
{
   DeviceOffsetArray::ConstViewType offsets;
   DeviceIndexArray::ViewType cursors;
   DeviceIndexArray::ViewType crossings;

   __cuda_callable__ void
   operator()( const Index ray, const Index k )
   {
      const CrossingOffset position = offsets[ ray ]
                                    + TNL::Algorithms::AtomicOperations< Device >::add( cursors[ ray ], 1 );
      crossings[ position ] = k;
   }
};

__cuda_callable__ int
minimum( const int a, const int b, const int c )
{
   return a < b ? ( a < c ? a : c ) : ( b < c ? b : c );
}

__cuda_callable__ int
maximum( const int a, const int b, const int c )
{
   return a > b ? ( a > c ? a : c ) : ( b > c ? b : c );
}

__cuda_callable__ float
maximum( const float a, const float b, const float c )
{
   return a > b ? ( a > c ? a : c ) : ( b > c ? b : c );
}

__cuda_callable__ float
minimum( const float a, const float b, const float c )
{
   return a < b ? ( a < c ? a : c ) : ( b < c ? b : c );
}

struct RayIndex
{
   int i;
   int j;
};

struct ProjectedPoint
{
   int x;
   int y;
};

struct FixedEdge
{
   CrossingOffset x;
   CrossingOffset y;
};

struct Weights
{
   CrossingOffset ab;
   CrossingOffset bc;
   CrossingOffset ca;
};

struct ProjectedTriangle
{
   ProjectedPoint a;
   ProjectedPoint b;
   ProjectedPoint c;
   FixedEdge ab;
   FixedEdge bc;
   FixedEdge ca;
};

// Port of LBM3 voxelizerFunctions.h:5-65; rays are even and vertices odd.
__cuda_callable__ bool
getRayHitYesNo( const RayIndex rayIndex, const Weights weights, const ProjectedTriangle& triangle )
{
   if( weights.ab > 0 && weights.bc > 0 && weights.ca > 0 )
      return true;
   if( weights.ab < 0 || weights.bc < 0 || weights.ca < 0 )
      return false;

   const int rayXInt = rayIndex.i * 1000;
   const int rayYInt = rayIndex.j * 1000;
   const long long ax0 = triangle.a.x - rayXInt;
   const long long ay0 = triangle.a.y - rayYInt;
   const long long bx0 = triangle.b.x - rayXInt;
   const long long by0 = triangle.b.y - rayYInt;
   const long long cx0 = triangle.c.x - rayXInt;
   const long long cy0 = triangle.c.y - rayYInt;

   if( weights.ab == 0LL ) {
      if( triangle.ab.x == 0LL )
         return cx0 < 0LL;
      if( bx0 > 0LL && cy0 * bx0 > by0 * cx0 )
         return true;
      if( bx0 < 0LL && cy0 * bx0 < by0 * cx0 )
         return true;
   }
   if( weights.bc == 0LL ) {
      if( triangle.bc.x == 0LL )
         return ax0 < 0LL;
      if( cx0 > 0LL && ay0 * cx0 > cy0 * ax0 )
         return true;
      if( cx0 < 0LL && ay0 * cx0 < cy0 * ax0 )
         return true;
   }
   if( weights.ca == 0LL ) {
      if( triangle.ca.x == 0LL )
         return bx0 < 0LL;
      if( ax0 > 0LL && by0 * ax0 > ay0 * bx0 )
         return true;
      if( ax0 < 0LL && by0 * ax0 < ay0 * bx0 )
         return true;
   }
   return false;
}

template< typename HitHandler >
__cuda_callable__ void
visitTriangleHits( const Index triangleIndex, const MeshView mesh, RayGrid grid, HitHandler handleHit )
{
   const MeshTriangle triangle = mesh[ triangleIndex ];
   const FloatPoint gridOrigin{ grid.originX, grid.originY, grid.originZ };
   const FloatPoint a = triangle.vertices[ 0 ] - gridOrigin;
   const FloatPoint b = triangle.vertices[ 1 ] - gridOrigin;
   const FloatPoint c = triangle.vertices[ 2 ] - gridOrigin;
   const float ax = a[ 0 ];
   const float ay = a[ 1 ];
   const float az = a[ 2 ];
   const float bx = b[ 0 ];
   const float by = b[ 1 ];
   const float bz = b[ 2 ];
   const float cx = c[ 0 ];
   const float cy = c[ 1 ];
   const float cz = c[ 2 ];

   const float scale = 500.0F / grid.spacing;
   const int axInt = static_cast< int >( round( ax * scale ) ) * 2 + 1;
   const int ayInt = static_cast< int >( round( ay * scale ) ) * 2 + 1;
   const int bxInt = static_cast< int >( round( bx * scale ) ) * 2 + 1;
   const int byInt = static_cast< int >( round( by * scale ) ) * 2 + 1;
   const int cxInt = static_cast< int >( round( cx * scale ) ) * 2 + 1;
   const int cyInt = static_cast< int >( round( cy * scale ) ) * 2 + 1;
   const int xLimit = ( grid.xCount - 1 ) * 1000;
   const int yLimit = ( grid.yCount - 1 ) * 1000;
   const int xIntMin = max( 0, min( minimum( axInt, bxInt, cxInt ), xLimit ) );
   const int xIntMax = min( xLimit, max( maximum( axInt, bxInt, cxInt ), 0 ) );
   const int yIntMin = max( 0, min( minimum( ayInt, byInt, cyInt ), yLimit ) );
   const int yIntMax = min( yLimit, max( maximum( ayInt, byInt, cyInt ), 0 ) );
   const int iStart = ( xIntMin + 999 ) / 1000;
   const int iEnd = xIntMax / 1000 + 1;
   const int jStart = ( yIntMin + 999 ) / 1000;
   const int jEnd = yIntMax / 1000 + 1;
   if( iStart >= iEnd || jStart >= jEnd )
      return;

   const long long xLongMin = 1000LL * iStart;
   const long long yLongMin = 1000LL * jStart;
   const long long axLong = axInt - xLongMin;
   const long long ayLong = ayInt - yLongMin;
   const long long bxLong = bxInt - xLongMin;
   const long long byLong = byInt - yLongMin;
   const long long cxLong = cxInt - xLongMin;
   const long long cyLong = cyInt - yLongMin;
   const long long abx = bxLong - axLong;
   const long long aby = byLong - ayLong;
   const long long bcx = cxLong - bxLong;
   const long long bcy = cyLong - byLong;
   const long long cax = axLong - cxLong;
   const long long cay = ayLong - cyLong;
   const ProjectedTriangle projectedTriangle{ { axInt, ayInt }, { bxInt, byInt }, { cxInt, cyInt },
                                               { abx, aby }, { bcx, bcy }, { cax, cay } };
   const long long signedArea = abx * bcy - aby * bcx;
   if( signedArea == 0LL )
      return;
   const long long qz = signedArea < 0LL ? -1LL : 1LL;
   const long long wab0 = qz * ( abx * ( -byLong ) - aby * ( -bxLong ) );
   const long long wbc0 = qz * ( bcx * ( -cyLong ) - bcy * ( -cxLong ) );
   const long long wca0 = qz * ( cax * ( -ayLong ) - cay * ( -axLong ) );
   const long long dwabDi = -qz * aby * 1000LL;
   const long long dwabDj = qz * abx * 1000LL;
   const long long dwbcDi = -qz * bcy * 1000LL;
   const long long dwbcDj = qz * bcx * 1000LL;
   const long long dwcaDi = -qz * cay * 1000LL;
   const long long dwcaDj = qz * cax * 1000LL;

   const FloatPoint v1 = b - a;
   const FloatPoint v2 = c - a;
   const FloatPoint planeNormal = TNL::Containers::VectorProduct( v1, v2 );
   const float nx = planeNormal[ 0 ];
   const float ny = planeNormal[ 1 ];
   const float nz = planeNormal[ 2 ];
   const float maxZ = maximum( az, bz, cz );
   const float minZ = minimum( az, bz, cz );
   const float midZ = 0.5F * ( maxZ + minZ );

   Weights rowWeights{ wab0, wbc0, wca0 };
   for( int j = jStart; j < jEnd; ++j ) {
      Weights weights = rowWeights;
      for( int i = iStart; i < iEnd; ++i ) {
         if( getRayHitYesNo( RayIndex{ i, j }, weights, projectedTriangle ) ) {
            const float rayX = i * grid.spacing;
            const float rayY = j * grid.spacing;
            float rayZ = midZ;
            if( nz != 0.0F ) {
               rayZ = az - ( nx * ( rayX - ax ) + ny * ( rayY - ay ) ) / nz;
               if( rayZ > maxZ )
                  rayZ = maxZ;
               else if( rayZ < minZ )
                  rayZ = minZ;
            }
            const float cellCoordinate = ceilf( rayZ / grid.spacing );
            if( ! std::isfinite( cellCoordinate ) || cellCoordinate < -2147483648.0F || cellCoordinate >= 2147483648.0F ) {
               grid.numericError[ 0 ] = 1;
               return;
            }
            handleHit( j * grid.xCount + i, static_cast< int >( cellCoordinate ) );
         }
         weights.ab += dwabDi;
         weights.bc += dwbcDi;
         weights.ca += dwcaDi;
      }
      rowWeights.ab += dwabDj;
      rowWeights.bc += dwbcDj;
      rowWeights.ca += dwcaDj;
   }
}

Index
checkedRayCount( const LatticeGeometry& lattice )
{
   if( lattice.dimensions[ 0 ] <= 0 || lattice.dimensions[ 1 ] <= 0 || lattice.dimensions[ 2 ] <= 0
       || lattice.totalPointCount <= 0 )
      throw std::invalid_argument( "CUDA ray classification requires positive lattice dimensions" );
   const std::int64_t rayCount = std::int64_t{ lattice.dimensions[ 0 ] } * lattice.dimensions[ 1 ];
   const std::int64_t indexLimit = std::numeric_limits< Index >::max();
   if( rayCount > indexLimit / lattice.dimensions[ 2 ] )
      throw std::overflow_error( "CUDA lattice point count exceeds Index capacity" );
   if( rayCount * lattice.dimensions[ 2 ] != lattice.totalPointCount )
      throw std::invalid_argument( "CUDA lattice totalPointCount is inconsistent with its dimensions" );
   return static_cast< Index >( rayCount );
}

int
checkedProjection( const float coordinate, const float scale, const Index triangleIndex )
{
   const float scaled = coordinate * scale;
   if( ! std::isfinite( scaled ) )
      throw std::overflow_error( "STL fixed-point projection overflow at triangle " + std::to_string( triangleIndex ) );
   const float rounded = std::round( scaled );
   if( rounded < -500000000.0F || rounded > 500000000.0F )
      throw std::overflow_error( "STL fixed-point projection exceeds int64 edge arithmetic at triangle "
                                 + std::to_string( triangleIndex ) );
   const int projected = static_cast< int >( rounded ) * 2 + 1;
   if( projected < -1000000000 || projected > 1000000000 )
      throw std::overflow_error( "STL projected coordinate exceeds checked int64 arithmetic" );
   return projected;
}

RayGrid
validateMeshAndGrid( const TriangleMesh& mesh, const LatticeGeometry& lattice )
{
   const Index triangleCount = mesh.triangles.getSize();
   if( triangleCount <= 0 )
      throw std::invalid_argument( "CUDA ray construction requires a non-empty triangle mesh" );
   if( lattice.dimensions[ 0 ] <= 0 || lattice.dimensions[ 1 ] <= 0 || lattice.dimensions[ 2 ] <= 0
       || lattice.totalPointCount <= 0 )
      throw std::invalid_argument( "CUDA ray construction requires positive lattice dimensions" );
   if( lattice.dimensions[ 0 ] > 1000001 || lattice.dimensions[ 1 ] > 1000001 )
      throw std::overflow_error( "CUDA fixed-point ray coordinates exceed checked int64 arithmetic" );

   const std::int64_t flatSize = 3LL * triangleCount;
   if( flatSize > std::numeric_limits< Index >::max() )
      throw std::invalid_argument( "Triangle mesh coordinate count exceeds the standalone Index capacity" );

   const float spacing = static_cast< float >( lattice.spacing );
   const float scale = 500.0F / spacing;
   if( ! std::isfinite( spacing ) || spacing <= 0.0F || ! std::isfinite( scale ) )
      throw std::invalid_argument( "CUDA ray spacing has no positive finite fixed-point scale" );

   RayGrid grid{ static_cast< float >( lattice.origin[ 0 ] ), static_cast< float >( lattice.origin[ 1 ] ),
                 static_cast< float >( lattice.origin[ 2 ] ), spacing, lattice.dimensions[ 0 ], lattice.dimensions[ 1 ] };
   const FloatPoint gridOrigin{ grid.originX, grid.originY, grid.originZ };
   using HostTriangleArray = TNL::Containers::Array< MeshTriangle, TNL::Devices::Host, Index >;
   HostTriangleArray hostTriangles;
   hostTriangles = mesh.triangles;

   for( Index triangle = 0; triangle < triangleCount; ++triangle ) {
      std::array< FloatPoint, 3 > vertices;
      std::array< std::array< int, 2 >, 3 > projected;
      for( Index vertex = 0; vertex < 3; ++vertex ) {
         const FloatPoint shifted = hostTriangles[ triangle ].vertices[ vertex ] - gridOrigin;
         vertices[ vertex ] = shifted;
         for( Index axis = 0; axis < 3; ++axis )
            if( ! std::isfinite( vertices[ vertex ][ axis ] ) )
               throw std::invalid_argument( "STL shifted vertex is non-finite at triangle " + std::to_string( triangle ) );
         projected[ vertex ] = { checkedProjection( vertices[ vertex ][ 0 ], scale, triangle ),
                                 checkedProjection( vertices[ vertex ][ 1 ], scale, triangle ) };
         if( std::abs( static_cast< double >( vertices[ vertex ][ 2 ] ) / spacing )
             > std::numeric_limits< Index >::max() )
            throw std::overflow_error( "STL Z crossing exceeds integer cell capacity at triangle "
                                       + std::to_string( triangle ) );
      }
      for( Index a = 0; a < 3; ++a )
         for( Index b = a + 1; b < 3; ++b )
            for( Index axis = 0; axis < 2; ++axis )
               if( std::abs( static_cast< long long >( projected[ a ][ axis ] ) - projected[ b ][ axis ] ) > 2000000000LL )
                  throw std::overflow_error( "STL projected edge exceeds checked int64 arithmetic" );

      const FloatPoint v1 = vertices[ 1 ] - vertices[ 0 ];
      const FloatPoint v2 = vertices[ 2 ] - vertices[ 0 ];
      const FloatPoint planeNormal = TNL::Containers::VectorProduct( v1, v2 );
      const float nx = planeNormal[ 0 ];
      const float ny = planeNormal[ 1 ];
      const float nz = planeNormal[ 2 ];
      const float maxZ = std::max( { vertices[ 0 ][ 2 ], vertices[ 1 ][ 2 ], vertices[ 2 ][ 2 ] } );
      const float minZ = std::min( { vertices[ 0 ][ 2 ], vertices[ 1 ][ 2 ], vertices[ 2 ][ 2 ] } );
      if( ! std::isfinite( nx ) || ! std::isfinite( ny ) || ! std::isfinite( nz )
          || ! std::isfinite( 0.5F * ( maxZ + minZ ) ) )
         throw std::overflow_error( "STL plane calculation is not finite at triangle " + std::to_string( triangle ) );
   }
   return grid;
}

void
validateCrossingCsr( const RayCrossings& rays, const Index rayCount )
{
   if( rays.offsets.getSize() != rayCount + 1 )
      throw std::invalid_argument( "Ray CSR offsets must have N_x * N_y + 1 entries" );
   using HostOffsetArray = TNL::Containers::Array< CrossingOffset, TNL::Devices::Host, Index >;
   HostOffsetArray offsets;
   offsets = rays.offsets;
   if( offsets[ 0 ] != 0 )
      throw std::invalid_argument( "Ray CSR offsets must start at zero" );
   for( Index ray = 0; ray < rayCount; ++ray ) {
      const CrossingOffset start = offsets[ ray ];
      const CrossingOffset end = offsets[ ray + 1 ];
      if( end < start )
         throw std::invalid_argument( "Ray CSR offsets must be nondecreasing" );
      if( ( end - start ) % 2 != 0 )
         throw std::runtime_error( "Ray crossing count must be even before any pair access; ray "
                                   + std::to_string( ray ) + " has " + std::to_string( end - start ) );
   }
   if( offsets[ rayCount ] != rays.crossings.getSize() )
      throw std::invalid_argument( "Ray CSR terminal offset must equal the crossing array size" );
}

}  // namespace detail

inline RayCrossings
buildRayCrossings( const TriangleMesh& mesh, const LatticeGeometry& lattice )
{
   const Index rayCount = detail::checkedRayCount( lattice );
   const detail::RayGrid validatedGrid = detail::validateMeshAndGrid( mesh, lattice );
   const MeshView meshView = mesh.triangles.getConstView();
   DeviceIndexArray numericError( 1 );
   numericError.setValue( 0 );
   detail::RayGrid grid{ validatedGrid.originX, validatedGrid.originY, validatedGrid.originZ, validatedGrid.spacing,
                         validatedGrid.xCount, validatedGrid.yCount, numericError.getView() };

   DeviceIndexArray hitCounts( rayCount + 1 );
   hitCounts.setValue( 0 );
   auto counts = hitCounts.getView();
   auto countHits = [ = ] __cuda_callable__( const Index triangle ) mutable {
      detail::visitTriangleHits( triangle, meshView, grid, detail::CountHit{ counts } );
   };
   TNL::Algorithms::parallelFor< Device >( 0, mesh.triangles.getSize(), countHits );
   if( numericError.getElement( 0 ) != 0 )
      throw std::overflow_error( "CUDA ray intersection produced a non-finite or out-of-int-range Z cell" );

   RayCrossings rays;
   rays.offsets.setSize( rayCount + 1 );
   auto offsets = rays.offsets.getView();
   auto countsConst = hitCounts.getConstView();
   auto widenCounts = [ = ] __cuda_callable__( const Index ray ) mutable { offsets[ ray ] = countsConst[ ray ]; };
   TNL::Algorithms::parallelFor< Device >( 0, rayCount + 1, widenCounts );
   TNL::Algorithms::inplaceExclusiveScan( rays.offsets );
   const CrossingOffset totalHits = rays.offsets.getElement( rayCount );
   if( totalHits < 0 || totalHits > std::numeric_limits< Index >::max() )
      throw std::overflow_error( "Total CUDA ray crossing count exceeds the standalone array capacity" );

   rays.crossings.setSize( static_cast< Index >( totalHits ) );
   hitCounts.setValue( 0 );
   auto cursors = hitCounts.getView();
   auto crossings = rays.crossings.getView();
   auto offsetsConst = rays.offsets.getConstView();
   auto storeHits = [ = ] __cuda_callable__( const Index triangle ) mutable {
      detail::visitTriangleHits( triangle, meshView, grid, detail::StoreHit{ offsetsConst, cursors, crossings } );
   };
   TNL::Algorithms::parallelFor< Device >( 0, mesh.triangles.getSize(), storeHits );
   if( numericError.getElement( 0 ) != 0 )
      throw std::overflow_error( "CUDA ray intersection produced a non-finite or out-of-int-range Z cell" );

   auto cells = rays.crossings.getView();
   auto sortHits = [ = ] __cuda_callable__( const Index ray ) mutable {
      const CrossingOffset begin = offsetsConst[ ray ];
      const CrossingOffset end = offsetsConst[ ray + 1 ];
      for( CrossingOffset layer = begin + 1; layer < end; ++layer ) {
         const Index key = cells[ layer ];
         CrossingOffset slider = layer - 1;
         while( slider >= begin && cells[ slider ] > key ) {
            cells[ slider + 1 ] = cells[ slider ];
            --slider;
         }
         cells[ slider + 1 ] = key;
      }
   };
   TNL::Algorithms::parallelFor< Device >( 0, rayCount, sortHits );
   return rays;
}

inline DeviceMaskArray
buildNonSolidMask( const RayCrossings& rayCrossings, const LatticeGeometry& lattice )
{
   const Index rayCount = detail::checkedRayCount( lattice );
   detail::validateCrossingCsr( rayCrossings, rayCount );

   DeviceMaskArray mask( lattice.totalPointCount );
   auto maskView = mask.getView();
   const auto offsets = rayCrossings.offsets.getConstView();
   const auto crossings = rayCrossings.crossings.getConstView();
   auto classify = [ = ] __cuda_callable__( const Index cell ) mutable {
      const CellIndices indices = lattice.cellIndices( cell );
      const Index k = indices.k;
      const Index ray = indices.planeOffset;
      bool solid = false;
      const CrossingOffset begin = offsets[ ray ];
      const CrossingOffset end = offsets[ ray + 1 ];
      for( CrossingOffset pair = begin; pair < end; pair += 2 ) {
         const Index kStart = crossings[ pair ];
         if( kStart > k )
            break;
         const Index kEnd = crossings[ pair + 1 ];
         if( kEnd > k ) {
            solid = true;
            break;
         }
      }
      maskView[ cell ] = solid ? 0 : 1;
   };
   TNL::Algorithms::parallelFor< Device >( 0, lattice.totalPointCount, classify );
   return mask;
}

}  // namespace TNL::StlParticleGenerator
