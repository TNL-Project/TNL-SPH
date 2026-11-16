// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include "RayVoxelizer.h"

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

#include <TNL/Algorithms/AtomicOperations.h>
#include <TNL/Algorithms/parallelFor.h>
#include <TNL/Algorithms/scan.h>
#include <TNL/Devices/Host.h>

// Method: one ray along +Z per lattice column (i, j). Every triangle finds the rays that pass through its XY
// projection and records the Z cell of each crossing. A lattice point is solid iff an odd number of crossings of
// its column lie at or below it (parity rule, so hollows work automatically).
//
// Robustness comes from two things:
//  * exact integer arithmetic: vertex XY coordinates are snapped to a fixed-point grid (1 spacing = fixedPerSpacing
//    units),
//  * a symbolic tie-break: a ray lying exactly on an edge or vertex is treated as shifted by (-eps, -eps^2).
//    The shifted ray never touches an edge, so each crossing of a closed mesh is counted exactly once and the
//    parity of every column is even, whatever the winding or the grid alignment of the CAD vertices.

namespace TNL::StlParticleGenerator {
namespace detail {

// ---- Constants of the fixed-point ray test --------------------------------------------------------------------
// 1) Overflow budget (derived from int64). Every XY coordinate in integer units satisfies |c| < coordinateLimit.
//    Edge vectors are then < 2*limit and a*x + b*y + c in `Edge` (and the triangle area) is < 8*limit^2.
//    8 = 2^3, so limit = 2^((digits - 3) / 2) = 2^30 is the largest power of two that cannot overflow int64.
constexpr int coordinateBits = ( std::numeric_limits< long long >::digits - 3 ) / 2;
constexpr long long coordinateLimit = 1LL << coordinateBits;
static_assert( 8 * ( coordinateLimit - 1 ) * ( coordinateLimit - 1 ) <= std::numeric_limits< long long >::max(),
               "fixed-point edge functions could overflow int64" );

// 2) Capacity (the one free design choice): number of rays supported along X and Y.
constexpr long long maxRayCount = 1LL << 20;  // about 10^6 lattice points per axis

// 3) Resolution (derived): the integer units per lattice spacing that still fit all rays into the budget.
//    Vertices are snapped to this grid (error <= spacing / (2 * fixedPerSpacing)); ray (i, j) is at i*fixedPerSpacing.
constexpr long long fixedPerSpacing = coordinateLimit / maxRayCount;  // 1024
static_assert( ( maxRayCount - 1 ) * fixedPerSpacing < coordinateLimit, "last ray exceeds the coordinate budget" );

// float copy of the limit for the device-side range check (a power of two, hence exact).
constexpr float coordinateLimitF = static_cast< float >( coordinateLimit );
static_assert( static_cast< long long >( coordinateLimitF ) == coordinateLimit, "limit is not exact in float" );

// Z cell indices must fit into Index (2^31 for a 32-bit Index; the float is the first value that does NOT fit).
constexpr float cellLimit = static_cast< float >( std::numeric_limits< Index >::max() );

// Triangle orientation in the XY projection (sign of its area); makes the interior the positive side of each edge.
constexpr long long counterClockwise = 1;
constexpr long long clockwise = -1;

constexpr int verticesPerTriangle = 3;

// Edge function w(x,y) = a*x + b*y + c of the directed edge p->q, oriented so that the triangle interior is on
// the positive side. |w| stays below 8*limit^2 (< 2^63) as long as all coordinates are below coordinateLimit.
struct Edge
{
   long long a, b, c;
   bool wins;  // tie-break: does this triangle claim a ray lying exactly on this edge?

   __cuda_callable__
   Edge( const long long px, const long long py, const long long qx, const long long qy, const long long orientation )
   {
      const long long ex = orientation * ( qx - px );
      const long long ey = orientation * ( qy - py );
      a = -ey;
      b = ex;
      c = ey * px - ex * py;
      // Two triangles sharing an edge see it in opposite directions -> exactly one of them wins (opposite sides),
      // or in the same direction -> both or neither (fold over a silhouette). Parity is kept in both cases.
      wins = ey > 0 || ( ey == 0 && ex < 0 );
   }

   __cuda_callable__ long long
   operator()( const long long x, const long long y ) const
   {
      return a * x + b * y + c;
   }

   __cuda_callable__ bool
   claims( const long long w ) const
   {
      return w > 0 || ( w == 0 && wins );
   }
};

// Rays [begin, end) whose coordinate (fixedPerSpacing * index) lies in [lo, hi], clamped to [0, count).
__cuda_callable__ void
rayRange( const long long lo, const long long hi, const Index count, long long& begin, long long& end )
{
   begin = lo <= 0 ? 0 : ( lo + fixedPerSpacing - 1 ) / fixedPerSpacing;
   end = hi < 0 ? 0 : min( hi / fixedPerSpacing + 1, static_cast< long long >( count ) );
}

// Receives (ray, k) for every crossing. Pass 1 (no storage views): counts the hits of each ray.
// Pass 2: `counts` is a per-ray cursor and k is stored into the ray's slot of the CSR array.
struct HitSink
{
   DeviceIndexArray::ViewType counts;
   DeviceOffsetArray::ConstViewType offsets;
   DeviceIndexArray::ViewType crossings;

   __cuda_callable__ void
   operator()( const Index ray, const Index k )
   {
      const Index slot = TNL::Algorithms::AtomicOperations< Device >::add( counts[ ray ], 1 );
      if( crossings.getSize() > 0 )
         crossings[ offsets[ ray ] + slot ] = k;
   }
};

struct RayCaster
{
   MeshView mesh;
   FloatPoint origin;  // lattice origin
   float spacing;
   float scale;  // fixed-point units per world unit = fixedPerSpacing / spacing
   Index xCount, yCount;
   DeviceIndexArray::ViewType error;  // set to (triangle index + 1) if a triangle cannot be handled safely

   template< typename Sink >
   __cuda_callable__ void
   visit( const Index triangleIndex, Sink sink )
   {
      // 1. Shift to the grid origin and snap XY to integers. Anything non-finite or too large for the exact
      //    64-bit arithmetic below is reported instead of being silently mishandled.
      const MeshTriangle triangle = mesh[ triangleIndex ];
      long long px[ verticesPerTriangle ], py[ verticesPerTriangle ];
      float pz[ verticesPerTriangle ];
      for( int v = 0; v < verticesPerTriangle; ++v ) {
         const FloatPoint p = triangle.vertices[ v ] - origin;
         const float sx = p[ 0 ] * scale;
         const float sy = p[ 1 ] * scale;
         pz[ v ] = p[ 2 ];
         if( ! ( fabsf( sx ) < coordinateLimitF && fabsf( sy ) < coordinateLimitF && std::isfinite( pz[ v ] ) ) ) {  // false for NaN too
            error[ 0 ] = triangleIndex + 1;
            return;
         }
         px[ v ] = static_cast< long long >( roundf( sx ) );
         py[ v ] = static_cast< long long >( roundf( sy ) );
      }

      // 2. Orientation = sign of the projected area. Zero area means the triangle is edge-on to the rays
      //    (e.g. a vertical wall): no ray crosses it, its neighbours account for the surface.
      const long long area = ( px[ 1 ] - px[ 0 ] ) * ( py[ 2 ] - py[ 0 ] ) - ( py[ 1 ] - py[ 0 ] ) * ( px[ 2 ] - px[ 0 ] );
      if( area == 0 )
         return;
      const long long s = area < 0 ? clockwise : counterClockwise;
      const Edge ab( px[ 0 ], py[ 0 ], px[ 1 ], py[ 1 ], s );
      const Edge bc( px[ 1 ], py[ 1 ], px[ 2 ], py[ 2 ], s );
      const Edge ca( px[ 2 ], py[ 2 ], px[ 0 ], py[ 0 ], s );

      // 3. Only the rays under the bounding box of the projection can hit.
      long long iBegin, iEnd, jBegin, jEnd;
      rayRange( min( px[ 0 ], min( px[ 1 ], px[ 2 ] ) ), max( px[ 0 ], max( px[ 1 ], px[ 2 ] ) ), xCount, iBegin, iEnd );
      rayRange( min( py[ 0 ], min( py[ 1 ], py[ 2 ] ) ), max( py[ 0 ], max( py[ 1 ], py[ 2 ] ) ), yCount, jBegin, jEnd );

      // Z of a hit by barycentric interpolation from vertex 0. The weight of a vertex is the edge function of
      // the opposite edge, divided by |area|. A flat triangle (equal Z) gets exactly its Z back.
      const float inv = 1.0F / static_cast< float >( s * area );
      const float dzB = ( pz[ 1 ] - pz[ 0 ] ) * inv;
      const float dzC = ( pz[ 2 ] - pz[ 0 ] ) * inv;

      for( long long j = jBegin; j < jEnd; ++j )
         for( long long i = iBegin; i < iEnd; ++i ) {
            const long long wab = ab( fixedPerSpacing * i, fixedPerSpacing * j );
            const long long wbc = bc( fixedPerSpacing * i, fixedPerSpacing * j );
            const long long wca = ca( fixedPerSpacing * i, fixedPerSpacing * j );
            if( ! ( ab.claims( wab ) && bc.claims( wbc ) && ca.claims( wca ) ) )
               continue;
            const float rayZ = pz[ 0 ] + static_cast< float >( wca ) * dzB + static_cast< float >( wab ) * dzC;
            const float cell = ceilf( rayZ / spacing );  // lattice point k*spacing is solid from this k on
            if( ! ( fabsf( cell ) < cellLimit ) ) {  // not finite or outside the Index range
               error[ 0 ] = triangleIndex + 1;
               return;
            }
            sink( static_cast< Index >( j * xCount + i ), static_cast< Index >( cell ) );
         }
   }
};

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

// CSR structure must be well formed and every ray must have an even number of crossings.
void
validateCrossingCsr( const RayCrossings& rays, const Index rayCount )
{
   if( rays.offsets.getSize() != rayCount + 1 || rays.offsets.getElement( 0 ) != 0
       || rays.offsets.getElement( rayCount ) != rays.crossings.getSize() )
      throw std::invalid_argument( "Ray CSR offsets must have N_x * N_y + 1 entries, start at 0 and end at the crossing count" );

   DeviceIndexArray bad( 1 );
   bad.setValue( 0 );
   auto badView = bad.getView();
   const auto offsets = rays.offsets.getConstView();
   TNL::Algorithms::parallelFor< Device >( 0, rayCount, [ = ] __cuda_callable__( const Index ray ) mutable {
      const CrossingOffset count = offsets[ ray + 1 ] - offsets[ ray ];
      if( count < 0 || count % 2 != 0 )
         badView[ 0 ] = ray + 1;
   } );
   if( bad.getElement( 0 ) != 0 )
      throw std::runtime_error( "Ray crossing count must be even; ray " + std::to_string( bad.getElement( 0 ) - 1 )
                                + " has an odd or negative count (the mesh is not closed there)" );
}

}  // namespace detail

inline RayCrossings
buildRayCrossings( const TriangleMesh& mesh, const LatticeGeometry& lattice )
{
   const Index rayCount = detail::checkedRayCount( lattice );
   const Index triangleCount = mesh.triangles.getSize();
   if( triangleCount <= 0 )
      throw std::invalid_argument( "CUDA ray construction requires a non-empty triangle mesh" );
   if( lattice.dimensions[ 0 ] > detail::maxRayCount || lattice.dimensions[ 1 ] > detail::maxRayCount )
      throw std::overflow_error( "CUDA fixed-point ray coordinates exceed checked int64 arithmetic" );
   const float spacing = static_cast< float >( lattice.spacing );
   const float scale = static_cast< float >( detail::fixedPerSpacing ) / spacing;
   if( ! std::isfinite( spacing ) || spacing <= 0.0F || ! std::isfinite( scale ) )
      throw std::invalid_argument( "CUDA ray spacing has no positive finite fixed-point scale" );

   DeviceIndexArray error( 1 );
   error.setValue( 0 );
   detail::RayCaster caster{ mesh.triangles.getConstView(),
                             FloatPoint{ static_cast< float >( lattice.origin[ 0 ] ),
                                         static_cast< float >( lattice.origin[ 1 ] ),
                                         static_cast< float >( lattice.origin[ 2 ] ) },
                             spacing, scale, lattice.dimensions[ 0 ], lattice.dimensions[ 1 ], error.getView() };
   auto throwOnError = [ & ]() {
      if( error.getElement( 0 ) != 0 )
         throw std::overflow_error( "STL triangle " + std::to_string( error.getElement( 0 ) - 1 )
                                    + " is non-finite or too large for the exact fixed-point ray test" );
   };

   // Pass 1: count the crossings of each ray. (One extra slot, so the exclusive scan leaves the total in it.)
   DeviceIndexArray hitCounts( rayCount + 1 );
   hitCounts.setValue( 0 );
   auto counts = hitCounts.getView();
   const detail::HitSink countSink{ counts };
   TNL::Algorithms::parallelFor< Device >( 0, triangleCount, [ = ] __cuda_callable__( const Index triangle ) mutable {
      caster.visit( triangle, countSink );
   } );
   throwOnError();

   // Counts -> CSR offsets.
   RayCrossings rays;
   rays.offsets.setSize( rayCount + 1 );
   auto offsets = rays.offsets.getView();
   const auto countsConst = hitCounts.getConstView();
   TNL::Algorithms::parallelFor< Device >( 0, rayCount + 1, [ = ] __cuda_callable__( const Index ray ) mutable {
      offsets[ ray ] = countsConst[ ray ];
   } );
   TNL::Algorithms::inplaceExclusiveScan( rays.offsets );
   const CrossingOffset totalHits = rays.offsets.getElement( rayCount );
   if( totalHits < 0 || totalHits > std::numeric_limits< Index >::max() )
      throw std::overflow_error( "Total CUDA ray crossing count exceeds the standalone array capacity" );
   rays.crossings.setSize( static_cast< Index >( totalHits ) );

   // Pass 2: the same traversal (so the same hits) stores the crossings.
   hitCounts.setValue( 0 );
   auto crossings = rays.crossings.getView();
   const detail::HitSink storeSink{ counts, rays.offsets.getConstView(), crossings };
   TNL::Algorithms::parallelFor< Device >( 0, triangleCount, [ = ] __cuda_callable__( const Index triangle ) mutable {
      caster.visit( triangle, storeSink );
   } );
   throwOnError();

   // Sort the crossings of every ray (insertion sort: rays have few crossings).
   const auto offsetsConst = rays.offsets.getConstView();
   TNL::Algorithms::parallelFor< Device >( 0, rayCount, [ = ] __cuda_callable__( const Index ray ) mutable {
      const CrossingOffset begin = offsetsConst[ ray ];
      const CrossingOffset end = offsetsConst[ ray + 1 ];
      for( CrossingOffset n = begin + 1; n < end; ++n ) {
         const Index key = crossings[ n ];
         CrossingOffset m = n - 1;
         for( ; m >= begin && crossings[ m ] > key; --m )
            crossings[ m + 1 ] = crossings[ m ];
         crossings[ m + 1 ] = key;
      }
   } );
   return rays;
}

// mask[cell] = 1 for non-solid lattice points, 0 for solid ones.
inline DeviceMaskArray
buildNonSolidMask( const RayCrossings& rayCrossings, const LatticeGeometry& lattice )
{
   detail::validateCrossingCsr( rayCrossings, detail::checkedRayCount( lattice ) );

   DeviceMaskArray mask( lattice.totalPointCount );
   auto maskView = mask.getView();
   const auto offsets = rayCrossings.offsets.getConstView();
   const auto crossings = rayCrossings.crossings.getConstView();
   TNL::Algorithms::parallelFor< Device >( 0, lattice.totalPointCount, [ = ] __cuda_callable__( const Index cell ) mutable {
      const CellIndices indices = lattice.cellIndices( cell );
      const Index k = indices.k;
      const Index ray = indices.planeOffset;
      // Solid iff an odd number of this ray's (sorted) crossings lie at or below layer k.
      bool solid = false;
      const CrossingOffset end = offsets[ ray + 1 ];
      for( CrossingOffset c = offsets[ ray ]; c < end && crossings[ c ] <= k; ++c )
         solid = ! solid;
      maskView[ cell ] = solid ? 0 : 1;
   } );
   return mask;
}

// mask[cell] = 1 for lattice points INSIDE the closed surface, 0 for outside.
inline DeviceMaskArray
buildInsideMask( const RayCrossings& rayCrossings, const LatticeGeometry& lattice )
{
   detail::validateCrossingCsr( rayCrossings, detail::checkedRayCount( lattice ) );

   DeviceMaskArray mask( lattice.totalPointCount );
   auto maskView = mask.getView();
   const auto offsets = rayCrossings.offsets.getConstView();
   const auto crossings = rayCrossings.crossings.getConstView();
   TNL::Algorithms::parallelFor< Device >( 0, lattice.totalPointCount, [ = ] __cuda_callable__( const Index cell ) mutable {
      const CellIndices indices = lattice.cellIndices( cell );
      const Index k = indices.k;
      const Index ray = indices.planeOffset;
      bool inside = false;
      const CrossingOffset end = offsets[ ray + 1 ];
      for( CrossingOffset c = offsets[ ray ]; c < end && crossings[ c ] <= k; ++c )
         inside = ! inside;
      maskView[ cell ] = inside ? 1 : 0;
   } );
   return mask;
}

}  // namespace TNL::StlParticleGenerator
