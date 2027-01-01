// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include "MeshComponents.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>

namespace TNL::StlParticleGenerator::detail {

void
ExactVertex::canonicalizeSignedZero()
{
   for( float& coordinate : coordinates )
      if( coordinate == 0.0F )
         coordinate = 0.0F;
}

bool
ExactVertex::operator<( const ExactVertex& other ) const
{
   return coordinates < other.coordinates;
}

bool
ExactEdge::operator==( const ExactEdge& other ) const
{
   return first == other.first && second == other.second;
}

bool
ExactEdge::operator<( const ExactEdge& other ) const
{
   if( first < other.first )
      return true;
   if( other.first < first )
      return false;
   return second < other.second;
}

ExactEdge
makeExactEdge( ExactVertex first, ExactVertex second, const Index triangleIndex )
{
   const bool followsOriginalDirection = ! ( second < first );
   if( second < first )
      std::swap( first, second );
   return { first, second, triangleIndex, followsOriginalDirection };
}

void
validateExactEdgeIncidence( std::vector< ExactEdge >& edges )
{
   std::sort( edges.begin(), edges.end() );
   std::size_t begin = 0;
   while( begin < edges.size() ) {
      const std::size_t end = begin + 1;
      if( end == edges.size() || ! ( edges[ end ] == edges[ begin ] ) )
         throw std::runtime_error( "Binary STL edge-closed triangle-soup check failed: exact undirected edge incidence "
                                   "must be two; found one for an edge" );
      if( begin + 2 != edges.size() && edges[ begin + 2 ] == edges[ begin ] )
         throw std::runtime_error( "Binary STL edge-closed triangle-soup check failed: exact undirected edge incidence "
                                   "must be two; found more than two for an edge" );
      if( edges[ begin ].followsOriginalDirection == edges[ end ].followsOriginalDirection )
         throw std::runtime_error( "Binary STL shared-edge winding must be opposite in its two incident triangles" );
      begin = end + 1;
   }
}

namespace {

struct SurfaceComponent
{
   std::vector< Index > triangles;
   std::set< ExactVertex > vertices;
   std::array< Real, 3 > volumeOrigin{};
   std::array< Real, 3 > minimum{ std::numeric_limits< Real >::infinity(),
                                  std::numeric_limits< Real >::infinity(),
                                  std::numeric_limits< Real >::infinity() };
   std::array< Real, 3 > maximum{ -std::numeric_limits< Real >::infinity(),
                                  -std::numeric_limits< Real >::infinity(),
                                  -std::numeric_limits< Real >::infinity() };
   Real signedVolume = 0.0;
   Real volumeCompensation = 0.0;
   std::optional< std::size_t > parent;
   bool discard = false;
};

bool
containsBounds( const SurfaceComponent& parent, const SurfaceComponent& child )
{
   for( Index axis = 0; axis < 3; ++axis )
      if( parent.minimum[ axis ] > child.minimum[ axis ] || parent.maximum[ axis ] < child.maximum[ axis ] )
         return false;
   return true;
}

Real
solidAngleSum( const SurfaceComponent& component,
               const std::array< Real, 3 >& query,
               const HostTriangleArray& triangles )
{
   Real sum = 0.0;
   for( const Index triangleIndex : component.triangles ) {
      std::array< std::array< Real, 3 >, 3 > shifted{};
      for( Index vertex = 0; vertex < 3; ++vertex )
         for( Index axis = 0; axis < 3; ++axis )
            shifted[ vertex ][ axis ] = triangles[ triangleIndex ].vertices[ vertex ][ axis ] - query[ axis ];

      const auto& a = shifted[ 0 ];
      const auto& b = shifted[ 1 ];
      const auto& c = shifted[ 2 ];
      const auto dot = []( const std::array< Real, 3 >& left, const std::array< Real, 3 >& right ) {
         return left[ 0 ] * right[ 0 ] + left[ 1 ] * right[ 1 ] + left[ 2 ] * right[ 2 ];
      };
      const Real aLength = std::sqrt( dot( a, a ) );
      const Real bLength = std::sqrt( dot( b, b ) );
      const Real cLength = std::sqrt( dot( c, c ) );
      if( aLength == 0.0 || bLength == 0.0 || cLength == 0.0 )
         throw std::runtime_error( "Binary STL nested surface components touch at a vertex; containment is ambiguous" );

      const Real determinant = a[ 0 ] * ( b[ 1 ] * c[ 2 ] - b[ 2 ] * c[ 1 ] )
                             - a[ 1 ] * ( b[ 0 ] * c[ 2 ] - b[ 2 ] * c[ 0 ] )
                             + a[ 2 ] * ( b[ 0 ] * c[ 1 ] - b[ 1 ] * c[ 0 ] );
      const Real denominator = aLength * bLength * cLength + dot( a, b ) * cLength + dot( b, c ) * aLength
                             + dot( c, a ) * bLength;
      if( determinant == 0.0 ) {
         const std::array< Real, 3 > ab{ b[ 0 ] - a[ 0 ], b[ 1 ] - a[ 1 ], b[ 2 ] - a[ 2 ] };
         const std::array< Real, 3 > ac{ c[ 0 ] - a[ 0 ], c[ 1 ] - a[ 1 ], c[ 2 ] - a[ 2 ] };
         const std::array< Real, 3 > normal{ ab[ 1 ] * ac[ 2 ] - ab[ 2 ] * ac[ 1 ],
                                            ab[ 2 ] * ac[ 0 ] - ab[ 0 ] * ac[ 2 ],
                                            ab[ 0 ] * ac[ 1 ] - ab[ 1 ] * ac[ 0 ] };
         const std::array< Real, 3 > magnitude{ std::abs( normal[ 0 ] ), std::abs( normal[ 1 ] ), std::abs( normal[ 2 ] ) };
         const Index droppedAxis = magnitude[ 0 ] >= magnitude[ 1 ] && magnitude[ 0 ] >= magnitude[ 2 ] ? 0
                                 : magnitude[ 1 ] >= magnitude[ 2 ] ? 1 : 2;
         const Index firstAxis = ( droppedAxis + 1 ) % 3;
         const Index secondAxis = ( droppedAxis + 2 ) % 3;
         const auto edgeArea = [ & ]( const std::array< Real, 3 >& p, const std::array< Real, 3 >& q ) {
            return q[ firstAxis ] * p[ secondAxis ] - q[ secondAxis ] * p[ firstAxis ];
         };
         const Real abArea = edgeArea( a, b );
         const Real bcArea = edgeArea( b, c );
         const Real caArea = edgeArea( c, a );
         const bool hasNegative = abArea < 0.0 || bcArea < 0.0 || caArea < 0.0;
         const bool hasPositive = abArea > 0.0 || bcArea > 0.0 || caArea > 0.0;
         // Coplanar query + consistent projected edge signs proves that the query is on this triangle.
         if( ! ( hasNegative && hasPositive ) )
            throw std::runtime_error( "Binary STL nested surface components touch; containment is ambiguous" );
      }
      // Van Oosterom--Stracke: the oriented solid angle of this triangle as seen from the query point.
      sum += 2.0 * std::atan2( determinant, denominator );
   }
   return sum;
}

bool
containsComponent( const SurfaceComponent& parent,
                   const SurfaceComponent& child,
                   const HostTriangleArray& triangles )
{
   for( const ExactVertex& vertex : child.vertices ) {
      const std::array< Real, 3 > query{ vertex.coordinates[ 0 ], vertex.coordinates[ 1 ], vertex.coordinates[ 2 ] };
      if( std::abs( solidAngleSum( parent, query, triangles ) ) <= 2.0 * std::numbers::pi )
         return false;
   }
   return true;
}

}  // namespace

HostTriangleArray
selectOuterTriangles( const HostTriangleArray& triangles, const std::vector< ExactEdge >& edges )
{
   const Index triangleCount = triangles.getSize();
   if( edges.size() % 2 != 0 )
      throw std::invalid_argument( "Surface component construction requires complete adjacent edge pairs" );
   for( std::size_t edge = 0; edge < edges.size(); edge += 2 )
      if( ! ( edges[ edge ] == edges[ edge + 1 ] ) )
         throw std::invalid_argument( "Surface component construction requires identical endpoints in each adjacent edge pair" );

   std::vector< Index > roots( triangleCount );
   for( Index index = 0; index < triangleCount; ++index )
      roots[ index ] = index;
   const auto findRoot = [ &roots ]( Index index ) {
      while( roots[ index ] != index ) {
         roots[ index ] = roots[ roots[ index ] ];
         index = roots[ index ];
      }
      return index;
   };
   for( std::size_t edge = 0; edge < edges.size(); edge += 2 ) {
      const Index firstRoot = findRoot( edges[ edge ].triangleIndex );
      const Index secondRoot = findRoot( edges[ edge + 1 ].triangleIndex );
      if( firstRoot != secondRoot )
         roots[ firstRoot ] = secondRoot;
   }

   std::map< Index, std::size_t > componentSlots;
   std::vector< SurfaceComponent > components;
   std::vector< std::size_t > triangleComponents( triangleCount );
   for( Index triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex ) {
      const Index root = findRoot( triangleIndex );
      const auto [ entry, inserted ] = componentSlots.emplace( root, components.size() );
      if( inserted )
         components.emplace_back();
      const std::size_t slot = entry->second;
      triangleComponents[ triangleIndex ] = slot;
      SurfaceComponent& component = components[ slot ];
      if( component.triangles.empty() )
         for( Index axis = 0; axis < 3; ++axis )
            component.volumeOrigin[ axis ] = triangles[ triangleIndex ].vertices[ 0 ][ axis ];
      component.triangles.push_back( triangleIndex );

      std::array< std::array< Real, 3 >, 3 > shifted{};
      for( Index vertex = 0; vertex < 3; ++vertex ) {
         const FloatPoint& point = triangles[ triangleIndex ].vertices[ vertex ];
         ExactVertex exactVertex;
         for( Index axis = 0; axis < 3; ++axis ) {
            exactVertex.coordinates[ axis ] = point[ axis ];
            shifted[ vertex ][ axis ] = point[ axis ] - component.volumeOrigin[ axis ];
            component.minimum[ axis ] = std::min( component.minimum[ axis ], static_cast< Real >( point[ axis ] ) );
            component.maximum[ axis ] = std::max( component.maximum[ axis ], static_cast< Real >( point[ axis ] ) );
         }
         exactVertex.canonicalizeSignedZero();
         component.vertices.insert( exactVertex );
      }
      const auto& u = shifted[ 0 ];
      const auto& v = shifted[ 1 ];
      const auto& w = shifted[ 2 ];
      const Real contribution = ( u[ 0 ] * ( v[ 1 ] * w[ 2 ] - v[ 2 ] * w[ 1 ] )
                                - u[ 1 ] * ( v[ 0 ] * w[ 2 ] - v[ 2 ] * w[ 0 ] )
                                + u[ 2 ] * ( v[ 0 ] * w[ 1 ] - v[ 1 ] * w[ 0 ] ) ) / 6.0;
      const Real nextVolume = component.signedVolume + contribution;
      if( std::abs( component.signedVolume ) >= std::abs( contribution ) )
         component.volumeCompensation += ( component.signedVolume - nextVolume ) + contribution;
      else
         component.volumeCompensation += ( contribution - nextVolume ) + component.signedVolume;
      component.signedVolume = nextVolume;
   }

   for( SurfaceComponent& component : components )
      component.signedVolume += component.volumeCompensation;
   for( const SurfaceComponent& component : components )
      if( component.signedVolume == 0.0 )
         throw std::runtime_error( "Binary STL contains a component with zero signed volume; its orientation is undefined" );

   std::vector< std::size_t > volumeOrder( components.size() );
   for( std::size_t index = 0; index < components.size(); ++index )
      volumeOrder[ index ] = index;
   std::sort( volumeOrder.begin(), volumeOrder.end(), [ &components ]( const std::size_t left, const std::size_t right ) {
      const Real leftVolume = std::abs( components[ left ].signedVolume );
      const Real rightVolume = std::abs( components[ right ].signedVolume );
      return leftVolume != rightVolume ? leftVolume < rightVolume : left < right;
   } );
   for( const std::size_t child : volumeOrder ) {
      const Real childVolume = std::abs( components[ child ].signedVolume );
      for( const std::size_t parent : volumeOrder ) {
         if( parent == child || std::abs( components[ parent ].signedVolume ) <= childVolume
             || ! containsBounds( components[ parent ], components[ child ] ) )
            continue;
         if( containsComponent( components[ parent ], components[ child ], triangles ) ) {
            components[ child ].parent = parent;
            break;
         }
      }
   }

   for( std::size_t index = 0; index < components.size(); ++index ) {
      std::size_t outermost = index;
      std::size_t remainingSteps = components.size();
      while( components[ outermost ].parent ) {
         if( remainingSteps == 0 )
            throw std::runtime_error( "Binary STL component containment contains a parent cycle" );
         outermost = *components[ outermost ].parent;
         --remainingSteps;
      }
      components[ index ].discard = ( components[ index ].signedVolume > 0.0 )
                                  != ( components[ outermost ].signedVolume > 0.0 );
   }

   Index retainedCount = 0;
   for( Index triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex )
      if( ! components[ triangleComponents[ triangleIndex ] ].discard )
         ++retainedCount;
   HostTriangleArray retained( retainedCount );
   Index output = 0;
   for( Index triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex )
      if( ! components[ triangleComponents[ triangleIndex ] ].discard )
         retained[ output++ ] = triangles[ triangleIndex ];
   return retained;
}

}  // namespace TNL::StlParticleGenerator::detail
