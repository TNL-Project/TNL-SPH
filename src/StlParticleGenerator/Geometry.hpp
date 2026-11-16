// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include "Geometry.h"

#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

namespace TNL::StlParticleGenerator {

__cuda_callable__
inline Real
LatticeGeometry::center( Index axis, Index centerIndex ) const
{
   return origin[ axis ] + centerIndex * spacing;
}

__cuda_callable__
inline Index
LatticeGeometry::linearIndex( Index i, Index j, Index k ) const
{
   return i + dimensions[ 0 ] * ( j + dimensions[ 1 ] * k );
}

__cuda_callable__
inline CellIndices
LatticeGeometry::cellIndices( Index linear ) const
{
   const Index planeSize = dimensions[ 0 ] * dimensions[ 1 ];
   const Index k = linear / planeSize;
   const Index planeOffset = linear - k * planeSize;
   const Index j = planeOffset / dimensions[ 0 ];
   const Index i = planeOffset - j * dimensions[ 0 ];
   return { i, j, k, planeOffset };
}

namespace detail {

inline float
requireUsableFloatCenter( Real value, Index axis, Index centerIndex )
{
   constexpr Real floatLimit = std::numeric_limits< float >::max();
   if( ! std::isfinite( value ) || value < -floatLimit || value > floatLimit )
      throw std::invalid_argument( "Invalid lattice: center " + std::to_string( centerIndex ) + " on axis "
                                   + std::to_string( axis ) + " does not have a finite float representation" );
   const float converted = static_cast< float >( value );
   if( ! std::isfinite( converted ) )
      throw std::invalid_argument( "Invalid lattice: float center conversion failed on axis " + std::to_string( axis ) );
   if( converted == std::numeric_limits< float >::max() )
      throw std::invalid_argument( "Invalid lattice: center " + std::to_string( centerIndex ) + " on axis "
                                   + std::to_string( axis ) + " converts to FLT_MAX, which is reserved for removed particles" );
   return converted;
}

inline void
requireCenterInsideTNLGrid( Real center, Real origin, Real spacing, Index dimension, Index axis, Index centerIndex )
{
   const float floatCenter = requireUsableFloatCenter( center, axis, centerIndex );
   const float floatOrigin = static_cast< float >( origin );
   const float floatSpacing = static_cast< float >( spacing );
   const float globalCellFloat = std::floor( ( floatCenter - floatOrigin ) / floatSpacing );
   const Real globalCellRange = static_cast< Real >( globalCellFloat );
   if( ! std::isfinite( globalCellFloat ) || globalCellRange < 0.0
       || globalCellRange > static_cast< Real >( std::numeric_limits< Index >::max() ) )
      throw std::invalid_argument( "Invalid lattice: center " + std::to_string( centerIndex ) + " on axis "
                                   + std::to_string( axis ) + " has no finite TNL cell index after float conversion" );

   // createCartesianParticles uses TNL's defaults: global origin and overlap are zero.
   constexpr Index overlapWidth = 0;
   const Index globalOriginWithOverlap = -overlapWidth;
   const Index cellCoordinate = static_cast< Index >( globalCellFloat ) - globalOriginWithOverlap;
   const Index dimensionWithOverlap = dimension + 2 * overlapWidth;
   if( cellCoordinate < 0 || cellCoordinate >= dimensionWithOverlap )
      throw std::invalid_argument( "Invalid lattice: center " + std::to_string( centerIndex ) + " on axis "
                                   + std::to_string( axis ) + " maps to TNL cell " + std::to_string( cellCoordinate )
                                   + " outside configured dimension " + std::to_string( dimensionWithOverlap ) );
}

}  // namespace detail

inline LatticeGeometry
makeLatticeGeometry( const Bounds3& bounds, Real spacing )
{
   if( ! std::isfinite( spacing ) || spacing <= 0.0 )
      throw std::invalid_argument( "Invalid lattice: --spacing must be positive and finite" );
   if( spacing > std::numeric_limits< float >::max() )
      throw std::invalid_argument( "Invalid lattice: --spacing does not have a finite float representation" );
   const float floatSpacing = static_cast< float >( spacing );
   if( ! std::isfinite( floatSpacing ) || floatSpacing <= 0.0F )
      throw std::invalid_argument( "Invalid lattice: --spacing must have a positive, nonzero float representation" );

   LatticeGeometry lattice;
   lattice.bounds = bounds;
   lattice.spacing = spacing;
   std::int64_t totalPointCount = 1;
   constexpr std::int64_t indexLimit = std::numeric_limits< Index >::max();

   for( Index axis = 0; axis < 3; ++axis ) {
      const Real minimum = bounds.minimum[ axis ];
      const Real maximum = bounds.maximum[ axis ];
      if( ! std::isfinite( minimum ) || ! std::isfinite( maximum ) || minimum >= maximum )
         throw std::invalid_argument( "Invalid lattice: --min and --max must be finite and strictly ordered on axis "
                                      + std::to_string( axis ) );

      const Real extent = maximum - minimum;
      if( ! std::isfinite( extent ) )
         throw std::invalid_argument( "Invalid lattice: --min and --max extent is not finite on axis "
                                      + std::to_string( axis ) );
      const Real centerCount = std::floor( extent / spacing );
      if( ! std::isfinite( centerCount ) || centerCount > static_cast< Real >( indexLimit ) )
         throw std::overflow_error( "Invalid lattice: dimension exceeds int capacity on axis " + std::to_string( axis ) );
      if( centerCount < 1.0 )
         throw std::invalid_argument( "Invalid lattice: extent on axis " + std::to_string( axis )
                                      + " is insufficient for one center with --spacing" );

      const Index count = static_cast< Index >( centerCount );
      if( totalPointCount > indexLimit / count )
         throw std::overflow_error( "Invalid lattice: total point count exceeds INT_MAX" );
      totalPointCount *= count;
      lattice.dimensions[ axis ] = count;

      const Real lastCoveredCount = centerCount * spacing;
      const Real offset = ( extent - lastCoveredCount + spacing ) / 2.0;
      lattice.origin[ axis ] = minimum + offset;
      for( Index centerIndex = 0; centerIndex < count; ++centerIndex )
         detail::requireCenterInsideTNLGrid( lattice.center( axis, centerIndex ), lattice.origin[ axis ], spacing,
                                             count, axis, centerIndex );
   }

   lattice.totalPointCount = static_cast< Index >( totalPointCount );
   return lattice;
}

}  // namespace TNL::StlParticleGenerator
