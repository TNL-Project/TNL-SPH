// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include "RegionFilter.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include <TNL/Devices/Host.h>

namespace TNL::StlParticleGenerator {

inline Dimensions
snappedSeedIndex( const LatticeGeometry& lattice, const Point& seed )
{
   Dimensions result{ 0, 0, 0 };
   for( Index axis = 0; axis < 3; ++axis ) {
      if( ! std::isfinite( seed[ axis ] ) )
         throw std::invalid_argument( "Seed coordinates must be finite" );
      if( seed[ axis ] < lattice.bounds.minimum[ axis ] || seed[ axis ] > lattice.bounds.maximum[ axis ] )
         throw std::invalid_argument( "Seed must lie inside the inclusive requested bounds on every axis" );

      const Real nearest = std::floor( ( seed[ axis ] - lattice.origin[ axis ] ) / lattice.spacing + 0.5 );
      if( ! std::isfinite( nearest ) )
         throw std::invalid_argument( "Seed nearest-center calculation is not finite" );
      if( nearest <= 0.0 )
         result[ axis ] = 0;
      else if( nearest >= lattice.dimensions[ axis ] - 1 )
         result[ axis ] = lattice.dimensions[ axis ] - 1;
      else
         // nearest is floor(value + 0.5), so exact half-cell ties move toward +index.
         result[ axis ] = static_cast< Index >( nearest );
   }
   return result;
}

inline DeviceMaskArray
filterNonSolidRegion( DeviceMaskArray nonSolidMask,
                      const LatticeGeometry& lattice,
                      const std::optional< Point >& seed )
{
   if( nonSolidMask.getSize() != lattice.totalPointCount )
      throw std::invalid_argument( "Non-solid mask size must equal the lattice point count" );
   if( ! seed )
      return nonSolidMask;

   const Dimensions seedIndex = snappedSeedIndex( lattice, *seed );
   const Index xCount = lattice.dimensions[ 0 ];
   const Index yCount = lattice.dimensions[ 1 ];
   const Index planeSize = xCount * yCount;
   const Index start = lattice.linearIndex( seedIndex[ 0 ], seedIndex[ 1 ], seedIndex[ 2 ] );

   using HostMaskArray = TNL::Containers::Array< std::uint8_t, TNL::Devices::Host, Index >;
   HostMaskArray hostMask;
   hostMask = nonSolidMask;
   std::vector< std::uint8_t > state( hostMask.getSize() );
   for( Index index = 0; index < lattice.totalPointCount; ++index ) {
      if( hostMask[ index ] > 1 )
         throw std::invalid_argument( "Non-solid mask values must be exactly 0 (solid) or 1 (non-solid)" );
      state[ index ] = hostMask[ index ];
   }
   if( state[ start ] != 1 )
      throw std::invalid_argument( "Seed snapped seed center is solid at linear lattice index " + std::to_string( start ) );

   std::vector< Index > queue;
   queue.reserve( lattice.totalPointCount );
   queue.push_back( start );
   state[ start ] = 2;
   for( std::size_t front = 0; front < queue.size(); ++front ) {
      const Index linear = queue[ front ];
      const Index k = linear / planeSize;
      const Index withinPlane = linear - k * planeSize;
      const Index j = withinPlane / xCount;
      const Index i = withinPlane - j * xCount;
      const auto visit = [ & ]( const Index neighbor ) {
         if( state[ neighbor ] == 1 ) {
            state[ neighbor ] = 2;
            queue.push_back( neighbor );
         }
      };
      if( i > 0 )
         visit( linear - 1 );
      if( i + 1 < xCount )
         visit( linear + 1 );
      if( j > 0 )
         visit( linear - xCount );
      if( j + 1 < yCount )
         visit( linear + xCount );
      if( k > 0 )
         visit( linear - planeSize );
      if( k + 1 < lattice.dimensions[ 2 ] )
         visit( linear + planeSize );
   }

   std::vector< std::uint8_t > filtered( lattice.totalPointCount, 0 );
   for( Index index = 0; index < lattice.totalPointCount; ++index )
      if( state[ index ] == 2 )
         filtered[ index ] = 1;
   return { filtered };
}

}  // namespace TNL::StlParticleGenerator
