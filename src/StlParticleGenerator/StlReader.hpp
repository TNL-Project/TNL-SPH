// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include "StlReader.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <TNL/Devices/Host.h>

namespace TNL::StlParticleGenerator {
namespace detail {

struct ExactVertex
{
   std::array< float, 3 > coordinates{};

   void
   canonicalizeSignedZero()
   {
      for( float& coordinate : coordinates )
         if( coordinate == 0.0F )
            coordinate = 0.0F;
   }

   bool
   operator==( const ExactVertex& ) const = default;

   bool
   operator<( const ExactVertex& other ) const
   {
      return coordinates < other.coordinates;
   }
};

struct ExactEdge
{
   ExactVertex first;
   ExactVertex second;

   bool
   operator==( const ExactEdge& ) const = default;

   bool
   operator<( const ExactEdge& other ) const
   {
      if( first < other.first )
         return true;
      if( other.first < first )
         return false;
      return second < other.second;
   }
};

ExactEdge
makeExactEdge( ExactVertex first, ExactVertex second )
{
   if( second < first )
      std::swap( first, second );
   return { first, second };
}

float
readLittleEndianFloat( const std::array< char, 50 >& record, const std::size_t offset )
{
   const auto byte = [ & ]( const std::size_t index ) {
      return static_cast< std::uint32_t >( static_cast< unsigned char >( record[ offset + index ] ) );
   };
   const std::uint32_t bits = byte( 0 ) | ( byte( 1 ) << 8 ) | ( byte( 2 ) << 16 ) | ( byte( 3 ) << 24 );
   float value = 0.0F;
   std::memcpy( &value, &bits, sizeof value );
   return value;
}

void
validateTriangle( const std::array< ExactVertex, 3 >& vertices, const Index triangleIndex )
{
   for( const ExactVertex& vertex : vertices )
      for( const float coordinate : vertex.coordinates )
         if( ! std::isfinite( coordinate ) )
            throw std::invalid_argument( "Binary STL contains non-finite vertex data at triangle "
                                         + std::to_string( triangleIndex ) );

   if( vertices[ 0 ] == vertices[ 1 ] || vertices[ 1 ] == vertices[ 2 ] || vertices[ 2 ] == vertices[ 0 ] )
      throw std::invalid_argument( "Binary STL contains a repeated vertex at triangle " + std::to_string( triangleIndex ) );

   const auto& a = vertices[ 0 ].coordinates;
   const auto& b = vertices[ 1 ].coordinates;
   const auto& c = vertices[ 2 ].coordinates;
   std::array< double, 3 > ab{};
   std::array< double, 3 > ac{};
   for( std::size_t axis = 0; axis < 3; ++axis ) {
      ab[ axis ] = static_cast< double >( b[ axis ] ) - a[ axis ];
      ac[ axis ] = static_cast< double >( c[ axis ] ) - a[ axis ];
   }
   const double crossX = ab[ 1 ] * ac[ 2 ] - ab[ 2 ] * ac[ 1 ];
   const double crossY = ab[ 2 ] * ac[ 0 ] - ab[ 0 ] * ac[ 2 ];
   const double crossZ = ab[ 0 ] * ac[ 1 ] - ab[ 1 ] * ac[ 0 ];
   if( crossX == 0.0 && crossY == 0.0 && crossZ == 0.0 )
      throw std::invalid_argument( "Binary STL contains a collinear or zero-area triangle at index "
                                   + std::to_string( triangleIndex ) );
}

void
validateExactEdgeIncidence( std::vector< ExactEdge >& edges )
{
   std::sort( edges.begin(), edges.end() );
   std::size_t begin = 0;
   while( begin < edges.size() ) {
      std::size_t end = begin + 1;
      while( end < edges.size() && edges[ end ] == edges[ begin ] )
         ++end;
      const std::size_t incidence = end - begin;
      if( incidence != 2 )
         throw std::runtime_error( "Binary STL edge-closed triangle-soup check failed: exact undirected edge incidence "
                                   "must be two (full manifold orientation is not validated); found "
                                   + std::to_string( incidence ) + " for an edge" );
      begin = end;
   }
}

}  // namespace detail

inline TriangleMesh
readBinaryStl( const std::string& path )
{
   if( path.empty() )
      throw std::invalid_argument( "Binary STL path is empty" );

   std::error_code filesystemError;
   const std::uintmax_t fileSize = std::filesystem::file_size( path, filesystemError );
   if( filesystemError )
      throw std::runtime_error( "Failed to open or size binary STL '" + path + "': " + filesystemError.message() );
   if( fileSize < 84 )
      throw std::runtime_error( "Binary STL length is shorter than the 84-byte header and triangle count" );

   std::ifstream file( path, std::ios::binary );
   if( ! file.is_open() )
      throw std::runtime_error( "Failed to open binary STL '" + path + "'" );

   std::array< char, 80 > header{};
   std::array< char, 4 > countBytes{};
   file.read( header.data(), static_cast< std::streamsize >( header.size() ) );
   file.read( countBytes.data(), static_cast< std::streamsize >( countBytes.size() ) );
   if( ! file )
      throw std::runtime_error( "Binary STL length prevented reading its complete prefix" );

   const auto countByte = [ & ]( const std::size_t index ) {
      return static_cast< std::uint32_t >( static_cast< unsigned char >( countBytes[ index ] ) );
   };
   const std::uint32_t triangleCount = countByte( 0 ) | ( countByte( 1 ) << 8 ) | ( countByte( 2 ) << 16 )
                                     | ( countByte( 3 ) << 24 );
   if( triangleCount == 0 )
      throw std::invalid_argument( "Binary STL is empty: its triangle count is zero" );

   const std::uint64_t expectedSize = 84ULL + 50ULL * triangleCount;
   if( expectedSize != fileSize )
      throw std::runtime_error( "Binary STL length does not match 84 + 50 * triangle count; expected "
                                + std::to_string( expectedSize ) + " bytes, got " + std::to_string( fileSize ) );

   const std::uint64_t coordinateCount = 3ULL * triangleCount;
   if( coordinateCount > static_cast< std::uint64_t >( std::numeric_limits< Index >::max() )
       || triangleCount > static_cast< std::uint32_t >( std::numeric_limits< Index >::max() ) )
      throw std::overflow_error( "Binary STL coordinate count exceeds the standalone Index capacity" );

   using HostTriangleArray = TNL::Containers::Array< MeshTriangle, TNL::Devices::Host, Index >;
   HostTriangleArray hostTriangles( static_cast< Index >( triangleCount ) );
   std::vector< detail::ExactEdge > edges;
   edges.reserve( coordinateCount );

   for( std::uint32_t triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex ) {
      std::array< char, 50 > record{};
      file.read( record.data(), static_cast< std::streamsize >( record.size() ) );
      if( ! file )
         throw std::runtime_error( "Binary STL length changed or record read failed at triangle "
                                   + std::to_string( triangleIndex ) );

      MeshTriangle& triangle = hostTriangles[ static_cast< Index >( triangleIndex ) ];
      for( std::size_t axis = 0; axis < 3; ++axis )
         triangle.storedNormal[ axis ] = detail::readLittleEndianFloat( record, 4 * axis );

      std::array< detail::ExactVertex, 3 > vertices;
      for( std::size_t vertexIndex = 0; vertexIndex < 3; ++vertexIndex ) {
         for( std::size_t axis = 0; axis < 3; ++axis ) {
            const std::size_t offset = 12 + 12 * vertexIndex + 4 * axis;
            const float coordinate = detail::readLittleEndianFloat( record, offset );
            triangle.vertices[ vertexIndex ][ axis ] = coordinate;
            vertices[ vertexIndex ].coordinates[ axis ] = coordinate;
         }
         vertices[ vertexIndex ].canonicalizeSignedZero();
      }

      detail::validateTriangle( vertices, static_cast< Index >( triangleIndex ) );
      edges.push_back( detail::makeExactEdge( vertices[ 0 ], vertices[ 1 ] ) );
      edges.push_back( detail::makeExactEdge( vertices[ 1 ], vertices[ 2 ] ) );
      edges.push_back( detail::makeExactEdge( vertices[ 2 ], vertices[ 0 ] ) );
   }

   detail::validateExactEdgeIncidence( edges );
   TriangleMesh mesh;
   mesh.triangles = hostTriangles;
   return mesh;
}

}  // namespace TNL::StlParticleGenerator
