// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <unistd.h>

#include "../Geometry.h"
#include "../RayVoxelizer.h"
#include "../RegionFilter.h"
#include "../StlReader.h"

using namespace TNL::StlParticleGenerator;

template< typename Value >
using HostArray = TNL::Containers::Array< Value, TNL::Devices::Host, Index >;

using HostOffsetArray = HostArray< CrossingOffset >;

class TestFailure : public std::runtime_error
{
public:
   using std::runtime_error::runtime_error;
};

void
require( bool condition, const std::string& message )
{
   if( ! condition )
      throw TestFailure( message );
}

void
requireEqual( Real actual, Real expected, const std::string& message )
{
   require( actual == expected, message + ": expected " + std::to_string( expected ) + ", got " + std::to_string( actual ) );
}

template< typename Callable >
void
expectRejected( const std::string& name, Callable makeInvalidLattice )
{
   bool rejected = false;
   try {
      (void) makeInvalidLattice();
   }
   catch( const std::invalid_argument& error ) {
      require( std::string( error.what() ).size() > 0, name + ": empty invalid-argument diagnostic" );
      rejected = true;
   }
   catch( const std::overflow_error& error ) {
      require( std::string( error.what() ).size() > 0, name + ": empty overflow diagnostic" );
      rejected = true;
   }
   require( rejected, name + ": invalid lattice was accepted" );
   std::cout << "PASS reject: " << name << '\n';
}

void
testNonDivisibleCartesianLattice()
{
   // Given a non-integral extent/spacing ratio in every axis.
   const LatticeGeometry lattice = makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 3.25, 2.5, 1.75 } }, 1.0 );
   // When the centered lattice is constructed, the approved N=floor(L/h) rule is used.
   require( lattice.dimensions[ 0 ] == 3 && lattice.dimensions[ 1 ] == 2 && lattice.dimensions[ 2 ] == 1,
            "non-divisible dimensions must be 3 x 2 x 1" );
   require( lattice.totalPointCount == 6, "non-divisible lattice must contain six centers" );
   const std::array< Real, 3 > xs{ 0.625, 1.625, 2.625 };
   const std::array< Real, 2 > ys{ 0.75, 1.75 };
   const std::array< Real, 1 > zs{ 0.875 };
   for( std::size_t k = 0; k < zs.size(); ++k )
      for( std::size_t j = 0; j < ys.size(); ++j )
         for( std::size_t i = 0; i < xs.size(); ++i ) {
            requireEqual( lattice.center( 0, i ), xs[ i ], "Cartesian x center" );
            requireEqual( lattice.center( 1, j ), ys[ j ], "Cartesian y center" );
            requireEqual( lattice.center( 2, k ), zs[ k ], "Cartesian z center" );
            require( lattice.linearIndex( i, j, k ) == static_cast< Index >( i + 3 * ( j + 2 * k ) ),
                     "linear center index must use x-fastest ordering" );
         }
}

void
testCellIndices()
{
   const LatticeGeometry lattice = makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 2.0, 3.0, 4.0 } }, 1.0 );
   require( lattice.dimensions[ 0 ] == 2 && lattice.dimensions[ 1 ] == 3 && lattice.dimensions[ 2 ] == 4
               && lattice.totalPointCount == 24,
            "cell-index fixture must contain 2 x 3 x 4 = 24 centers" );
   struct ExpectedCell
   {
      Index linear;
      Index i;
      Index j;
      Index k;
      Index planeOffset;
   };
   const std::array< ExpectedCell, 10 > expected{ {
      { 0, 0, 0, 0, 0 },
      { 1, 1, 0, 0, 1 },
      { 2, 0, 1, 0, 2 },
      { 5, 1, 2, 0, 5 },
      { 6, 0, 0, 1, 0 },
      { 7, 1, 0, 1, 1 },
      { 11, 1, 2, 1, 5 },
      { 12, 0, 0, 2, 0 },
      { 17, 1, 2, 2, 5 },
      { 23, 1, 2, 3, 5 },
   } };
   Index nonzeroK = 0;
   for( const ExpectedCell& expectedCell : expected ) {
      const auto actual = lattice.cellIndices( expectedCell.linear );
      require( actual.i == expectedCell.i && actual.j == expectedCell.j && actual.k == expectedCell.k
                  && actual.planeOffset == expectedCell.planeOffset,
               "cellIndices tuple mismatch at linear " + std::to_string( expectedCell.linear ) );
      require( lattice.linearIndex( actual.i, actual.j, actual.k ) == expectedCell.linear,
               "cellIndices must round-trip through x-fastest linearIndex at linear "
                  + std::to_string( expectedCell.linear ) );
      nonzeroK += actual.k != 0 ? 1 : 0;
   }
   require( nonzeroK == 6, "cell-index fixture must include six explicit nonzero-k tuples" );
   std::cout << "PASS cellIndices explicit mapping/round-trip: cases=10 nonzero-k=6 dims=2x3x4 total=24"
             << " linear7=(1,0,1,1) linear23=(1,2,3,5)\n";
}

void
testNegativeBoundsAndSingleCenter()
{
   const LatticeGeometry negative = makeLatticeGeometry( { { -5.0, -4.0, -3.0 }, { -3.25, -1.5, -1.75 } }, 1.0 );
   require( negative.dimensions[ 0 ] == 1 && negative.dimensions[ 1 ] == 2 && negative.dimensions[ 2 ] == 1,
            "negative-origin dimensions" );
   requireEqual( negative.origin[ 0 ], -4.125, "negative-origin x" );
   requireEqual( negative.origin[ 1 ], -3.25, "negative-origin y" );
   requireEqual( negative.origin[ 2 ], -2.375, "negative-origin z" );
   requireEqual( negative.center( 1, 1 ), -2.25, "second negative-origin y center" );

   const LatticeGeometry single = makeLatticeGeometry( { { 4.0, -3.0, 8.0 }, { 6.0, -1.0, 10.0 } }, 2.0 );
   require( single.dimensions[ 0 ] == 1 && single.dimensions[ 1 ] == 1 && single.dimensions[ 2 ] == 1,
            "L == h must produce N=1 on every axis" );
   require( single.totalPointCount == 1, "single-center total" );
   requireEqual( single.origin[ 0 ], 5.0, "single x center" );
   requireEqual( single.origin[ 1 ], -2.0, "single y center" );
   requireEqual( single.origin[ 2 ], 9.0, "single z center" );
}

void
testInvalidValues()
{
   const Bounds3 valid{ { 0.0, 0.0, 0.0 }, { 2.0, 2.0, 2.0 } };
   const Real nan = std::numeric_limits< Real >::quiet_NaN();
   const Real infinity = std::numeric_limits< Real >::infinity();
   for( const Real spacing : std::array< Real, 6 >{ 0.0, -1.0, nan, infinity, -infinity,
                                                   std::numeric_limits< Real >::denorm_min() } )
      expectRejected( "spacing " + std::to_string( spacing ), [ & ] { return makeLatticeGeometry( valid, spacing ); } );
   expectRejected( "NaN minimum", [ & ] { return makeLatticeGeometry( { { nan, 0.0, 0.0 }, { 2.0, 2.0, 2.0 } }, 1.0 ); } );
   expectRejected( "infinite maximum", [ & ] { return makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 2.0, infinity, 2.0 } }, 1.0 ); } );
   expectRejected( "equal bounds", [ & ] { return makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 2.0, 0.0, 2.0 } }, 1.0 ); } );
   expectRejected( "reversed bounds", [ & ] { return makeLatticeGeometry( { { 0.0, 3.0, 0.0 }, { 2.0, 2.0, 2.0 } }, 1.0 ); } );
   expectRejected( "extent overflow", [ & ] {
      const Real maximum = std::numeric_limits< Real >::max();
      return makeLatticeGeometry( { { -maximum, 0.0, 0.0 }, { maximum, 2.0, 2.0 } }, 1.0 );
   } );
   expectRejected( "float center overflow", [ & ] {
      return makeLatticeGeometry( { { 1.0e39, 0.0, 0.0 }, { 2.0e39, 2.0, 2.0 } }, 1.0e39 );
   } );
   expectRejected( "float spacing overflow", [ & ] {
      return makeLatticeGeometry( { { -3.0e38, -3.0e38, -3.0e38 }, { 1.0e38, 1.0e38, 1.0e38 } }, 3.5e38 );
   } );
   for( Index axis = 0; axis < 3; ++axis )
      expectRejected( "insufficient extent axis " + std::to_string( axis ), [ & ] {
         Bounds3 bounds{ { 0.0, 0.0, 0.0 }, { 2.0, 2.0, 2.0 } };
         bounds.maximum[ axis ] = 0.5;
         return makeLatticeGeometry( bounds, 1.0 );
      } );
}

void
testOverflow()
{
   expectRejected( "dimension exceeds int", [] {
      return makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 2.14748365e9, 2.0, 2.0 } }, 1.0 );
   } );
   expectRejected( "total count exceeds int", [] {
      return makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 50000.0, 50000.0, 2.0 } }, 1.0 );
   } );
}

void
testFloatCellListPreflight()
{
   const Bounds3 roundingBounds{ { 100000006.0, 100000006.0, 100000006.0 },
                                 { 100000014.0, 100000014.0, 100000014.0 } };
   const float roundedSecondCenter = static_cast< float >( 100000012.0 );
   const float tnlOrigin = static_cast< float >( 100000008.0 );
   require( roundedSecondCenter == 100000016.0F && tnlOrigin == 100000008.0F,
            "counterexample requires the reviewed float rounding" );
   require( std::floor( ( roundedSecondCenter - tnlOrigin ) / 4.0F ) == 2.0F,
            "counterexample must map the second center to cell 2 outside dimension 2" );

   const float floatMaximum = std::numeric_limits< float >::max();
   const Real maximum = static_cast< Real >( floatMaximum );
   const Bounds3 sentinelBounds{ { maximum / 2.0, 0.0, 0.0 }, { 3.0 * maximum / 2.0, maximum, maximum } };
   std::vector< std::string > accepted;
   auto requireRejectedBeforeAllocation = [ & ]( const std::string& name, const Bounds3& bounds, Real testSpacing,
                                                 const std::string& diagnosticPart ) {
      try {
         (void) makeLatticeGeometry( bounds, testSpacing );
         accepted.push_back( name );
      }
      catch( const std::invalid_argument& error ) {
         const std::string diagnostic = error.what();
         require( diagnostic.find( diagnosticPart ) != std::string::npos,
                  name + ": unclear rejection diagnostic '" + diagnostic + "'" );
      }
   };
   requireRejectedBeforeAllocation( "float-rounded center outside TNL cell grid", roundingBounds, 4.0, "TNL cell 2" );
   requireRejectedBeforeAllocation( "center equal to the FLT_MAX removal sentinel", sentinelBounds, maximum, "FLT_MAX" );
   std::string acceptedNames;
   for( const std::string& name : accepted )
      acceptedNames += ( acceptedNames.empty() ? "" : "; " ) + name;
   require( accepted.empty(), "hostile lattices accepted before TNL allocation: " + acceptedNames );
   std::cout << "PASS float-center TNL cell and FLT_MAX sentinel preflight\n";
}

struct Vertex
{
   float x = 0.0F;
   float y = 0.0F;
   float z = 0.0F;
};

using Triangle = std::array< Vertex, 3 >;

void
appendCube( std::vector< Triangle >& triangles, const Vertex& minimum, const Vertex& maximum )
{
   const std::array< Vertex, 8 > vertices{
      Vertex{ minimum.x, minimum.y, minimum.z }, Vertex{ maximum.x, minimum.y, minimum.z },
      Vertex{ maximum.x, maximum.y, minimum.z }, Vertex{ minimum.x, maximum.y, minimum.z },
      Vertex{ minimum.x, minimum.y, maximum.z }, Vertex{ maximum.x, minimum.y, maximum.z },
      Vertex{ maximum.x, maximum.y, maximum.z }, Vertex{ minimum.x, maximum.y, maximum.z }
   };
   const std::array< std::array< Index, 3 >, 12 > faces{
      std::array< Index, 3 >{ 0, 2, 1 }, std::array< Index, 3 >{ 0, 3, 2 },
      std::array< Index, 3 >{ 4, 5, 6 }, std::array< Index, 3 >{ 4, 6, 7 },
      std::array< Index, 3 >{ 0, 1, 5 }, std::array< Index, 3 >{ 0, 5, 4 },
      std::array< Index, 3 >{ 1, 2, 6 }, std::array< Index, 3 >{ 1, 6, 5 },
      std::array< Index, 3 >{ 2, 3, 7 }, std::array< Index, 3 >{ 2, 7, 6 },
      std::array< Index, 3 >{ 3, 0, 4 }, std::array< Index, 3 >{ 3, 4, 7 }
   };
   for( const auto& face : faces )
      triangles.push_back( Triangle{ vertices[ face[ 0 ] ], vertices[ face[ 1 ] ], vertices[ face[ 2 ] ] } );
}

std::vector< Triangle >
makeCube( const Vertex& minimum = { 0.0F, 0.0F, 0.0F }, const Vertex& maximum = { 3.0F, 3.0F, 3.0F } )
{
   std::vector< Triangle > triangles;
   appendCube( triangles, minimum, maximum );
   return triangles;
}

std::vector< Triangle >
reversedWinding( std::vector< Triangle > triangles )
{
   for( Triangle& triangle : triangles )
      std::swap( triangle[ 1 ], triangle[ 2 ] );
   return triangles;
}

void
requireRetainedTriangles( const TriangleMesh& mesh, const std::vector< Triangle >& expected )
{
   HostArray< MeshTriangle > actual;
   actual = mesh.triangles;
   require( actual.getSize() == static_cast< Index >( expected.size() ), "retained triangle count differs from expected sequence" );
   for( std::size_t triangle = 0; triangle < expected.size(); ++triangle )
      for( std::size_t vertex = 0; vertex < 3; ++vertex )
         for( std::size_t axis = 0; axis < 3; ++axis ) {
            const Vertex& point = expected[ triangle ][ vertex ];
            const float coordinate = axis == 0 ? point.x : ( axis == 1 ? point.y : point.z );
            require( actual[ static_cast< Index >( triangle ) ].vertices[ vertex ][ axis ] == coordinate,
                     "retained triangle vertices changed identity or order at triangle " + std::to_string( triangle ) );
         }
}

void
appendUint32( std::vector< std::uint8_t >& bytes, std::uint32_t value )
{
   for( unsigned shift = 0; shift < 32; shift += 8 )
      bytes.push_back( static_cast< std::uint8_t >( value >> shift ) );
}

void
appendFloat( std::vector< std::uint8_t >& bytes, float value )
{
   std::uint32_t bits = 0;
   require( sizeof bits == sizeof value, "binary STL fixture requires 32-bit float storage" );
   std::memcpy( &bits, &value, sizeof bits );
   appendUint32( bytes, bits );
}

std::vector< std::uint8_t >
makeBinaryStl( const std::vector< Triangle >& triangles,
               std::uint32_t declaredCount,
               float normal = 0.0F )
{
   std::vector< std::uint8_t > bytes( 80, 0 );
   appendUint32( bytes, declaredCount );
   for( const Triangle& triangle : triangles ) {
      appendFloat( bytes, normal );
      appendFloat( bytes, normal );
      appendFloat( bytes, normal );
      for( const Vertex& vertex : triangle ) {
         appendFloat( bytes, vertex.x );
         appendFloat( bytes, vertex.y );
         appendFloat( bytes, vertex.z );
      }
      bytes.push_back( 0 );
      bytes.push_back( 0 );
   }
   return bytes;
}

std::vector< std::uint8_t >
makeBinaryStl( const std::vector< Triangle >& triangles,
               const std::uint32_t declaredCount,
               const std::array< std::array< std::uint32_t, 3 >, 12 >& normalBits )
{
   require( triangles.size() == normalBits.size(), "typed reader fixture requires one normal triplet per triangle" );
   std::vector< std::uint8_t > bytes( 80, 0 );
   appendUint32( bytes, declaredCount );
   for( std::size_t triangleIndex = 0; triangleIndex < triangles.size(); ++triangleIndex ) {
      for( const std::uint32_t bits : normalBits[ triangleIndex ] )
         appendUint32( bytes, bits );
      for( const Vertex& vertex : triangles[ triangleIndex ] ) {
         appendFloat( bytes, vertex.x );
         appendFloat( bytes, vertex.y );
         appendFloat( bytes, vertex.z );
      }
      bytes.push_back( 0 );
      bytes.push_back( 0 );
   }
   return bytes;
}

class TemporaryDirectory
{
public:
   TemporaryDirectory()
   : path( std::filesystem::temp_directory_path() / "opencode" /
           ( "stl-particle-geometry-" + std::to_string( static_cast< long long >( getpid() ) ) ) )
   {
      std::filesystem::create_directories( path );
   }

   ~TemporaryDirectory()
   {
      std::error_code error;
      std::filesystem::remove_all( path, error );
   }

   std::string
   write( const std::string& name, const std::vector< std::uint8_t >& bytes ) const
   {
      const std::filesystem::path filePath = path / name;
      std::ofstream file( filePath, std::ios::binary );
      require( file.is_open(), "temporary fixture could not be opened" );
      if( ! bytes.empty() )
         file.write( reinterpret_cast< const char* >( bytes.data() ), static_cast< std::streamsize >( bytes.size() ) );
      file.close();
      require( ! file.fail(), "temporary fixture could not be written" );
      return filePath.string();
   }

   std::filesystem::path path;
};

void
expectReaderRejected( const std::string& name, const std::string& path, const std::string& diagnosticPart )
{
   bool rejected = false;
   try {
      (void) readBinaryStl( path );
   }
   catch( const std::exception& error ) {
      const std::string diagnostic = error.what();
      require( ! diagnostic.empty(), name + ": empty reader diagnostic" );
      require( diagnostic.find( diagnosticPart ) != std::string::npos,
               name + ": expected diagnostic containing '" + diagnosticPart + "', got '" + diagnostic + "'" );
      rejected = true;
   }
   require( rejected, name + ": malformed STL was accepted" );
   std::cout << "PASS reject STL " << name << '\n';
}

void
testBinaryReader( const TemporaryDirectory& temporary )
{
   const std::vector< Triangle > cube = makeCube();
   const std::string validPath = temporary.write( "valid-cube.stl", makeBinaryStl( cube, 12 ) );
   const TriangleMesh mesh = readBinaryStl( validPath );
   require( mesh.triangles.getSize() == 12, "valid binary cube must preserve all twelve typed triangle records" );

   std::vector< Triangle > signedZero = cube;
   for( std::size_t t = 0; t < signedZero.size(); ++t )
      for( std::size_t v = 0; v < 3; ++v )
         for( float* coordinate : { &signedZero[ t ][ v ].x, &signedZero[ t ][ v ].y, &signedZero[ t ][ v ].z } )
            if( *coordinate == 0.0F && ( t + v ) % 2 == 0 )
               *coordinate = -0.0F;
   const std::string signedZeroPath = temporary.write( "signed-zero-cube.stl", makeBinaryStl( signedZero, 12 ) );
   require( readBinaryStl( signedZeroPath ).triangles.getSize() == 12, "signed zero must not split exact edges" );

   const float nan = std::numeric_limits< float >::quiet_NaN();
   const std::string skippedNormalPath = temporary.write( "ignored-normal.stl", makeBinaryStl( cube, 12, nan ) );
   require( readBinaryStl( skippedNormalPath ).triangles.getSize() == 12, "normal records must be skipped, not validated as vertices" );
   std::cout << "PASS binary reader valid/signed-zero/ignored-normal cases\n";

   expectReaderRejected( "missing", ( temporary.path / "missing.stl" ).string(), "open" );
   expectReaderRejected( "short", temporary.write( "short.stl", std::vector< std::uint8_t >( 10, 0 ) ), "length" );
   expectReaderRejected( "empty file", temporary.write( "empty-file.stl", {} ), "length" );
   expectReaderRejected( "zero triangles", temporary.write( "zero-triangles.stl", makeBinaryStl( {}, 0 ) ), "empty" );
   std::vector< std::uint8_t > truncated = makeBinaryStl( cube, 12 );
   truncated.pop_back();
   expectReaderRejected( "truncated", temporary.write( "truncated.stl", truncated ), "length" );
   expectReaderRejected( "false count", temporary.write( "false-count.stl", makeBinaryStl( cube, 13 ) ), "length" );
   expectReaderRejected( "huge count", temporary.write( "huge-count.stl", makeBinaryStl( {}, UINT32_MAX ) ), "length" );
   std::vector< std::uint8_t > trailing = makeBinaryStl( cube, 12 );
   trailing.push_back( 0 );
   expectReaderRejected( "trailing byte", temporary.write( "trailing.stl", trailing ), "length" );
   std::string ascii = "solid cube\n";
   for( Index line = 0; line < 12; ++line )
      ascii += " facet normal 0 0 0 outer loop vertex 0 0 0\n";
   ascii += "endsolid cube\n";
   require( ascii.size() > 84, "ASCII fixture must exercise more than the short-prefix rejection" );
   expectReaderRejected( "ASCII",
                         temporary.write( "ascii.stl", std::vector< std::uint8_t >( ascii.begin(), ascii.end() ) ),
                         "length" );

   for( const std::string& kind : { std::string( "nan" ), std::string( "inf" ) } ) {
      std::vector< Triangle > invalid = cube;
      invalid[ 0 ][ 0 ].x = kind == "nan" ? nan : std::numeric_limits< float >::infinity();
      expectReaderRejected( kind, temporary.write( kind + ".stl", makeBinaryStl( invalid, 12 ) ), "non-finite" );
   }
   std::vector< Triangle > repeated = cube;
   repeated[ 0 ][ 1 ] = repeated[ 0 ][ 0 ];
   expectReaderRejected( "repeated vertex", temporary.write( "repeated.stl", makeBinaryStl( repeated, 12 ) ), "repeated" );
   std::vector< Triangle > collinear = cube;
   collinear[ 0 ] = Triangle{ Vertex{ 0.0F, 0.0F, 0.0F }, Vertex{ 1.0F, 0.0F, 0.0F }, Vertex{ 2.0F, 0.0F, 0.0F } };
   expectReaderRejected( "collinear", temporary.write( "collinear.stl", makeBinaryStl( collinear, 12 ) ), "collinear" );
   std::vector< Triangle > open = cube;
   open.pop_back();
   expectReaderRejected( "open mesh", temporary.write( "open.stl", makeBinaryStl( open, 11 ) ), "edge incidence" );
   std::vector< Triangle > nonTwo = cube;
   nonTwo.push_back( Triangle{ cube[ 0 ][ 0 ], cube[ 0 ][ 1 ], Vertex{ -1.0F, 1.0F, 0.0F } } );
   expectReaderRejected( "non-two incidence soup", temporary.write( "soup.stl", makeBinaryStl( nonTwo, 13 ) ), "edge incidence" );
}

using SolidOracle = std::function< bool( Index, Index, Index ) >;

void
checkCudaClassification( const std::string& name,
                         const TriangleMesh& mesh,
                         const LatticeGeometry& lattice,
                         const SolidOracle& isSolid )
{
   const RayCrossings rays = buildRayCrossings( mesh, lattice );
   const DeviceMaskArray mask = buildNonSolidMask( rays, lattice );
   HostArray< std::uint8_t > hostMask;
   hostMask = mask;
   Index solidCount = 0;
   for( Index k = 0; k < lattice.dimensions[ 2 ]; ++k )
      for( Index j = 0; j < lattice.dimensions[ 1 ]; ++j )
         for( Index i = 0; i < lattice.dimensions[ 0 ]; ++i ) {
            const bool expectedSolid = isSolid( i, j, k );
            solidCount += expectedSolid ? 1 : 0;
            const std::uint8_t expectedMask = expectedSolid ? 0 : 1;
            require( hostMask[ lattice.linearIndex( i, j, k ) ] == expectedMask,
                     name + ": mask mismatch at (" + std::to_string( i ) + "," + std::to_string( j ) + ","
                        + std::to_string( k ) + ")" );
         }
   std::cout << "PASS CUDA " << name << ": solid=" << solidCount
             << " non-solid=" << lattice.totalPointCount - solidCount << " triangles=" << mesh.triangles.getSize()
             << " rays=" << rays.offsets.getSize() - 1 << " crossings=" << rays.crossings.getSize() << '\n';
}

void
testTypedTriangleStorageAndNormalIndependence( const TemporaryDirectory& temporary )
{
   std::vector< Triangle > input = makeCube();
   for( std::size_t t = 0; t < input.size(); ++t )
      for( std::size_t v = 0; v < 3; ++v )
         for( float* coordinate : { &input[ t ][ v ].x, &input[ t ][ v ].y, &input[ t ][ v ].z } )
            if( *coordinate == 0.0F && ( t + v ) % 2 == 0 )
               *coordinate = -0.0F;
   const std::array< std::array< std::uint32_t, 3 >, 12 > normalBits{ {
      { 0x3f800000U, 0x40000000U, 0x40400000U },
      { 0xc0800000U, 0x40a80000U, 0xc0d00000U },
      { 0x7fc12345U, 0x7f800000U, 0xff800000U },
      { 0x00000000U, 0x80000000U, 0x3f000000U },
      { 0x3f800001U, 0xbf800001U, 0x3f800002U },
      { 0x41200000U, 0xc1200000U, 0x42280000U },
      { 0x00800000U, 0x00800001U, 0x80800000U },
      { 0x7f7ffffeU, 0xff7ffffeU, 0x00000001U },
      { 0x3eaaaaabU, 0x3f4ccccdU, 0x3fc00000U },
      { 0xc0490fdbU, 0x40490fdbU, 0x3f9e0652U },
      { 0x461c4000U, 0x7149f2caU, 0x60ad78ecU },
      { 0xffc12345U, 0x3dc5d638U, 0xbd4ccccdU },
   } };
   const std::string path = temporary.write( "typed-raw-cube.stl", makeBinaryStl( input, 12, normalBits ) );
   const TriangleMesh mesh = readBinaryStl( path );
   HostArray< MeshTriangle > hostMesh;
   hostMesh = mesh.triangles;
   require( hostMesh.getSize() == 12, "typed raw-bit fixture must contain all twelve records" );

   Index vertexComparisons = 0;
   Index normalComparisons = 0;
   for( Index triangle = 0; triangle < hostMesh.getSize(); ++triangle ) {
      for( Index vertex = 0; vertex < 3; ++vertex )
         for( Index axis = 0; axis < 3; ++axis ) {
            const Vertex& expected = input[ triangle ][ vertex ];
            const float expectedCoordinate = axis == 0 ? expected.x : ( axis == 1 ? expected.y : expected.z );
            ++vertexComparisons;
            require( std::bit_cast< std::uint32_t >( hostMesh[ triangle ].vertices[ vertex ][ axis ] )
                        == std::bit_cast< std::uint32_t >( expectedCoordinate ),
                     "typed reader vertex raw-bit mismatch at triangle " + std::to_string( triangle ) + ", vertex "
                        + std::to_string( vertex ) + ", axis " + std::to_string( axis ) );
         }
      for( Index axis = 0; axis < 3; ++axis ) {
         ++normalComparisons;
         require( std::bit_cast< std::uint32_t >( hostMesh[ triangle ].storedNormal[ axis ] )
                     == normalBits[ triangle ][ axis ],
                  "typed reader stored-normal raw-bit mismatch at triangle " + std::to_string( triangle )
                     + ", axis " + std::to_string( axis ) );
      }
   }
   require( vertexComparisons == 108, "typed reader must execute exactly 108 vertex raw-bit comparisons" );
   require( normalComparisons == 36, "typed reader must execute exactly 36 stored-normal raw-bit comparisons" );
   require( vertexComparisons + normalComparisons == 144,
            "typed reader raw-bit coverage must total exactly 144 component comparisons" );
   std::cout << "PASS typed binary reader raw bits: vertex=108 storedNormal=36 total=144"
             << " (includes NaN 0x7fc12345, infinities, and vertex -0)\n";

   const LatticeGeometry lattice = makeLatticeGeometry( { { -1.0, -1.0, -1.0 }, { 4.0, 4.0, 4.0 } }, 1.0 );
   checkCudaClassification( "arbitrary stored normals leave cube analytic 27/98", mesh, lattice,
                            []( Index i, Index j, Index k ) {
                               return i >= 1 && i <= 3 && j >= 1 && j <= 3 && k >= 1 && k <= 3;
                            } );
}

void
testOuterSurfaceSelection( const TemporaryDirectory& temporary )
{
   std::vector< Triangle > oneShell = makeCube( { 0.0F, 0.0F, 0.0F }, { 3.0F, 3.0F, 3.0F } );
   const std::vector< Triangle > inner = reversedWinding( makeCube( { 1.0F, 1.0F, 1.0F }, { 2.0F, 2.0F, 2.0F } ) );
   oneShell.insert( oneShell.end(), inner.begin(), inner.end() );
   const TriangleMesh selected = readBinaryStl( temporary.write( "outer-one-shell.stl", makeBinaryStl( oneShell, 24 ) ) );
   require( selected.triangles.getSize() == 12,
            "a nested opposite-orientation surface must be removed, not emitted as a thin wall" );
   requireRetainedTriangles( selected, std::vector< Triangle >( oneShell.begin(), oneShell.begin() + 12 ) );

   const TriangleMesh standalone =
      readBinaryStl( temporary.write( "standalone-reversed.stl", makeBinaryStl( reversedWinding( makeCube() ), 12 ) ) );
   require( standalone.triangles.getSize() == 12, "a standalone reversed outer component must not be discarded" );

   std::vector< Triangle > twoShells = makeCube( { 0.0F, 0.0F, 0.0F }, { 4.0F, 4.0F, 4.0F } );
   const std::vector< Triangle > outerUnderside = reversedWinding( makeCube( { 0.5F, 0.5F, 0.5F }, { 3.5F, 3.5F, 3.5F } ) );
   twoShells.insert( twoShells.end(), outerUnderside.begin(), outerUnderside.end() );
   appendCube( twoShells, { 1.0F, 1.0F, 1.0F }, { 3.0F, 3.0F, 3.0F } );
   const std::vector< Triangle > innerUnderside = reversedWinding( makeCube( { 1.5F, 1.5F, 1.5F }, { 2.5F, 2.5F, 2.5F } ) );
   twoShells.insert( twoShells.end(), innerUnderside.begin(), innerUnderside.end() );
   const TriangleMesh nested = readBinaryStl( temporary.write( "outer-two-shells.stl", makeBinaryStl( twoShells, 48 ) ) );
   require( nested.triangles.getSize() == 24,
            "opposite-orientation undersides must be removed while same-orientation nested boundaries remain; retained "
               + std::to_string( nested.triangles.getSize() ) );
   std::vector< Triangle > expectedNested( twoShells.begin(), twoShells.begin() + 12 );
   expectedNested.insert( expectedNested.end(), twoShells.begin() + 24, twoShells.begin() + 36 );
   requireRetainedTriangles( nested, expectedNested );

   std::vector< Triangle > inconsistent = makeCube();
   std::swap( inconsistent[ 0 ][ 1 ], inconsistent[ 0 ][ 2 ] );
   expectReaderRejected( "inconsistent shared-edge winding",
                         temporary.write( "inconsistent-winding.stl", makeBinaryStl( inconsistent, 12 ) ),
                         "winding" );

   std::vector< Triangle > touching = makeCube();
   const std::vector< Triangle > touchingInner = reversedWinding( makeCube( { 1.0F, 1.0F, 2.0F }, { 2.0F, 2.0F, 3.0F } ) );
   touching.insert( touching.end(), touchingInner.begin(), touchingInner.end() );
   expectReaderRejected( "touching parent and child surfaces",
                         temporary.write( "touching-components.stl", makeBinaryStl( touching, 24 ) ),
                         "touch" );
   std::cout << "PASS outer-surface component selection and winding validation\n";
}

void
testSolidAndHollowShells( const TemporaryDirectory& temporary )
{
   const TriangleMesh solid = readBinaryStl( temporary.write( "solid-classify.stl", makeBinaryStl( makeCube(), 12 ) ) );
   const LatticeGeometry lattice = makeLatticeGeometry( { { -1.0, -1.0, -1.0 }, { 4.0, 4.0, 4.0 } }, 1.0 );
   const SolidOracle outerSolid = []( Index i, Index j, Index k ) {
      return i >= 1 && i <= 3 && j >= 1 && j <= 3 && k >= 1 && k <= 3;
   };
   checkCudaClassification( "solid cube analytic 27/98", solid, lattice, outerSolid );
   const RayCrossings solidRays = buildRayCrossings( solid, lattice );
   HostOffsetArray offsets;
   offsets = solidRays.offsets;
   require( offsets[ 0 ] == offsets[ 1 ], "a no-hit exterior XY column must contain no crossings" );

   std::vector< Triangle > hollowTriangles = makeCube();
   appendCube( hollowTriangles, { 1.0F, 1.0F, 1.0F }, { 2.0F, 2.0F, 2.0F } );
   const TriangleMesh hollow = readBinaryStl( temporary.write( "hollow.stl", makeBinaryStl( hollowTriangles, 24 ) ) );
   checkCudaClassification( "independent nested shells analytic 26/99", hollow, lattice, [ outerSolid ]( Index i, Index j, Index k ) {
      const bool cavity = i == 2 && j == 2 && k == 2;
      return outerSolid( i, j, k ) && ! cavity;
   } );
}

void
testCroppedSurfaceAndDiagonals( const TemporaryDirectory& temporary )
{
   const std::vector< Triangle > croppedTriangles = makeCube( { 0.0F, 0.0F, -10.0F }, { 2.0F, 2.0F, 1.0F } );
   const TriangleMesh cropped = readBinaryStl( temporary.write( "cropped.stl", makeBinaryStl( croppedTriangles, 12 ) ) );
   const LatticeGeometry croppedLattice = makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 2.0, 2.0, 2.0 } }, 1.0 );
   const RayCrossings croppedRays = buildRayCrossings( cropped, croppedLattice );
   HostArray< Index > croppedCells;
   croppedCells = croppedRays.crossings;
   require( croppedCells.getSize() == 8, "cropped cube must produce two crossings for each of four interior rays" );
   require( croppedCells[ 0 ] == -10 && croppedCells[ 1 ] == 1,
            "full-mesh Z crossings must retain cells below and inside the requested bounds" );
   checkCudaClassification( "cropped Z analytic lower layer only", cropped, croppedLattice, []( Index, Index, Index k ) {
      return k == 0;
   } );

   const std::vector< Triangle > surfaceTriangles = makeCube( { 0.0F, 0.0F, 0.0F }, { 1.0F, 1.0F, 2.0F } );
   const TriangleMesh surface = readBinaryStl( temporary.write( "surface.stl", makeBinaryStl( surfaceTriangles, 12 ) ) );
   const LatticeGeometry surfaceLattice = makeLatticeGeometry( { { 0.0, 0.0, -0.5 }, { 1.0, 1.0, 2.5 } }, 1.0 );
   const RayCrossings surfaceRays = buildRayCrossings( surface, surfaceLattice );
   HostArray< Index > surfaceCells;
   surfaceCells = surfaceRays.crossings;
   require( surfaceCells.getSize() == 2 && surfaceCells[ 0 ] == 0 && surfaceCells[ 1 ] == 2,
            "surface fixture must produce exact entry k=0 and exit k=2" );
   checkCudaClassification( "entry inclusive exit exclusive", surface, surfaceLattice, []( Index, Index, Index k ) {
      return k < 2;
   } );

   const std::vector< Triangle > diagonalTriangles = makeCube( { 0.0F, 0.0F, 0.0F }, { 2.0F, 2.0F, 2.0F } );
   const TriangleMesh diagonal = readBinaryStl( temporary.write( "diagonals.stl", makeBinaryStl( diagonalTriangles, 12 ) ) );
   const LatticeGeometry diagonalLattice = makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 2.0, 2.0, 2.0 } }, 0.5 );
   const RayCrossings diagonalRays = buildRayCrossings( diagonal, diagonalLattice );
   HostOffsetArray diagonalOffsets;
   diagonalOffsets = diagonalRays.offsets;
   for( Index ray = 0; ray < 16; ++ray )
      require( diagonalOffsets[ ray + 1 ] - diagonalOffsets[ ray ] == 2,
               "shared triangulation diagonal must not duplicate or omit a face crossing" );
   checkCudaClassification( "shared diagonals analytic all solid", diagonal, diagonalLattice, []( Index, Index, Index ) {
      return true;
   } );
}

void
testInvalidCsrRejection()
{
   const LatticeGeometry lattice = makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 1.0, 1.0, 1.0 } }, 1.0 );
   RayCrossings invalid;
   HostOffsetArray offsets( 2 );
   offsets[ 0 ] = 0;
   offsets[ 1 ] = 1;
   invalid.offsets = offsets;
   HostArray< Index > cells( 1 );
   cells[ 0 ] = 0;
   invalid.crossings = cells;
   bool rejected = false;
   try {
      (void) buildNonSolidMask( invalid, lattice );
   }
   catch( const std::exception& error ) {
      require( std::string( error.what() ).find( "even" ) != std::string::npos,
               "odd CSR rejection must identify the even-crossing invariant" );
      rejected = true;
   }
   require( rejected, "odd crossing count must be rejected before pair access" );
   std::cout << "PASS reject direct odd CSR before pair access\n";
}

void
testRegionFilterUnseededPreservesMask()
{
   const LatticeGeometry lattice = makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 3.0, 3.0, 3.0 } }, 1.0 );
   std::vector< std::uint8_t > mask( 27 );
   for( std::size_t index = 0; index < mask.size(); ++index )
      mask[ index ] = index % 3 == 0 ? 0 : 1;
   const DeviceMaskArray filtered = filterNonSolidRegion( DeviceMaskArray( mask ), lattice, std::nullopt );
   HostArray< std::uint8_t > hostFiltered;
   hostFiltered = filtered;
   require( hostFiltered.getSize() == lattice.totalPointCount, "unseeded filtered mask size changed" );
   for( Index index = 0; index < lattice.totalPointCount; ++index )
      require( hostFiltered[ index ] == mask[ index ], "unseeded region filtering changed the non-solid mask" );
   std::cout << "PASS unseeded region preserves mask without host filtering\n";
}

void
testRegionFilterSixNeighborsAndBounds()
{
   const LatticeGeometry lattice = makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 3.0, 3.0, 3.0 } }, 1.0 );
   std::vector< std::uint8_t > mask( 27, 0 );
   // Seed at (0,0,0): three face neighbors, a body diagonal, and the far corner are non-solid.
   for( const Index fluid : { 0, 1, 3, 9, 13, 26 } )
      mask[ fluid ] = 1;
   const DeviceMaskArray filtered =
      filterNonSolidRegion( DeviceMaskArray( mask ), lattice, std::optional< Point >{ Point{ 0.5, 0.5, 0.5 } } );
   HostArray< std::uint8_t > hostFiltered;
   hostFiltered = filtered;
   const std::array< Index, 4 > reached{ 0, 1, 3, 9 };
   for( Index index = 0; index < lattice.totalPointCount; ++index ) {
      const bool expected = std::find( reached.begin(), reached.end(), index ) != reached.end();
      require( hostFiltered[ index ] == ( expected ? 1 : 0 ),
               "six-neighbor BFS leaked into a disconnected/diagonal component or returned state 2 at index "
                  + std::to_string( index ) );
   }
   require( lattice.linearIndex( 1, 0, 0 ) == 1 && lattice.linearIndex( 0, 1, 0 ) == 3
               && lattice.linearIndex( 0, 0, 1 ) == 9,
            "BFS fixture requires x-fastest face-neighbor indices" );
   std::cout << "PASS six-neighbor bounded/disconnected BFS returns only 0/1\n";
}

void
expectRegionSeedRejected( const LatticeGeometry& lattice, const Point& seed, const std::string& diagnosticPart )
{
   bool rejected = false;
   try {
      (void) filterNonSolidRegion( DeviceMaskArray( std::vector< std::uint8_t >( 27, 1 ) ), lattice,
                                   std::optional< Point >{ seed } );
   }
   catch( const std::invalid_argument& error ) {
      const std::string diagnostic = error.what();
      require( diagnostic.find( diagnosticPart ) != std::string::npos,
               "seed rejection '" + diagnostic + "' does not contain '" + diagnosticPart + "'" );
      rejected = true;
   }
   require( rejected, "invalid seed was accepted by direct region filtering" );
}

void
testRegionFilterSeedValidation()
{
   const LatticeGeometry lattice = makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 3.0, 3.0, 3.0 } }, 1.0 );
   bool solidRejected = false;
   try {
      (void) filterNonSolidRegion( DeviceMaskArray( std::vector< std::uint8_t >( 27, 0 ) ), lattice,
                                   std::optional< Point >{ Point{ 0.5, 0.5, 0.5 } } );
   }
   catch( const std::invalid_argument& error ) {
      solidRejected = std::string( error.what() ).find( "snapped seed center is solid" ) != std::string::npos;
   }
   require( solidRejected, "solid snapped center was not rejected explicitly" );
   expectRegionSeedRejected( lattice, { 0.5, 0.5, 3.01 }, "inside the inclusive requested bounds" );
   expectRegionSeedRejected( lattice, { 0.5, std::numeric_limits< Real >::quiet_NaN(), 0.5 }, "finite" );
   std::cout << "PASS direct solid/outside/non-finite seed rejection\n";
}

int
main()
{
   try {
      testNonDivisibleCartesianLattice();
      std::cout << "PASS non-divisible Cartesian lattice\n";
      testCellIndices();
      testNegativeBoundsAndSingleCenter();
      std::cout << "PASS negative bounds and N=1 lattice\n";
      testInvalidValues();
      std::cout << "PASS invalid values and insufficient extents\n";
      testOverflow();
      std::cout << "PASS checked overflow\n";
      testFloatCellListPreflight();
      const TemporaryDirectory temporary;
      testBinaryReader( temporary );
      testTypedTriangleStorageAndNormalIndependence( temporary );
      testOuterSurfaceSelection( temporary );
      testSolidAndHollowShells( temporary );
      testCroppedSurfaceAndDiagonals( temporary );
      testInvalidCsrRejection();
      testRegionFilterUnseededPreservesMask();
      testRegionFilterSixNeighborsAndBounds();
      testRegionFilterSeedValidation();
   }
   catch( const std::exception& error ) {
      std::cerr << "FAIL: " << error.what() << '\n';
      return EXIT_FAILURE;
   }
   std::cout << "All StlParticleGenerator geometry/STL/CUDA-ray tests passed\n";
   return EXIT_SUCCESS;
}
