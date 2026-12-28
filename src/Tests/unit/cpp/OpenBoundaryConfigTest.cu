#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>

#include <TNL/Devices/Host.h>
#include <TNL/Particles/DefaultConfig.h>
#include <TNL/Particles/ParticlesCellList.h>

#include <SPH/SPHTraits.h>
#include <SPH/OpenBoundaryConfig.h>
#include <SPH/PeriodicBoundary.h>

namespace {

using Device = TNL::Devices::Host;

template< int Dimension >
class CaseConfig
{
public:
   using DeviceType = Device;
   using GlobalIndexType = int;
   using LocalIndexType = int;
   using CellIndexType = int;
   using RealType = float;

   static constexpr int spaceDimension = Dimension;
};

template< int Dimension >
using BoundaryConfig = TNL::SPH::OpenBoundaryConfig< CaseConfig< Dimension > >;

template< int Dimension >
using Point = typename TNL::SPH::SPHFluidTraits< CaseConfig< Dimension > >::VectorType;

template< int Dimension >
using Coordinates = typename TNL::SPH::SPHFluidTraits< CaseConfig< Dimension > >::CoordinatesType;

template< int Dimension >
using ParticlesConfig = TNL::Particles::DefaultConfig< Dimension, Device >;

template< int Dimension >
using Particles = TNL::Particles::ParticlesCellList< ParticlesConfig< Dimension >, Device >;

template< int Dimension >
using Periodic = TNL::SPH::PeriodicBoundary< Particles< Dimension >, BoundaryConfig< Dimension > >;

void
expect( int& failures, bool condition, const std::string& message )
{
   if( ! condition ) {
      ++failures;
      std::cerr << "FAIL: " << message << '\n';
   }
}

template< int Dimension >
void
expectPoint( int& failures, const Point< Dimension >& actual, const Point< Dimension >& expected, const std::string& message )
{
   expect( failures, actual == expected, message );
}

template< int Dimension >
TNL::Config::ParameterContainer
parsePatch( const std::string& patchEntries )
{
   using RealType = typename CaseConfig< Dimension >::RealType;
   TNL::Config::ConfigDescription description;
   description.addEntry< RealType >( "searchRadius", "Search radius.", 0.5f );
   TNL::SPH::conigSetupOpenBoundaryPatch< CaseConfig< Dimension > >( description, "buffer0" );
   return TNL::SPH::parseJSONConfigString(
      "{ \"buffer0\": { " + patchEntries + " } }", "OpenBoundaryConfigTest", description );
}

template< int Dimension >
BoundaryConfig< Dimension >
makeConfig( const std::string& patchEntries )
{
   auto parameters = parsePatch< Dimension >( patchEntries );
   BoundaryConfig< Dimension > config;
   config.init( parameters, parameters, "buffer0" );
   return config;
}

template< int Dimension >
std::string
geometryEntries( const Point< Dimension >& orientation,
                 const Point< Dimension >& position1,
                 const Point< Dimension >& position2,
                 typename CaseConfig< Dimension >::RealType bufferWidth )
{
   constexpr const char* axes[] = { "x", "y", "z" };
   std::ostringstream entries;
   for( int axis = 0; axis < Dimension; ++axis ) {
      entries << "\"orientation-" << axes[ axis ] << "\": " << orientation[ axis ] << ",\n";
      entries << "\"position1-" << axes[ axis ] << "\": " << position1[ axis ] << ",\n";
      entries << "\"position2-" << axes[ axis ] << "\": " << position2[ axis ] << ",\n";
   }
   entries << "\"bufferWidth\": " << bufferWidth << '\n';
   return entries.str();
}

template< int Dimension >
std::pair< Point< Dimension >, Point< Dimension > >
zonePointsFromGeometry( const Point< Dimension >& orientation,
                        const Point< Dimension >& position1,
                        const Point< Dimension >& position2,
                        typename CaseConfig< Dimension >::RealType bufferWidth )
{
   using RealType = typename CaseConfig< Dimension >::RealType;
   const RealType searchRadius = 0.5f;
   const Point< Dimension > normal = orientation / l2Norm( orientation );
   Point< Dimension > firstPoint;
   Point< Dimension > secondPoint;
   for( int axis = 0; axis < Dimension; ++axis ) {
      const RealType first = position1[ axis ];
      const RealType second = position2[ axis ];
      const RealType bufferOffset = bufferWidth * normal[ axis ];
      const RealType searchOffset = searchRadius * normal[ axis ];
      const RealType tangentMargin =
         searchRadius * std::sqrt( std::max< RealType >( 0, 1 - normal[ axis ] * normal[ axis ] ) );
      firstPoint[ axis ] = std::min( { first,
                                       second,
                                       first - bufferOffset,
                                       second - bufferOffset,
                                       first + searchOffset,
                                       second + searchOffset } )
                           - tangentMargin;
      secondPoint[ axis ] = std::max( { first,
                                        second,
                                        first - bufferOffset,
                                        second - bufferOffset,
                                        first + searchOffset,
                                        second + searchOffset } )
                            + tangentMargin;
   }
   return { firstPoint, secondPoint };
}

void
checkGeometryOrientation( int& failures, const Point< 2 >& orientation, const std::string& name )
{
   const Point< 2 > position1{ 1.f, 2.f };
   const Point< 2 > position2{ 4.f, 6.f };
   const float bufferWidth = 2.f;
   try {
      const auto config = makeConfig< 2 >( geometryEntries< 2 >( orientation, position1, position2, bufferWidth ) );
      const auto expected = zonePointsFromGeometry< 2 >( orientation, position1, position2, bufferWidth );
      expectPoint< 2 >( failures, config.zoneFirstPoint, expected.first, "geometry " + name + " first-point formula is unchanged" );
      expectPoint< 2 >(
         failures, config.zoneSecondPoint, expected.second, "geometry " + name + " second-point formula is unchanged" );
   }
   catch( const std::exception& error ) {
      expect( failures, false, "geometry " + name + " configuration loads: " + error.what() );
   }
}

void
checkPeriodicGeometry( int& failures )
{
   const Point< 3 > orientation{ 1.f, 1.f, 1.f };
   const Point< 3 > position1{ 1.f, 2.f, 0.f };
   const Point< 3 > position2{ 4.f, 6.f, 3.f };
   const float bufferWidth = 2.f;
   Periodic< 3 > periodic;
   periodic.config = makeConfig< 3 >( geometryEntries< 3 >( orientation, position1, position2, bufferWidth ) );
   try {
      periodic.initialize( 0.5f, Point< 3 >{ 16.f, 16.f, 16.f }, Point< 3 >{ -2.f, 0.f, 0.f } );
      const auto expectedZone = zonePointsFromGeometry< 3 >( orientation, position1, position2, bufferWidth );
      const Coordinates< 3 > expectedCells = TNL::ceil( TNL::abs( expectedZone.second - expectedZone.first ) / 0.5f );
      expect( failures,
              periodic.particleZone.getNumberOfCells() == expectedCells[ 0 ] * expectedCells[ 1 ] * expectedCells[ 2 ],
              "PeriodicBoundary::initialize handles an arbitrarily oriented 3D buffer" );
   }
   catch( const std::exception& error ) {
      expect( failures, false, "arbitrary 3D geometry initializes: " + std::string( error.what() ) );
   }
}

}  // namespace

int
main()
{
   int failures = 0;
   checkGeometryOrientation( failures, Point< 2 >{ 1.f, 0.f }, "x+" );
   checkGeometryOrientation( failures, Point< 2 >{ -1.f, 0.f }, "x-" );
   checkGeometryOrientation( failures, Point< 2 >{ 0.f, 1.f }, "y+" );
   checkGeometryOrientation( failures, Point< 2 >{ 1.f, 1.f }, "rotated 2D" );
   checkPeriodicGeometry( failures );

   if( failures != 0 ) {
      std::cerr << failures << " open-boundary config checks failed\n";
      return 1;
   }
   std::cout << "PASS: buffer geometry determines open-boundary zone points\n";
   return 0;
}
