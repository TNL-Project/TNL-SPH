// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

#include <TNL/Algorithms/reduce.h>
#include <TNL/Config/ConfigDescription.h>
#include <TNL/Config/ParameterContainer.h>
#include <TNL/Config/parseCommandLine.h>
#include <TNL/Devices/Cuda.h>
#include <TNL/Math.h>
#include <TNL/Particles/DefaultConfig.h>
#include <TNL/Particles/ParticlesCellList.h>
#include <TNL/Particles/Readers/VTKReader.h>
#include <TNL/Particles/Writers/VTKWriter.h>

namespace TNL::ParticlePositionAdjuster {

using DeviceType = TNL::Devices::Cuda;
using ParticlesType = TNL::Particles::ParticlesCellList<
   TNL::Particles::DefaultConfig< 3, DeviceType, float, int, int >,
   DeviceType >;
using IndexType = typename ParticlesType::GlobalIndexType;
using RealType = typename ParticlesType::RealType;
using PointType = typename ParticlesType::PointType;
using CoordinatesType = typename ParticlesType::CoordinatesType;
using HostPointArrayType = typename ParticlesType::PointArrayType::template Self< PointType, TNL::Devices::Host, IndexType >;
using Reader = TNL::Particles::Readers::VTKReader;
using Writer = TNL::Particles::Writers::VTKWriter< ParticlesType >;

TNL::Config::ConfigDescription
makeConfigDescription()
{
   TNL::Config::ConfigDescription config;
   config.addRequiredEntry< std::string >( "fluid", "Input VTK file with fluid particles." );
   config.addRequiredEntry< std::string >( "boundary", "Input VTK file with boundary particles." );
   config.addRequiredEntry< std::string >( "out", "Output binary legacy VTK particle file." );
   config.addRequiredEntry< RealType >( "dp", "Positive fluid particle spacing." );
   return config;
}

void
readParticleFile( const std::string& fileName, ParticlesType& particles )
{
   Reader reader( fileName );
   reader.detectParticleSystem();
   const IndexType count = static_cast< IndexType >( reader.getNumberOfPoints() );
   particles.setSize( count );
   particles.setNumberOfParticles( count );
   reader.loadParticles( particles );
}

void
saveParticleFile( const ParticlesType& particles, const std::string& fileName )
{
   std::ofstream outputFile( fileName, std::ios::binary );
   if( ! outputFile )
      throw std::runtime_error( "Cannot open output particle file '" + fileName + "'" );
   Writer writer( outputFile );
   writer.writeParticles( particles );
   if( ! outputFile )
      throw std::runtime_error( "Cannot write output particle file '" + fileName + "'" );
}

void
initializeGrid( ParticlesType& fluid, ParticlesType& boundary, const RealType searchRadius )
{
   HostPointArrayType fluidPoints;
   HostPointArrayType boundaryPoints;
   fluidPoints = fluid.getPoints();
   boundaryPoints = boundary.getPoints();

   PointType lower = fluidPoints[ 0 ];
   PointType upper = lower;
   auto includePoints = [ & ]( const HostPointArrayType& points, const IndexType count )
   {
      for( IndexType i = 0; i < count; ++i )
         for( int d = 0; d < PointType::getSize(); ++d ) {
            lower[ d ] = std::min( lower[ d ], points[ i ][ d ] );
            upper[ d ] = std::max( upper[ d ], points[ i ][ d ] );
         }
   };
   includePoints( fluidPoints, fluid.getNumberOfParticles() );
   includePoints( boundaryPoints, boundary.getNumberOfParticles() );

   const CoordinatesType dimensions = TNL::ceil( ( upper - lower ) / searchRadius ) + 3;
   for( auto* particles : { &fluid, &boundary } ) {
      particles->setSearchRadius( searchRadius );
      particles->setDimensions( dimensions );
      particles->setOrigin( lower - searchRadius );
   }
}

IndexType
removeParticlesCloseToBoundary( ParticlesType& fluid, ParticlesType& boundary, const RealType dp )
{
   if( fluid.getNumberOfParticles() == 0 || boundary.getNumberOfParticles() == 0 )
      return 0;

   initializeGrid( fluid, boundary, dp );
   boundary.searchForNeighbors();
   const auto searchInBoundary = boundary.getSearchToken();
   const auto boundaryPoints = boundary.getPoints().getConstView();
   auto fluidPoints = fluid.getPoints().getView();
   const RealType cutoff = 0.5f * dp;

   auto isCloseToBoundary = [ = ] __cuda_callable__( IndexType, IndexType j, PointType& r_i, bool* marker ) mutable
   {
      if( l2Norm( r_i - boundaryPoints[ j ] ) <= cutoff )
         *marker = true;
   };
   auto particleLoop = [ = ] __cuda_callable__( IndexType i ) mutable -> IndexType
   {
      PointType r_i = fluidPoints[ i ];
      bool marker = false;
      ParticlesType::NeighborsLoopAnotherSet::exec( i, r_i, searchInBoundary, isCloseToBoundary, &marker );
      if( ! marker )
         return 0;
      fluidPoints[ i ] = FLT_MAX;
      return 1;
   };

   const IndexType removed = Algorithms::reduce< DeviceType >(
      0, fluid.getNumberOfParticles(), particleLoop, TNL::Plus() );
   if( removed > 0 ) {
      fluid.setNumberOfParticlesToRemove( removed );
      fluid.searchForNeighbors();
   }
   return removed;
}

}  // namespace TNL::ParticlePositionAdjuster

int
main( int argc, char* argv[] )
{
   using namespace TNL::ParticlePositionAdjuster;
   const TNL::Config::ConfigDescription config = makeConfigDescription();
   if( argc == 2 && std::string( argv[ 1 ] ) == "--help" ) {
      TNL::Config::printUsage( config, argv[ 0 ] );
      return EXIT_SUCCESS;
   }

   try {
      TNL::Config::ParameterContainer parameters;
      if( ! TNL::Config::parseCommandLine( argc, argv, config, parameters ) )
         return EXIT_FAILURE;

      const RealType dp = parameters.getParameter< RealType >( "dp" );
      if( ! std::isfinite( dp ) || dp <= 0 )
         throw std::invalid_argument( "--dp must be positive and finite" );

      ParticlesType fluid;
      ParticlesType boundary;
      readParticleFile( parameters.getParameter< std::string >( "fluid" ), fluid );
      readParticleFile( parameters.getParameter< std::string >( "boundary" ), boundary );
      const IndexType removed = removeParticlesCloseToBoundary( fluid, boundary, dp );
      const std::string outputFileName = parameters.getParameter< std::string >( "out" );
      saveParticleFile( fluid, outputFileName );

      std::cout << "Removed fluid particles: " << removed << '\n'
                << "Remaining fluid particles: " << fluid.getNumberOfParticles() << '\n'
                << "Output VTK: " << outputFileName << '\n';
      return EXIT_SUCCESS;
   }
   catch( const std::exception& error ) {
      std::cerr << "Particle position adjustment failed: " << error.what() << '\n';
      return EXIT_FAILURE;
   }
}
