// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#include <charconv>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include <TNL/Config/ConfigDescription.h>
#include <TNL/Config/ParameterContainer.h>
#include <TNL/Config/parseCommandLine.h>

#include "Geometry.h"
#include "ParticleOutput.h"
#include "RayVoxelizer.h"
#include "RegionFilter.h"
#include "StlReader.h"

namespace TNL::StlParticleGenerator {

struct CliOptions
{
   std::string input;
   std::string output;
   LatticeGeometry lattice{};
   std::optional< Point > seed{};
};

TNL::Config::ConfigDescription
makeConfigDescription()
{
   TNL::Config::ConfigDescription config;
   config.addRequiredEntry< std::string >( "input", "Input binary STL file." );
   config.addRequiredEntry< std::string >( "output", "Output binary legacy VTK particle file." );
   config.addRequiredEntry< Real >( "spacing", "Positive Cartesian particle spacing." );
   config.addRequiredList< Real >( "min", "Requested domain minimum x y z." );
   config.addRequiredList< Real >( "max", "Requested domain maximum x y z." );
   config.addList< Real >( "seed", "Optional seed position x y z for one connected fluid region." );
   return config;
}

Point
readRealTriple( const TNL::Config::ParameterContainer& parameters, const std::string& name )
{
   const std::vector< Real > values = parameters.getParameter< std::vector< Real > >( name );
   if( values.size() != 3 )
      throw std::invalid_argument( "--" + name + " must contain exactly three real values" );
   for( const Real value : values )
      if( ! std::isfinite( value ) )
         throw std::invalid_argument( "--" + name + " values must be finite" );
   return { values[ 0 ], values[ 1 ], values[ 2 ] };
}

bool
isLongOptionToken( const std::string& argument )
{
   return argument.compare( 0, 2, "--" ) == 0;
}

void
validateRealToken( const std::string& token, const std::string& option )
{
   std::string_view value{ token };
   const bool hasLeadingPlus = ! value.empty() && value.front() == '+';
   if( hasLeadingPlus )
      value.remove_prefix( 1 );
   if( value.empty() || ( hasLeadingPlus && ( value.front() == '+' || value.front() == '-' ) ) )
      throw std::invalid_argument( option + " requires a complete real value, not '" + token + "'" );

   Real converted{};
   const char* const end = value.data() + value.size();
   const auto result = std::from_chars( value.data(), end, converted, std::chars_format::general );
   if( result.ec != std::errc{} || result.ptr != end )
      throw std::invalid_argument( option + " requires a complete real value, not '" + token + "'" );
}

void
prevalidateArguments( int argc, char* argv[] )
{
   for( int i = 1; i < argc; ++i ) {
      const std::string argument = argv[ i ];
      if( argument == "--input" || argument == "--output" ) {
         // TNL scalar string options consume the next token even when it starts with '--'.
         if( i + 1 < argc )
            ++i;
         continue;
      }

      const bool isSpacing = argument == "--spacing";
      const bool isList = argument == "--min" || argument == "--max" || argument == "--seed";
      if( ! isSpacing && ! isList )
         continue;

      const int valueBegin = i + 1;
      if( isSpacing ) {
         if( valueBegin >= argc || isLongOptionToken( argv[ valueBegin ] ) )
            throw std::invalid_argument( argument + " requires exactly one real value" );
         validateRealToken( argv[ valueBegin ], argument );
         if( valueBegin + 1 < argc && ! isLongOptionToken( argv[ valueBegin + 1 ] ) )
            throw std::invalid_argument( argument + " has unexpected trailing value '" + std::string( argv[ valueBegin + 1 ] )
                                         + "'" );
         i = valueBegin;
         continue;
      }

      int valueEnd = valueBegin;
      while( valueEnd < argc && ! isLongOptionToken( argv[ valueEnd ] ) )
         ++valueEnd;
      if( valueEnd - valueBegin != 3 )
         throw std::invalid_argument( argument + " must contain exactly three real values" );
      for( int valueIndex = valueBegin; valueIndex < valueEnd; ++valueIndex )
         validateRealToken( argv[ valueIndex ], argument );
      i = valueEnd - 1;
   }
}

bool
parseParameters( int argc, char* argv[], const TNL::Config::ConfigDescription& config,
                  TNL::Config::ParameterContainer& parameters )
{
   // This TNL fork skips the token following a list. A list-free sentinel makes
   // every original following option visible without replacing the real-list parser.
   std::vector< std::string > normalizedArguments{ argv[ 0 ] };
   for( int i = 1; i < argc; ++i ) {
      const std::string argument = argv[ i ];
      normalizedArguments.push_back( argument );
      if( argument != "--min" && argument != "--max" && argument != "--seed" )
         continue;
      while( i + 1 < argc && std::string( argv[ i + 1 ] ).compare( 0, 2, "--" ) != 0 )
         normalizedArguments.emplace_back( argv[ ++i ] );
      if( i + 1 < argc )
         normalizedArguments.emplace_back( "--input" );
   }

   std::vector< char* > pointers;
   pointers.reserve( normalizedArguments.size() );
   for( std::string& argument : normalizedArguments )
      pointers.push_back( argument.data() );
   return TNL::Config::parseCommandLine( static_cast< int >( pointers.size() ), pointers.data(), config, parameters );
}

CliOptions
readCliOptions( const TNL::Config::ParameterContainer& parameters )
{
   CliOptions options;
   options.input = parameters.getParameter< std::string >( "input" );
   options.output = parameters.getParameter< std::string >( "output" );
   if( options.input.empty() )
      throw std::invalid_argument( "--input must not be empty" );
   if( options.output.empty() )
      throw std::invalid_argument( "--output must not be empty" );

   const Real spacing = parameters.getParameter< Real >( "spacing" );
   if( ! std::isfinite( spacing ) || spacing <= 0.0 )
      throw std::invalid_argument( "--spacing must be positive and finite" );
   const Bounds3 bounds{ readRealTriple( parameters, "min" ), readRealTriple( parameters, "max" ) };
   options.lattice = makeLatticeGeometry( bounds, spacing );
   if( parameters.checkParameter( "seed" ) )
      options.seed = readRealTriple( parameters, "seed" );
   return options;
}

}  // namespace TNL::StlParticleGenerator

int
main( int argc, char* argv[] )
{
   using namespace TNL::StlParticleGenerator;
   try {
      const TNL::Config::ConfigDescription config = makeConfigDescription();
      if( argc == 2 && std::string( argv[ 1 ] ) == "--help" ) {
         TNL::Config::printUsage( config, argv[ 0 ] );
         std::cout << "          --help                 Print this command usage and exit.\n";
         return EXIT_SUCCESS;
      }

      prevalidateArguments( argc, argv );
      TNL::Config::ParameterContainer parameters;
      if( ! parseParameters( argc, argv, config, parameters ) ) {
         for( int i = 1; i < argc; ++i )
            if( std::string( argv[ i ] ) == "--help" )
               std::cerr << "--help is supported only as the sole command-line argument\n";
         return EXIT_FAILURE;
      }

      const CliOptions options = readCliOptions( parameters );
      const TriangleMesh mesh = readBinaryStl( options.input );
      const RayCrossings rays = buildRayCrossings( mesh, options.lattice );
      DeviceMaskArray keepMask;
      Dimensions snapped{ 0, 0, 0 };
      if( options.seed ) {
         snapped = snappedSeedIndex( options.lattice, *options.seed );
         keepMask = filterNonSolidRegion( buildNonSolidMask( rays, options.lattice ), options.lattice, options.seed );
      }
      else
         keepMask = buildNonSolidMask( rays, options.lattice );

      ParticleSystem particles;
      const ParticleGenerationStats stats = createCartesianParticles( options.lattice, keepMask, particles );
      writeParticlesVTK( particles, options.output );

      std::cout << "Triangles: " << mesh.triangles.getSize() << '\n'
                << "Grid: " << options.lattice.dimensions[ 0 ] << " x " << options.lattice.dimensions[ 1 ] << " x "
                << options.lattice.dimensions[ 2 ] << '\n'
                << "Seeded: " << ( options.seed ? "yes" : "no" ) << '\n';
      if( options.seed ) {
         const Point& origin = options.lattice.origin;
         const Real spacing = options.lattice.spacing;
         std::cout << "Snapped seed index: " << snapped[ 0 ] << ", " << snapped[ 1 ] << ", " << snapped[ 2 ] << '\n'
                   << "Snapped seed center: " << origin[ 0 ] + snapped[ 0 ] * spacing << ", "
                   << origin[ 1 ] + snapped[ 1 ] * spacing << ", " << origin[ 2 ] + snapped[ 2 ] * spacing << '\n';
      }
      std::cout << "Rejected: " << stats.rejectedPointCount << '\n'
                << "Retained: " << stats.retainedPointCount << '\n'
                << "Output VTK: " << options.output << '\n';
      if( ! options.seed && stats.retainedPointCount == 0 )
         std::cerr << "Warning: zero unseeded particles were retained; wrote a valid empty VTK.\n";
      return EXIT_SUCCESS;
   }
   catch( const std::exception& error ) {
      std::cerr << "StlParticleGenerator generation failed: " << error.what() << '\n';
      return EXIT_FAILURE;
   }
}
