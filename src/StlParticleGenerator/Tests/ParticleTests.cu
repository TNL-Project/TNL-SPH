// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#include <array>
#include <bit>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#include <sys/inotify.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

#include "../ParticleOutput.h"

namespace {

using namespace TNL::StlParticleGenerator;
using TestPoint = std::array< float, 3 >;
namespace fs = std::filesystem;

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

struct VtkPoints
{
   std::uint64_t declaredCount = 0;
   std::vector< TestPoint > values;
};

VtkPoints
readBinaryVTK( const fs::path& filename )
{
   std::ifstream input( filename, std::ios::binary );
   require( input.is_open(), "cannot open generated VTK " + filename.string() );
   const std::vector< char > bytes( ( std::istreambuf_iterator< char >( input ) ), std::istreambuf_iterator< char >() );
   require( ! input.bad(), "cannot read generated VTK " + filename.string() );
   const std::string contents( bytes.begin(), bytes.end() );
   require( contents.starts_with( "# vtk DataFile" ) && contents.find( "\nBINARY\n" ) != std::string::npos,
            filename.string() + ": not a binary legacy VTK" );
   require( contents.find( "POINT_DATA" ) == std::string::npos && contents.find( "SCALARS" ) == std::string::npos
               && contents.find( "VECTORS" ) == std::string::npos,
            filename.string() + ": positions-only output contains particle fields" );

   const std::size_t marker = contents.find( "POINTS " );
   require( marker != std::string::npos, filename.string() + ": missing POINTS declaration" );
   const std::size_t lineEnd = contents.find( '\n', marker );
   require( lineEnd != std::string::npos, filename.string() + ": truncated POINTS header" );
   std::istringstream declaration( contents.substr( marker, lineEnd - marker ) );
   std::string keyword;
   std::string type;
   VtkPoints result;
   declaration >> keyword >> result.declaredCount >> type;
   require( keyword == "POINTS" && type == "float" && declaration && declaration.peek() == std::char_traits< char >::eof(),
            filename.string() + ": malformed or non-float POINTS declaration" );
   const std::size_t payload = lineEnd + 1;
   require( result.declaredCount <= ( contents.size() - payload ) / 12,
            filename.string() + ": truncated or excessive POINTS payload" );
   for( std::uint64_t i = 0; i < result.declaredCount; ++i ) {
      TestPoint point{};
      for( int axis = 0; axis < 3; ++axis ) {
         const std::size_t offset = payload + static_cast< std::size_t >( i * 3 + axis ) * 4;
         const auto* p = reinterpret_cast< const unsigned char* >( contents.data() + offset );
         const std::uint32_t bits = ( std::uint32_t( p[ 0 ] ) << 24 ) | ( std::uint32_t( p[ 1 ] ) << 16 )
                                    | ( std::uint32_t( p[ 2 ] ) << 8 ) | std::uint32_t( p[ 3 ] );
         point[ axis ] = std::bit_cast< float >( bits );
      }
      result.values.push_back( point );
   }
   const std::string suffix = contents.substr( payload + static_cast< std::size_t >( result.declaredCount ) * 12 );
   require( suffix.starts_with( "\nVERTICES " ), filename.string() + ": missing positions section terminator" );
   return result;
}

void
verifyCoordinates( const LatticeGeometry& lattice, const std::vector< TestPoint >& expected, const VtkPoints& actual )
{
   require( actual.declaredCount == expected.size(), "VTK POINTS count differs from independent expected count" );
   require( actual.values.size() == expected.size(), "VTK payload count differs from declaration" );
   std::vector< bool > matched( expected.size(), false );
   for( const TestPoint& point : actual.values ) {
      bool found = false;
      for( int axis = 0; axis < 3; ++axis ) {
         require( std::isfinite( point[ axis ] ) && point[ axis ] != std::numeric_limits< float >::max(),
                  "retained VTK coordinate is non-finite or FLT_MAX" );
         require( point[ axis ] >= lattice.bounds.minimum[ axis ] && point[ axis ] <= lattice.bounds.maximum[ axis ],
                  "retained VTK coordinate is outside lattice bounds" );
      }
      for( std::size_t i = 0; i < expected.size(); ++i )
         if( ! matched[ i ] && point == expected[ i ] ) {
            matched[ i ] = true;
            found = true;
            break;
         }
      require( found, "VTK coordinate is absent from the independent expected set or duplicated" );
   }
}

std::string
floatBits( float value )
{
   std::ostringstream output;
   output << "0x" << std::hex << std::setfill( '0' ) << std::setw( 8 ) << std::bit_cast< std::uint32_t >( value );
   return output.str();
}

LatticeGeometry
makeFusedCenterCounterexample()
{
   constexpr Real spacing = 4.967625350325899e36;
   const LatticeGeometry lattice = makeLatticeGeometry(
      { { 0.0, 0.0, 0.0 }, { 3.427661491724871e38, spacing, spacing } }, spacing );
   require( lattice.dimensions[ 0 ] == 69 && lattice.dimensions[ 1 ] == 1 && lattice.dimensions[ 2 ] == 1
               && lattice.totalPointCount == 69,
            "F2 counterexample must be a 69 x 1 x 1 lattice" );
   require( lattice.origin[ 0 ] == 2.4838126751629495e36 && lattice.origin[ 1 ] == lattice.origin[ 0 ]
               && lattice.origin[ 2 ] == lattice.origin[ 0 ],
            "F2 counterexample origin differs from its exact literal" );
   return lattice;
}

std::vector< TestPoint >
hostPreflightCenters( const LatticeGeometry& lattice )
{
   std::vector< TestPoint > expected;
   for( Index k = 0; k < lattice.dimensions[ 2 ]; ++k )
      for( Index j = 0; j < lattice.dimensions[ 1 ]; ++j )
         for( Index i = 0; i < lattice.dimensions[ 0 ]; ++i )
            expected.push_back( TestPoint{ static_cast< float >( lattice.center( 0, i ) ),
                                           static_cast< float >( lattice.center( 1, j ) ),
                                           static_cast< float >( lattice.center( 2, k ) ) } );
   return expected;
}

void
testDeviceCentersMatchHostPreflight( const LatticeGeometry& lattice, const std::vector< TestPoint >& expected )
{
   DeviceFloatArray deviceCenters( 3 * lattice.totalPointCount );
   auto centerView = deviceCenters.getView();
   TNL::Algorithms::parallelFor< Device >( 0, lattice.totalPointCount, [ = ] __cuda_callable__( Index linear ) mutable {
      const Index xCount = lattice.dimensions[ 0 ];
      const Index planeSize = xCount * lattice.dimensions[ 1 ];
      const Index k = linear / planeSize;
      const Index withinPlane = linear - k * planeSize;
      const Index j = withinPlane / xCount;
      const Index i = withinPlane - j * xCount;
      centerView[ 3 * linear ] = static_cast< float >( lattice.center( 0, i ) );
      centerView[ 3 * linear + 1 ] = static_cast< float >( lattice.center( 1, j ) );
      centerView[ 3 * linear + 2 ] = static_cast< float >( lattice.center( 2, k ) );
   } );
   TNL::Containers::Array< float, TNL::Devices::Host, Index > copiedCenters;
   copiedCenters = deviceCenters;
   require( expected.size() == 69 && std::bit_cast< std::uint32_t >( expected[ 68 ][ 0 ] ) == 0x7f7ffffeU,
            "host literal arithmetic no longer produces the F2 x68 value 0x7f7ffffe" );
   for( Index linear = 0; linear < lattice.totalPointCount; ++linear )
      for( Index axis = 0; axis < 3; ++axis ) {
         const float actual = copiedCenters[ 3 * linear + axis ];
         const float host = expected[ linear ][ axis ];
         require( std::isfinite( host ) && host != std::numeric_limits< float >::max(),
                  "host preflight unexpectedly accepted a non-finite or FLT_MAX counterexample center" );
         require( actual == host,
                  "F2 device-v-host center mismatch before createCartesianParticles: linear="
                     + std::to_string( linear ) + " axis=" + std::to_string( axis ) + " device=" + floatBits( actual )
                     + " host-preflight=" + floatBits( host ) );
      }
   std::cout << "PASS F2 exact 69-center device-v-host preflight: comparisons=207 x68="
             << floatBits( copiedCenters[ 3 * 68 ] ) << '\n';
}

bool
testDeviceCentersBeforeCudaFork( const LatticeGeometry& lattice, const std::vector< TestPoint >& expected )
{
   const pid_t child = ::fork();
   require( child >= 0, "cannot fork isolated F2 center check" );
   if( child == 0 ) {
      try {
         testDeviceCentersMatchHostPreflight( lattice, expected );
      }
      catch( const std::exception& error ) {
         const std::string message = "FAIL: " + std::string( error.what() ) + "\n";
         (void) ::write( STDERR_FILENO, message.data(), message.size() );
         ::_exit( EXIT_FAILURE );
      }
      catch( ... ) {
         const std::string message = "FAIL: non-standard exception in F2 center check\n";
         (void) ::write( STDERR_FILENO, message.data(), message.size() );
         ::_exit( EXIT_FAILURE );
      }
      std::cout.flush();
      ::_exit( EXIT_SUCCESS );
   }
   int status = 0;
   require( ::waitpid( child, &status, 0 ) == child, "cannot wait for isolated F2 center check" );
   return WIFEXITED( status ) && WEXITSTATUS( status ) == EXIT_SUCCESS;
}

const std::vector< TestPoint > allPoints{
   { 0.5f, 0.5f, 0.5f }, { 1.5f, 0.5f, 0.5f }, { 0.5f, 0.5f, 1.5f }, { 1.5f, 0.5f, 1.5f }
};

void
runCase( const std::string& name, const LatticeGeometry& lattice, const std::vector< std::uint8_t >& mask,
         const std::vector< TestPoint >& expected, const fs::path& outputDirectory )
{
   ParticleSystem particles;
   const ParticleGenerationStats stats =
      createCartesianParticles( lattice, DeviceMaskArray( mask ), particles );
   require( stats.allocatedPointCount == lattice.totalPointCount
               && particles.getNumberOfAllocatedParticles() == lattice.totalPointCount,
            name + ": allocated count differs from the lattice total" );
   require( stats.rejectedPointCount == lattice.totalPointCount - static_cast< Index >( expected.size() ),
            name + ": wrong rejected count" );
   require( stats.retainedPointCount == static_cast< Index >( expected.size() )
               && particles.getNumberOfParticles() == static_cast< Index >( expected.size() ),
            name + ": wrong retained count" );
   const fs::path output = outputDirectory / ( name + ".vtk" );
   writeParticlesVTK( particles, output.string() );
   const VtkPoints parsed = readBinaryVTK( output );
   verifyCoordinates( lattice, expected, parsed );
   if( expected.size() < static_cast< std::size_t >( lattice.totalPointCount ) )
      require( parsed.declaredCount != static_cast< std::uint64_t >( stats.allocatedPointCount ),
               name + ": VTK wrote allocated rather than active count" );
   std::cout << "PASS " << name << ": allocated=" << stats.allocatedPointCount
             << " retained=" << stats.retainedPointCount << " rejected=" << stats.rejectedPointCount
             << " VTK_POINTS=" << parsed.declaredCount << '\n';
}

template< typename Exception, typename Callable >
void
expectFailure( const std::string& name, Callable callable )
{
   bool rejected = false;
   try {
      callable();
   }
   catch( const Exception& error ) {
      require( std::string( error.what() ).size() > 0, name + ": empty failure diagnostic" );
      rejected = true;
   }
   require( rejected, name + ": malformed input/output was accepted" );
   std::cout << "PASS reject: " << name << '\n';
}

struct OutputDirectory
{
   fs::path path;
   bool keep = false;
   bool owns = false;
   ~OutputDirectory()
   {
      if( owns && ! keep ) {
         std::error_code error;
         fs::remove_all( path, error );
      }
   }
};

std::string
readFile( const fs::path& path )
{
   std::ifstream input( path, std::ios::binary );
   require( input.is_open(), "cannot read test file " + path.string() );
   std::string contents( ( std::istreambuf_iterator< char >( input ) ), std::istreambuf_iterator< char >() );
   require( ! input.bad(), "cannot finish reading test file " + path.string() );
   return contents;
}

void
writeFile( const fs::path& path, const std::string& contents )
{
   std::ofstream output( path, std::ios::binary | std::ios::trunc );
   require( output.is_open(), "cannot create test file " + path.string() );
   output.write( contents.data(), static_cast< std::streamsize >( contents.size() ) );
   output.close();
   require( ! output.fail(), "cannot write test file " + path.string() );
}

fs::path
makeCaseDirectory( const fs::path& parent, const std::string& name )
{
   const fs::path directory = parent / name;
   require( fs::create_directory( directory ), "cannot create isolated output case " + directory.string() );
   return directory;
}

void
requireOnlyDestination( const fs::path& directory, const fs::path& destination )
{
   std::vector< std::string > entries;
   for( const auto& entry : fs::directory_iterator( directory ) )
      entries.push_back( entry.path().filename().string() );
   require( entries == std::vector< std::string >{ destination.filename().string() },
            "temporary output files survived in " + directory.string() );
}

void
testPostOpenFailurePreservesOutput( const fs::path& parent, const LatticeGeometry& lattice )
{
   const fs::path directory = makeCaseDirectory( parent, "post-open-failure" );
   const fs::path destination = directory / "particles.vtk";
   const std::string original = "existing destination bytes must survive\n";
   writeFile( destination, original );

   const pid_t child = ::fork();
   require( child >= 0, "cannot fork post-open failure test" );
   if( child == 0 ) {
      std::signal( SIGXFSZ, SIG_IGN );
      const rlimit fileLimit{ 64, 64 };
      if( ::setrlimit( RLIMIT_FSIZE, &fileLimit ) != 0 )
         ::_exit( 91 );
      ParticleSystem particles;
      try {
         (void) createCartesianParticles( lattice, DeviceMaskArray( std::vector< std::uint8_t >( 4, 1 ) ), particles );
      }
      catch( ... ) {
         ::_exit( 92 );
      }
      try {
         writeParticlesVTK( particles, destination.string() );
      }
      catch( const std::runtime_error& ) {
         ::_exit( 0 );
      }
      catch( ... ) {
         ::_exit( 93 );
      }
      ::_exit( 94 );
   }
   int status = 0;
   require( ::waitpid( child, &status, 0 ) == child, "cannot wait for post-open failure child" );
   require( WIFEXITED( status ) && WEXITSTATUS( status ) == 0,
            "post-open writer failure did not throw the expected runtime_error; child status=" + std::to_string( status ) );
   require( readFile( destination ) == original, "post-open write failure changed existing destination bytes" );
   requireOnlyDestination( directory, destination );
}

void
testAtomicTemporaryRename( const fs::path& parent, const LatticeGeometry& lattice )
{
   const fs::path directory = makeCaseDirectory( parent, "atomic-rename" );
   const fs::path destination = directory / "particles.vtk";
   writeFile( destination, "stale output\n" );
   const int notifications = ::inotify_init1( IN_NONBLOCK | IN_CLOEXEC );
   require( notifications >= 0, "cannot initialize rename notification watch" );
   require( ::inotify_add_watch( notifications, directory.c_str(), IN_CREATE | IN_MOVED_FROM | IN_MOVED_TO ) >= 0,
            "cannot watch output directory for atomic rename" );

   ParticleSystem particles;
   (void) createCartesianParticles( lattice, DeviceMaskArray( std::vector< std::uint8_t >( 4, 1 ) ), particles );
   writeParticlesVTK( particles, destination.string() );
   verifyCoordinates( lattice, allPoints, readBinaryVTK( destination ) );

   std::array< char, 4096 > buffer{};
   const ssize_t byteCount = ::read( notifications, buffer.data(), buffer.size() );
   require( byteCount >= 0 || errno == EAGAIN, "cannot read rename notifications" );
   bool temporaryCreated = false;
   bool temporaryMoved = false;
   bool destinationMoved = false;
   std::uint32_t fromCookie = 0;
   std::uint32_t toCookie = 0;
   std::string createdName;
   std::string movedName;
   for( ssize_t offset = 0; offset < byteCount; ) {
      const auto* event = reinterpret_cast< const inotify_event* >( buffer.data() + offset );
      const std::string name = event->len > 0 ? event->name : "";
      if( ( event->mask & IN_CREATE ) != 0 && ( event->mask & IN_ISDIR ) == 0 ) {
         temporaryCreated = true;
         createdName = name;
      }
      if( ( event->mask & IN_MOVED_FROM ) != 0 ) {
         temporaryMoved = true;
         movedName = name;
         fromCookie = event->cookie;
      }
      if( ( event->mask & IN_MOVED_TO ) != 0 && name == destination.filename().string() ) {
         destinationMoved = true;
         toCookie = event->cookie;
      }
      offset += static_cast< ssize_t >( sizeof( inotify_event ) + event->len );
   }
   ::close( notifications );
   require( temporaryCreated && temporaryMoved && destinationMoved && createdName == movedName
               && movedName != destination.filename().string() && fromCookie != 0 && fromCookie == toCookie,
            "successful VTK output was not created as a temporary regular file and atomically renamed" );
   requireOnlyDestination( directory, destination );
}

void
testFloatMaximumMasksRejectedBeforeAllocation()
{
   const Real maximum = static_cast< Real >( std::numeric_limits< float >::max() );
   const Bounds3 bounds{ { maximum / 2.0, 0.0, 0.0 }, { 3.0 * maximum / 2.0, maximum, maximum } };
   std::string acceptedMasks;
   for( const std::uint8_t maskValue : std::array< std::uint8_t, 2 >{ 0, 1 } ) {
      ParticleSystem particles;
      try {
         // Do not execute the known-invalid path if the old construction check accepts it.
         (void) makeLatticeGeometry( bounds, maximum );
         acceptedMasks += maskValue == 0 ? "all-reject " : "all-keep ";
      }
      catch( const std::invalid_argument& error ) {
         require( std::string( error.what() ).find( "FLT_MAX" ) != std::string::npos,
                  "FLT_MAX center rejection lacks a clear diagnostic" );
         require( particles.getNumberOfAllocatedParticles() == 0 && particles.getNumberOfParticles() == 0
                     && particles.getNumberOfParticlesToRemove() == 0,
                  "FLT_MAX center reached TNL allocation/compaction state" );
      }
   }
   require( acceptedMasks.empty(), "FLT_MAX center was accepted for masks: " + acceptedMasks );
}

template< typename Callable >
void
recordRegression( std::vector< std::string >& failures, const std::string& name, Callable callable )
{
   try {
      callable();
      std::cout << "PASS regression: " << name << '\n';
   }
   catch( const std::exception& error ) {
      failures.push_back( name + ": " + error.what() );
      std::cerr << "FAIL regression: " << failures.back() << '\n';
   }
}

}  // namespace

int
main( int argc, char** argv )
{
   try {
      require( argc <= 3 && ( argc < 3 || std::string( argv[ 2 ] ) == "--keep-output" ),
               "usage: ParticleTests [new-output-directory [--keep-output]]" );
      const LatticeGeometry fusedCenterLattice = makeFusedCenterCounterexample();
      const std::vector< TestPoint > fusedCenterExpected = hostPreflightCenters( fusedCenterLattice );
      if( ! testDeviceCentersBeforeCudaFork( fusedCenterLattice, fusedCenterExpected ) )
         return EXIT_FAILURE;
      OutputDirectory output;
      output.keep = argc == 3;
      if( argc >= 2 ) {
         output.path = fs::absolute( argv[ 1 ] );
         require( ! fs::exists( output.path ), "manual output directory must not already exist: " + output.path.string() );
      }
      else {
         const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
         output.path = "/tmp/opencode/stl-particle-cuda-" + std::to_string( stamp );
      }
      require( fs::create_directories( output.path ), "cannot create output directory " + output.path.string() );
      output.owns = true;
      const LatticeGeometry lattice = makeLatticeGeometry( { { 0.0, 0.0, 0.0 }, { 2.0, 1.0, 2.0 } }, 1.0 );
      require( lattice.dimensions[ 0 ] == 2 && lattice.dimensions[ 1 ] == 1 && lattice.dimensions[ 2 ] == 2
                  && lattice.totalPointCount == 4,
               "test lattice must be 2x1x2" );

      std::vector< std::string > regressionFailures;
      recordRegression( regressionFailures, "post-open failure preserves destination and removes temporary output",
                        [ & ] { testPostOpenFailurePreservesOutput( output.path, lattice ); } );
      recordRegression( regressionFailures, "successful VTK uses one atomic temporary rename",
                        [ & ] { testAtomicTemporaryRename( output.path, lattice ); } );
      recordRegression( regressionFailures, "all-keep/all-reject FLT_MAX centers fail before TNL allocation",
                        testFloatMaximumMasksRejectedBeforeAllocation );
      if( ! regressionFailures.empty() ) {
         std::string message = "new direct regressions failed";
         for( const std::string& failure : regressionFailures )
            message += "\n" + failure;
         throw TestFailure( message );
      }

      runCase( "all-active", lattice, { 1, 1, 1, 1 }, allPoints, output.path );
      runCase( "mixed-active", lattice, { 1, 0, 0, 1 }, { allPoints[ 0 ], allPoints[ 3 ] }, output.path );
      runCase( "one-active", lattice, { 0, 1, 0, 0 }, { allPoints[ 1 ] }, output.path );
      runCase( "zero-active", lattice, { 0, 0, 0, 0 }, {}, output.path );
      runCase( "fused-center-all-keep-69", fusedCenterLattice,
               std::vector< std::uint8_t >( fusedCenterLattice.totalPointCount, 1 ), fusedCenterExpected, output.path );
      runCase( "fused-center-all-reject-0", fusedCenterLattice,
               std::vector< std::uint8_t >( fusedCenterLattice.totalPointCount, 0 ), {}, output.path );
      expectFailure< std::invalid_argument >( "wrong-mask-size", [ & ] {
         ParticleSystem particles;
         (void) createCartesianParticles( lattice, DeviceMaskArray( std::vector< std::uint8_t >{ 1, 0, 1 } ), particles );
      } );
      expectFailure< std::invalid_argument >( "invalid-mask-value", [ & ] {
         ParticleSystem particles;
         (void) createCartesianParticles( lattice, DeviceMaskArray( std::vector< std::uint8_t >{ 1, 2, 0, 1 } ), particles );
      } );
      expectFailure< std::runtime_error >( "unwritable-output", [ & ] {
         ParticleSystem particles;
         (void) createCartesianParticles( lattice, DeviceMaskArray( std::vector< std::uint8_t >( 4, 1 ) ), particles );
         const fs::path missing = output.path / "missing" / "particles.vtk";
         writeParticlesVTK( particles, missing.string() );
         require( ! fs::exists( missing ), "unwritable output unexpectedly exists" );
      } );
      if( fs::exists( "/dev/full" ) ) {
         expectFailure< std::runtime_error >( "write-failure", [ & ] {
            ParticleSystem particles;
            (void) createCartesianParticles( lattice, DeviceMaskArray( std::vector< std::uint8_t >( 4, 1 ) ), particles );
            writeParticlesVTK( particles, "/dev/full" );
         } );
         require( fs::is_character_file( fs::status( "/dev/full" ) ),
                  "transactional failure handling replaced the /dev/full character device" );
      }
      std::cout << "All StlParticleGenerator particle tests passed; outputs=" << output.path
                << ( output.keep ? " (retained)" : " (removed)") << '\n';
   }
   catch( const std::exception& error ) {
      std::cerr << "FAIL: " << error.what() << '\n';
      return EXIT_FAILURE;
   }
   return EXIT_SUCCESS;
}
