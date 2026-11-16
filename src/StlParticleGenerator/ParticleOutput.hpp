// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include "ParticleOutput.h"

#include <atomic>
#include <cerrno>
#include <cfloat>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <system_error>

#include <fcntl.h>
#include <unistd.h>

#include <TNL/Algorithms/reduce.h>
#include <TNL/Particles/Writers/VTKWriter.h>

namespace TNL::StlParticleGenerator {

namespace detail {

class TemporaryParticleOutput
{
public:
   explicit TemporaryParticleOutput( const std::filesystem::path& destination )
   {
      const std::filesystem::path parent = destination.parent_path().empty() ? std::filesystem::path( "." )
                                                                             : destination.parent_path();
      static std::atomic< unsigned long long > sequence{ 0 };
      for( int attempt = 0; attempt < 128; ++attempt ) {
         const unsigned long long suffix = sequence.fetch_add( 1, std::memory_order_relaxed );
         path = parent / ( "." + destination.filename().string() + ".tmp." + std::to_string( getpid() ) + "."
                           + std::to_string( suffix ) );
         descriptor = ::open( path.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC, 0666 );
         if( descriptor >= 0 )
            return;
         const int openError = errno;
         if( openError != EEXIST )
            throw std::runtime_error( "Cannot open temporary particle VTK output for '" + destination.string()
                                      + "': " + std::error_code( openError, std::generic_category() ).message() );
      }
      path.clear();
      throw std::runtime_error( "Cannot create a unique temporary particle VTK output for '" + destination.string()
                                + "'" );
   }

   TemporaryParticleOutput( const TemporaryParticleOutput& ) = delete;
   TemporaryParticleOutput& operator=( const TemporaryParticleOutput& ) = delete;

   ~TemporaryParticleOutput()
   {
      if( descriptor >= 0 )
         (void) ::close( descriptor );
      if( ! path.empty() ) {
         std::error_code error;
         (void) std::filesystem::remove( path, error );
      }
   }

   std::ofstream
   openStream()
   {
      // Use the reserved inode so no pathname substitution can redirect the stream to an unrelated file.
      std::ofstream stream( "/proc/self/fd/" + std::to_string( descriptor ),
                            std::ios::out | std::ios::binary | std::ios::trunc );
      if( ! stream.is_open() || stream.fail() )
         throw std::runtime_error( "Cannot open stream for temporary particle VTK output '" + path.string() + "'" );
      const int closeResult = ::close( descriptor );
      const int closeError = closeResult == 0 ? 0 : errno;
      descriptor = -1;
      if( closeResult != 0 )
         throw std::runtime_error( "Cannot close reservation for temporary particle VTK output '" + path.string()
                                   + "': " + std::error_code( closeError, std::generic_category() ).message() );
      return stream;
   }

   void
   commit( const std::filesystem::path& destination )
   {
      std::error_code error;
      std::filesystem::rename( path, destination, error );
      if( error )
         throw std::runtime_error( "Cannot replace particle VTK output '" + destination.string()
                                   + "' with temporary output '" + path.string() + "': " + error.message() );
      path.clear();
   }

private:
   std::filesystem::path path;
   int descriptor = -1;
};

}  // namespace detail

inline ParticleGenerationStats
createCartesianParticles( const LatticeGeometry& lattice, const DeviceMaskArray& keepMask, ParticleSystem& particles )
{
   const Index totalPointCount = lattice.totalPointCount;
   if( keepMask.getSize() != totalPointCount )
      throw std::invalid_argument( "Invalid particle keep mask: size must equal the lattice point count" );

   const auto maskView = keepMask.getConstView();
   const Index invalidMaskValues = TNL::Algorithms::reduce< Device >(
      0, totalPointCount,
      [ = ] __cuda_callable__( Index i ) -> Index { return maskView[ i ] <= 1 ? 0 : 1; }, TNL::Plus() );
   if( invalidMaskValues != 0 )
      throw std::invalid_argument( "Invalid particle keep mask: values must be exactly 0 (reject) or 1 (keep)" );

   particles.setSize( totalPointCount );
   particles.setNumberOfParticles( totalPointCount );
   particles.setNumberOfParticlesToRemove( 0 );
   const ParticleSystem::PointType origin{ static_cast< float >( lattice.origin[ 0 ] ),
                                          static_cast< float >( lattice.origin[ 1 ] ),
                                          static_cast< float >( lattice.origin[ 2 ] ) };
   const ParticleSystem::CoordinatesType dimensions{ lattice.dimensions[ 0 ], lattice.dimensions[ 1 ],
                                                     lattice.dimensions[ 2 ] };
   particles.setSearchRadius( static_cast< float >( lattice.spacing ) );
   particles.setDimensions( dimensions );
   particles.setOrigin( origin );

   auto pointView = particles.getPoints().getView();
   particles.forAll( [ = ] __cuda_callable__( Index linear ) mutable {
      const CellIndices indices = lattice.cellIndices( linear );
      pointView[ linear ] = ParticleSystem::PointType{ static_cast< float >( lattice.center( 0, indices.i ) ),
                                                       static_cast< float >( lattice.center( 1, indices.j ) ),
                                                       static_cast< float >( lattice.center( 2, indices.k ) ) };
   } );

   const Index rejectedPointCount = TNL::Algorithms::reduce< Device >(
      0, totalPointCount,
      [ = ] __cuda_callable__( Index i ) mutable -> Index {
         // An existing sentinel must not be counted or removed twice.
         if( pointView[ i ][ 0 ] == FLT_MAX )
            return 0;
         if( maskView[ i ] == 1 )
            return 0;
         pointView[ i ][ 0 ] = FLT_MAX;
         return 1;
      },
      TNL::Plus() );

   const Index currentRemovalCount = particles.getNumberOfParticlesToRemove();
   if( rejectedPointCount < 0 || currentRemovalCount < 0 || rejectedPointCount > totalPointCount - currentRemovalCount )
      throw std::logic_error( "Particle removal count would underflow the active particle count" );
   particles.setNumberOfParticlesToRemove( currentRemovalCount + rejectedPointCount );
   particles.searchForNeighbors();

   const Index retainedPointCount = particles.getNumberOfParticles();
   const Index expectedRetainedCount = totalPointCount - currentRemovalCount - rejectedPointCount;
   if( retainedPointCount < 0 || retainedPointCount != expectedRetainedCount )
      throw std::logic_error( "TNL particle compaction returned an inconsistent active count" );
   return { totalPointCount, rejectedPointCount, retainedPointCount };
}

inline void
writeParticlesVTK( const ParticleSystem& particles, const std::string& filename )
{
   const std::filesystem::path destination( filename );
   std::error_code statusError;
   const bool destinationExists = std::filesystem::exists( destination, statusError );
   if( statusError )
      throw std::runtime_error( "Cannot inspect particle VTK output '" + filename + "': " + statusError.message() );
   if( destinationExists && ! std::filesystem::is_regular_file( destination ) )
      throw std::runtime_error( "Cannot replace non-regular particle VTK output '" + filename + "'" );

   detail::TemporaryParticleOutput temporary( destination );
   std::ofstream outputFile = temporary.openStream();
   {
      TNL::Particles::Writers::VTKWriter< ParticleSystem > writer( outputFile,
                                                                  TNL::Particles::VTK::FileFormat::binary );
      writer.writeParticles( particles );
      outputFile.flush();
      if( outputFile.fail() )
         throw std::runtime_error( "Cannot write particle VTK output to temporary file for '" + filename + "'" );
   }
   outputFile.close();
   if( outputFile.fail() )
      throw std::runtime_error( "Cannot close temporary particle VTK output for '" + filename + "'" );
   temporary.commit( destination );
}

}  // namespace TNL::StlParticleGenerator
