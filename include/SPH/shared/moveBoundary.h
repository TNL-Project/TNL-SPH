// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

// Public helper - kept intentionally; may be unused inside the library.

#include <cstdio>
#include <cstdlib>

#include <SPH/SPHTraits.h>

namespace TNL::SPH {
namespace features {

template< typename VectorType >
struct RigidMotionState
{
   VectorType absoluteRotation;
   VectorType angularVelocity;
   VectorType translation;
   VectorType translationalVelocity;
};

template< typename Boundary >
class Motion
{
public:
   using DeviceType = typename Boundary::DeviceType;
   using BoundaryPointer = Pointers::SharedPointer< Boundary, DeviceType >;

   using TraitsType = TNL::SPH::SPHFluidTraits< typename SPHDefs::SPHConfig >;
   using RealType = typename TraitsType::RealType;
   using VectorType = typename TraitsType::VectorType;
   using VectorArrayType = typename TraitsType::VectorArrayType;
   using MatrixType = typename TraitsType::MatrixType;

   Motion() = default;
   Motion( BoundaryPointer& boundary )
   {
      init( boundary );
   }

   void
   init( BoundaryPointer& boundary )
   {
      referencePoints.setSize( boundary->getPoints().getSize() );
      referenceNormals.setSize( boundary->getPoints().getSize() );
      referencePointsSwap.setSize( boundary->getPoints().getSize() );
      referenceNormalsSwap.setSize( boundary->getPoints().getSize() );

      const auto r_view = boundary->getPoints().getConstView();
      const auto n_view = boundary->getVariables()->n.getConstView();
      auto referencePoints_view = referencePoints.getView();
      auto referenceNormals_view = referenceNormals.getView();

      auto storeReference = [ = ] __cuda_callable__( int i ) mutable
      {
         referencePoints_view[ i ] = r_view[ i ];
         referenceNormals_view[ i ] = n_view[ i ];
      };
      boundary->getParticles()->forAll( storeReference );
   }

   // Call exactly once after each live-particle permutation, before the next move.
   void
   synchronizeReferenceOrder( BoundaryPointer& boundary )
   {
      boundary->getParticles()->reorderArray( referencePoints, referencePointsSwap );
      boundary->getParticles()->reorderArray( referenceNormals, referenceNormalsSwap );
   }

   void
   transform( BoundaryPointer& boundary, const RigidMotionState< VectorType >& state )
   {
      // Absolute angles define orientation independently of angular and translational velocities.
      const RealType sx = sin( state.absoluteRotation.x() );
      const RealType cx = cos( state.absoluteRotation.x() );
      const RealType sy = sin( state.absoluteRotation.y() );
      const RealType cy = cos( state.absoluteRotation.y() );
      const RealType sz = sin( state.absoluteRotation.z() );
      const RealType cz = cos( state.absoluteRotation.z() );
      const MatrixType rotMatrix = { ( cz * cy ),
                                     cz * sy * sx - sz * cx,
                                     cz * sy * cx + sz * sx,
                                     sz * cy,
                                     sz * sy * sx + cz * cx,
                                     sz * sy * cx - cz * sx,
                                     -sy,
                                     cy * sx,
                                     ( cy * cx ) };

      auto r_view = boundary->getPoints().getView();
      auto v_view = boundary->getVariables()->v.getView();
      auto n_view = boundary->getVariables()->n.getView();
      const auto marker_view = boundary->getVariables()->marker.getConstView();
      const auto referencePoints_view = referencePoints.getConstView();
      const auto referenceNormals_view = referenceNormals.getConstView();

      auto rotate = [ = ] __cuda_callable__( int i ) mutable
      {
         if( marker_view[ i ] == movingBoundary ) {
            const VectorType r_rotated = rotMatrix * referencePoints_view[ i ];
            const VectorType r_new = r_rotated + state.translation;
            r_view[ i ] = r_new;
            const VectorType n_new = rotMatrix * referenceNormals_view[ i ];
            n_view[ i ] = n_new;
            v_view[ i ] = state.translationalVelocity + VectorProduct( state.angularVelocity, r_rotated );
         }
      };
      boundary->getParticles()->forAll( rotate );
   }

   void
   move( BoundaryPointer& boundary, const RigidMotionState< VectorType >& state )
   {
      transform( boundary, state );
   }

protected:
   VectorArrayType referencePoints;
   VectorArrayType referenceNormals;
   VectorArrayType referencePointsSwap;
   VectorArrayType referenceNormalsSwap;
};

}  //namespace features
}  // namespace TNL::SPH
