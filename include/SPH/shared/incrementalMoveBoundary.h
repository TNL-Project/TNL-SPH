// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include <SPH/shared/moveBoundary.h>

namespace TNL::SPH {
namespace features {

template< typename Boundary >
class IncrementalMotion
{
public:
   using DeviceType = typename Boundary::DeviceType;
   using BoundaryPointer = Pointers::SharedPointer< Boundary, DeviceType >;

   using TraitsType = TNL::SPH::SPHFluidTraits< typename SPHDefs::SPHConfig >;
   using RealType = typename TraitsType::RealType;
   using VectorType = typename TraitsType::VectorType;
   using VectorArrayType = typename TraitsType::VectorArrayType;
   using MatrixType = TNL::Matrices::StaticMatrix< RealType, 3, 3 >;

   IncrementalMotion() = default;
   IncrementalMotion( BoundaryPointer& boundary )
   {
      init( boundary );
   }

   void
   init( BoundaryPointer& )
   {
      currentRotation = { 1., 0., 0.,
                          0., 1., 0.,
                          0., 0., 1. };
      currentAbsoluteRotation = { 0., 0., 0. };
      currentTranslation = { 0., 0., 0. };
   }

   void
   synchronizeReferenceOrder( BoundaryPointer& )
   {}

   void
   transform( BoundaryPointer& boundary, const RigidMotionState< VectorType >& state )
   {
      const RealType sx = sin( state.absoluteRotation.x() );
      const RealType cx = cos( state.absoluteRotation.x() );
      const RealType sy = sin( state.absoluteRotation.y() );
      const RealType cy = cos( state.absoluteRotation.y() );
      const RealType sz = sin( state.absoluteRotation.z() );
      const RealType cz = cos( state.absoluteRotation.z() );
      const MatrixType targetRotation = { ( cz * cy ),
                                          cz * sy * sx - sz * cx,
                                          cz * sy * cx + sz * sx,
                                          sz * cy,
                                          sz * sy * sx + cz * cx,
                                          sz * sy * cx - cz * sx,
                                          -sy,
                                          cy * sx,
                                          ( cy * cx ) };

      const bool poseUnchanged = state.absoluteRotation.x() == currentAbsoluteRotation.x()
                              && state.absoluteRotation.y() == currentAbsoluteRotation.y()
                              && state.absoluteRotation.z() == currentAbsoluteRotation.z()
                              && state.translation.x() == currentTranslation.x()
                              && state.translation.y() == currentTranslation.y()
                              && state.translation.z() == currentTranslation.z();
      const VectorType targetTranslation = state.translation;
      const VectorType targetTranslationalVelocity = state.translationalVelocity;
      const VectorType targetAngularVelocity = state.angularVelocity;
      const auto marker_view = boundary->getVariables()->marker.getConstView();

      if( poseUnchanged ) {
         const auto r_view = boundary->getPoints().getConstView();
         auto v_view = boundary->getVariables()->v.getView();

         auto updateVelocity = [ = ] __cuda_callable__( int i ) mutable
         {
            if( marker_view[ i ] == movingBoundary ) {
               const VectorType leverArm = r_view[ i ] - targetTranslation;
               v_view[ i ] = targetTranslationalVelocity + VectorProduct( targetAngularVelocity, leverArm );
            }
         };
         boundary->getParticles()->forAll( updateVelocity );
         return;
      }

      const MatrixType deltaRotation = targetRotation * TNL::Matrices::transpose( currentRotation );
      const VectorType previousTranslation = currentTranslation;
      auto r_view = boundary->getPoints().getView();
      auto v_view = boundary->getVariables()->v.getView();
      auto n_view = boundary->getVariables()->n.getView();

      auto rotate = [ = ] __cuda_callable__( int i ) mutable
      {
         if( marker_view[ i ] == movingBoundary ) {
            const VectorType relativePosition = r_view[ i ] - previousTranslation;
            const VectorType r_new = deltaRotation * relativePosition + targetTranslation;
            r_view[ i ] = r_new;
            n_view[ i ] = deltaRotation * n_view[ i ];
            const VectorType leverArm = r_new - targetTranslation;
            v_view[ i ] = targetTranslationalVelocity + VectorProduct( targetAngularVelocity, leverArm );
         }
      };
      boundary->getParticles()->forAll( rotate );
      currentRotation = targetRotation;
      currentAbsoluteRotation = state.absoluteRotation;
      currentTranslation = state.translation;
   }

   void
   move( BoundaryPointer& boundary, const RigidMotionState< VectorType >& state )
   {
      transform( boundary, state );
   }

protected:
   MatrixType currentRotation = { 1., 0., 0.,
                                  0., 1., 0.,
                                  0., 0., 1. };
   VectorType currentAbsoluteRotation = { 0., 0., 0. };
   VectorType currentTranslation = { 0., 0., 0. };
};

}  //namespace features
}  // namespace TNL::SPH
