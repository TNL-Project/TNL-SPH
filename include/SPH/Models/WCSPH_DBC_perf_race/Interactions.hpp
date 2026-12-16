// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include <SPH/Models/WCSPH_DBC/Interactions.h>

namespace TNL::SPH {

template< typename Particles, typename ModelConfig >
template< typename FluidPointer, typename BoundaryPointer >
void
WCSPH_DBC< Particles, ModelConfig >::interaction( FluidPointer& fluid, BoundaryPointer& boundary, ModelParams& modelParams )
{
   // searchable objects
   auto searchInFluid = fluid->getParticles()->getSearchToken( fluid->getParticles() );
   auto searchInBound = fluid->getParticles()->getSearchToken( boundary->getParticles() );

   // load constant variables
   const RealType searchRadius = fluid->getParticles()->getSearchRadius();
   const RealType searchRadiusSquared = searchRadius * searchRadius;

   const RealType h = modelParams.h;
   const RealType inverseH = 1.f / h;
   const RealType inverseH2 = inverseH * inverseH;
   const RealType inverseH4 = inverseH2 * inverseH2;
   const RealType kernelNormalization = -0.2611136f * inverseH4 * inverseH;
   const RealType m = modelParams.mass;
   const VectorType gravity = modelParams.gravity;
   typename DiffusiveTerm::ParamsType diffusiveTermsParams( modelParams );
   typename ViscousTerm::ParamsType viscousTermTermsParams( modelParams );
   typename EOS::ParamsType eosParams( modelParams );

   // load variables
   const auto view_points = fluid->getParticles()->getPoints().getConstView();
   const auto view_rho = fluid->getVariables()->rho.getConstView();
   auto view_Drho = fluid->getVariables()->drho.getView();
   const auto view_v = fluid->getVariables()->v.getConstView();
   auto view_a = fluid->getVariables()->a.getView();

   const auto view_points_bound = boundary->getParticles()->getPoints().getConstView();
   const auto view_rho_bound = boundary->getVariables()->rho.getConstView();
   const auto view_v_bound = boundary->getVariables()->v.getConstView();

   auto FluidFluid = [ = ] __cuda_callable__(
                        LocalIndexType i,
                        LocalIndexType j,
                        VectorType & r_i,
                        VectorType & v_i,
                        RealType & rho_i,
                        RealType & p_i,
                        RealType * drho_i,
                        VectorType * a_i ) mutable
   {
      const VectorType r_j = view_points[ j ];
      const VectorType r_ij = r_i - r_j;
      //const RealType drs = l2Norm( r_ij );
      const RealType drsSquared = dot( r_ij, r_ij );
      if( drsSquared <= searchRadiusSquared ) {
         const RealType drs = TNL::sqrt( drsSquared );
         const VectorType v_j = view_v[ j ];
         const RealType rho_j = view_rho[ j ];
         const RealType p_j = EOS::DensityToPressure( rho_j, eosParams );

         /* Interaction: */
         const VectorType v_ij = v_i - v_j;

         const RealType F = KernelFunction::FPrecomputed( drs, inverseH, kernelNormalization );
         const VectorType gradW = r_ij * F;

         const RealType inverseDenominator = 1.f / ( drsSquared + diffusiveTermsParams.preventZero );
         const RealType psi =
            DiffusiveTerm::PsiWithInverseDenominator( rho_i, rho_j, inverseDenominator, diffusiveTermsParams );
         const RealType diffTerm = psi * ( F * drsSquared ) * m / rho_j;
         *drho_i += ( v_ij, gradW ) * m - diffTerm;

         const RealType p_term = ( p_i + p_j ) / ( rho_i * rho_j );
         const RealType visco =
            ViscousTerm::PiWithInverseDenominator( rho_i, rho_j, ( r_ij, v_ij ), inverseDenominator, viscousTermTermsParams );
         *a_i += ( -1.0f ) * ( p_term + visco ) * gradW * m;
      }
   };

   auto FluidBound = [ = ] __cuda_callable__(
                        LocalIndexType i,
                        LocalIndexType j,
                        VectorType & r_i,
                        VectorType & v_i,
                        RealType & rho_i,
                        RealType & p_i,
                        RealType * drho_i,
                        VectorType * a_i ) mutable
   {
      const VectorType r_j = view_points_bound[ j ];
      const VectorType r_ij = r_i - r_j;
      //const RealType drs = l2Norm( r_ij );
      const RealType drsSquared = dot( r_ij, r_ij );
      if( drsSquared <= searchRadiusSquared ) {
         const RealType drs = TNL::sqrt( drsSquared );
         const VectorType v_j = view_v_bound[ j ];
         const RealType rho_j = view_rho_bound[ j ];
         const RealType p_j = EOS::DensityToPressure( rho_j, eosParams );

         /* Interaction: */
         const VectorType v_ij = v_i - v_j;

         const RealType F = KernelFunction::FPrecomputed( drs, inverseH, kernelNormalization );
         const VectorType gradW = r_ij * F;

         const RealType inverseDenominator = 1.f / ( drsSquared + diffusiveTermsParams.preventZero );
         const RealType psi =
            DiffusiveTerm::PsiWithInverseDenominator( rho_i, rho_j, inverseDenominator, diffusiveTermsParams );
         const RealType diffTerm = psi * ( F * drsSquared ) * m / rho_j;
         *drho_i += ( v_ij, gradW ) * m - diffTerm;

         const RealType p_term = ( p_i + p_j ) / ( rho_i * rho_j );
         const RealType visco =
            ViscousTerm::PiWithInverseDenominator( rho_i, rho_j, ( r_ij, v_ij ), inverseDenominator, viscousTermTermsParams );
         *a_i += ( -1.0f ) * ( p_term + visco ) * gradW * m;
      }
   };

   auto particleLoop = [ = ] __cuda_callable__( LocalIndexType i ) mutable
   {
      const VectorType r_i = view_points[ i ];
      const VectorType v_i = view_v[ i ];
      const RealType rho_i = view_rho[ i ];
      const RealType p_i = EOS::DensityToPressure( rho_i, eosParams );
      VectorType a_i = 0.f;
      RealType drho_i = 0.f;

      Particles::NeighborsLoop::exec( i, r_i, searchInFluid, FluidFluid, v_i, rho_i, p_i, &drho_i, &a_i );
      Particles::NeighborsLoopAnotherSet::exec( i, r_i, searchInBound, FluidBound, v_i, rho_i, p_i, &drho_i, &a_i );

      view_Drho[ i ] = drho_i;
      a_i += gravity;
      view_a[ i ] = a_i;
   };
   fluid->getParticles()->forAll( particleLoop );
}

template< typename Particles, typename ModelConfig >
template< typename FluidPointer, typename BoundaryPointer >
void
WCSPH_DBC< Particles, ModelConfig >::updateSolidBoundary(
   FluidPointer& fluid,
   BoundaryPointer& boundary,
   ModelParams& modelParams )
{
   // searchable objects
   auto searchInFluid = boundary->getParticles()->getSearchToken( fluid->getParticles() );

   // load constant variables
   const RealType searchRadius = fluid->getParticles()->getSearchRadius();
   const RealType h = modelParams.h;
   const RealType m = modelParams.mass;
   typename DiffusiveTerm::ParamsType diffusiveTermsParams( modelParams );
   typename EOS::ParamsType eosParams( modelParams );

   // load variables
   const auto view_points = fluid->getParticles()->getPoints().getView();
   const auto view_rho = fluid->getVariables()->rho.getView();
   const auto view_v = fluid->getVariables()->v.getView();

   const auto view_points_bound = boundary->getParticles()->getPoints().getView();
   const auto view_rho_bound = boundary->getVariables()->rho.getView();
   auto view_Drho_bound = boundary->getVariables()->drho.getView();
   const auto view_v_bound = boundary->getVariables()->v.getView();

   auto BoundFluid = [ = ] __cuda_callable__(
                        LocalIndexType i,
                        LocalIndexType j,
                        VectorType & r_i,
                        VectorType & v_i,
                        RealType & rho_i,
                        RealType & p_i,
                        RealType * drho_i ) mutable
   {
      const VectorType r_j = view_points[ j ];
      const VectorType r_ij = r_i - r_j;
      const RealType drs = l2Norm( r_ij );
      if( drs <= searchRadius ) {
         const VectorType v_j = view_v[ j ];
         const RealType rho_j = view_rho[ j ];
         const RealType p_j = EOS::DensityToPressure( rho_j, eosParams );

         /* Interaction */
         const VectorType v_ij = v_i - v_j;

         const RealType F = KernelFunction::F( drs, h );
         const VectorType gradW = r_ij * F;

         const RealType psi = DiffusiveTerm::Psi( rho_i, rho_j, r_ij, drs, diffusiveTermsParams );
         const RealType diffTerm = psi * ( r_ij, gradW ) * m / rho_j;
         *drho_i += ( v_ij, gradW ) * m * ( rho_i / rho_j );  //- diffTerm;
      }
   };

   auto particleLoopBoundary = [ = ] __cuda_callable__( LocalIndexType i ) mutable
   {
      const VectorType r_i = view_points_bound[ i ];
      const VectorType v_i = view_v_bound[ i ];
      const RealType rho_i = view_rho_bound[ i ];
      const RealType p_i = EOS::DensityToPressure( rho_i, eosParams );

      RealType drho_i = 0.f;
      Particles::NeighborsLoopAnotherSet::exec( i, r_i, searchInFluid, BoundFluid, v_i, rho_i, p_i, &drho_i );
      view_Drho_bound[ i ] = drho_i;
   };
   boundary->getParticles()->forAll( particleLoopBoundary );
}

template< typename Particles, typename ModelConfig >
template< typename EquationOfState, typename PhysicalObjectPointer >
void
WCSPH_DBC< Particles, ModelConfig >::computePressureFromDensity(
   PhysicalObjectPointer& physicalObject,
   ModelParams& modelParams )
{
   auto view_rho = physicalObject->getVariables()->rho.getView();
   auto view_p = physicalObject->getVariables()->p.getView();
   typename EquationOfState::ParamsType eosParams( modelParams );

   auto evalPressure = [ = ] __cuda_callable__( int i ) mutable
   {
      view_p[ i ] = EquationOfState::DensityToPressure( view_rho[ i ], eosParams );
   };
   physicalObject->getParticles()->forAll( evalPressure );
}

}  // namespace TNL::SPH
