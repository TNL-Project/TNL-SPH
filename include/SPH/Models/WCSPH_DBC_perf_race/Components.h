#pragma once

#include <SPH/SPHTraits.h>

namespace TNL::SPH {
namespace WCSPH_DBC_perf_hunting {

template< typename SPHCaseConfig >
class MolteniDiffusiveTerm
{
public:
   using SPHTraitsType = SPHFluidTraits< SPHCaseConfig >;
   using RealType = typename SPHCaseConfig::RealType;
   using VectorType = typename SPHTraitsType::VectorType;

   struct ParamsType
   {
      template< typename SPHState >
      __cuda_callable__
      ParamsType( SPHState sphState )
      : coefDT( ( 2.f ) * sphState.h * sphState.delta * sphState.speedOfSound ),
        preventZero( sphState.h * sphState.h * sphState.eps )
      {}

      const RealType coefDT;
      const RealType preventZero;
   };

   // formulation used in our standard models
   __cuda_callable__
   static RealType
   Psi( const RealType& rhoI, const RealType& rhoJ, const VectorType& r_ij, const RealType& drs, const ParamsType& params )
   {
      return params.coefDT * ( rhoJ - rhoI ) / ( drs * drs + params.preventZero );
   }

   __cuda_callable__
   static RealType
   PsiWithInverseDenominator(
      const RealType& rhoI,
      const RealType& rhoJ,
      const RealType& inverseDenominator,
      const ParamsType& params )
   {
      return params.coefDT * ( rhoJ - rhoI ) * inverseDenominator;
   }
};

template< typename SPHCaseConfig >
class ArtificialViscosity
{
public:
   using RealType = typename SPHCaseConfig::RealType;

   struct ParamsType
   {
      template< typename SPHState >
      __cuda_callable__
      ParamsType( SPHState sphState )
      : h( sphState.h ),
        coefAV( ( -2.f ) * sphState.alpha * sphState.speedOfSound ),
        preventZero( sphState.h * sphState.h * sphState.eps )
      {}

      const RealType h;
      const RealType coefAV;
      const RealType preventZero;
   };

   // formulation used in our standard models
   __cuda_callable__
   static RealType
   Pi( const RealType& rhoI, const RealType& rhoJ, const RealType& drs, const RealType& drdv, const ParamsType& params )
   {
      const RealType mu = params.h * drdv / ( drs * drs + params.preventZero );
      return ( drdv < 0.f ) ? ( params.coefAV * mu / ( rhoI + rhoJ ) ) : ( 0.f );
   }

   __cuda_callable__
   static RealType
   PiWithInverseDenominator(
      const RealType& rhoI,
      const RealType& rhoJ,
      const RealType& drdv,
      const RealType& inverseDenominator,
      const ParamsType& params )
   {
      if( ! ( drdv < 0.f ) )
         return 0.f;
      const RealType mu = params.h * drdv * inverseDenominator;
      return params.coefAV * mu / ( rhoI + rhoJ );
   }
};

template< typename SPHCaseConfig >
class TaitLinearizedWeaklyCompressibleEOS
{
public:
   using RealType = typename SPHCaseConfig::RealType;  //fix this

   struct ParamsType
   {
      template< typename SPHState >
      __cuda_callable__
      ParamsType( SPHState sphState )
      : rho0( sphState.rho0 ),
        c0( sphState.speedOfSound ),
        p0( sphState.p0 )
      {}

      const RealType rho0;
      const RealType c0;
      const RealType p0;
   };

   __cuda_callable__
   static RealType
   DensityToPressure( const RealType& rho, const ParamsType& params )
   {
      const RealType c0 = params.c0;
      const RealType rho0 = params.rho0;
      const RealType p0 = params.p0;
      return c0 * c0 * ( rho - rho0 ) + p0;
   }

   __cuda_callable__
   static RealType
   pressureToDensity( const RealType& p, const ParamsType& params )
   {
      const RealType c0 = params.c0;
      const RealType rho0 = params.rho0;
      const RealType p0 = params.p0;
      return ( p - p0 ) / ( c0 * c0 ) + rho0;
   }
};

}  //namespace DiffusiveTerms
}  // namespace TNL::SPH

