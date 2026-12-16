// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include "Components.h"
#include "VerletScheme.h"
#include <TNL/Matrices/StaticMatrix.h>

#include <SPH/SPHTraits.h>
#include <SPH/Models/WCSPH_DBC/BoundaryConditionsTypes.h>
#include <SPH/Models/WCSPH_DBC/OpenBoundaryConfig.h>
#include <SPH/Models/WCSPH_DBC/OpenBoundaryConditions.h>
#include <SPH/Models/WCSPH_DBC/Variables.h>
/**
 * Modules used as default.
 **/
#include <SPH/Models/EquationOfState.h>
#include <SPH/Models/DiffusiveTerms.h>
#include <SPH/Models/ViscousTerms.h>
#include <SPH/Models/WCSPH_DBC/Control.h>

namespace TNL::SPH {

template< typename Particles, typename ModelConfig >
class WCSPH_DBC
{
public:
   using Model = WCSPH_DBC< Particles, ModelConfig >;
   using ModelParams = WCSPH_DBCConfig< ModelConfig >;
   using ParticlesType = Particles;
   using ModelConfigType = ModelConfig;
   using SPHConfig = typename ModelConfig::SPHConfig;
   using DeviceType = typename SPHConfig::DeviceType;

   using SPHTraitsType = SPHFluidTraits< SPHConfig >;
   using LocalIndexType = typename SPHTraitsType::LocalIndexType;
   using GlobalIndexType = typename SPHTraitsType::GlobalIndexType;
   using CoordinatesType = typename SPHTraitsType::CoordinatesType;
   using RealType = typename SPHTraitsType::RealType;
   using VectorType = typename SPHTraitsType::VectorType;

   using FluidVariables = FluidVariables< SPHConfig >;
   using BoundaryVariables = BoundaryVariables< ModelConfig >;
   using OpenBoundaryVariables = FluidVariables< SPHConfig >; //FIXME: Empty doesn't work since open bc are no constexpr anymore

   using IntegrationSchemeType = WCSPH_DBC_perf_hunting::VerletScheme< SPHConfig >;
   using IntegrationSchemeVariables = typename IntegrationSchemeType::IntegrationSchemeVariablesType;
   using KernelFunction = WCSPH_DBC_perf_hunting::WendlandKernel< SPHConfig >;
   using DiffusiveTerm = WCSPH_DBC_perf_hunting::MolteniDiffusiveTerm< SPHConfig >;
   using ViscousTerm = WCSPH_DBC_perf_hunting::ArtificialViscosity< SPHConfig >;
   using EOS = WCSPH_DBC_perf_hunting::TaitLinearizedWeaklyCompressibleEOS< SPHConfig >;

   using OpenBoundaryConfig = NoOpenBC< SPHConfig >;
   using OpenBoundaryModel = Empty< SPHConfig >;

   /**
    * Constructor.
    */
   WCSPH_DBC() = default;

   /**
    * Print model identifier.
    */
   static std::string
   writeModelType()
   {
      return "TNL::SPH::WCSPH_DBC-Performance-hunting";
   }

   /**
    * Compute pressure from density.
    */
   template<
      typename EquationOfState = EquationsOfState::TaitWeaklyCompressibleEOS< SPHConfig >,
      typename PhysicalObjectPointer >
   void
   computePressureFromDensity( PhysicalObjectPointer& physicalObject, ModelParams& modelParams );

   /**
    * Function to realize fluid-fluid and fluid-boundary interaction.
    */
   template< typename FluidPointer, typename BoundaryPointer >
   void
   interaction( FluidPointer& fluid, BoundaryPointer& boundary, ModelParams& modelParams );

   /**
    * Function to realize boundary conditions for solid wall.
    * Realized by Dynamic Boundary Conditions (DBC) - Crespo et. 2007
    */
   template< typename FluidPointer, typename BoundaryPointer >
   void
   updateSolidBoundary( FluidPointer& fluid, BoundaryPointer& boundary, ModelParams& modelParams );


   template< typename FluidPointer, typename BoundaryPointer >
   void
   initializeInteraction( FluidPointer& fluid, BoundaryPointer& boundary, ModelParams& modelParams )
   {}

   template< typename FluidPointer, typename BoundaryPointer >
   void
   finalizeInteraction( FluidPointer& fluid, BoundaryPointer& boundary, ModelParams& modelParams );
   {}

   template< typename FluidPointer, typename BoundaryPointer >
   void
   initializeBoundaryInteraction( FluidPointer& fluid, BoundaryPointer& boundary, ModelParams& modelParams )
   {}

   template< typename FluidPointer, typename BoundaryPointer >
   void
   finalizeBoundaryInteraction( FluidPointer& fluid, BoundaryPointer& boundary, ModelParams& modelParams );
   {}

};

}  // namespace TNL::SPH

#include <SPH/Models/WCSPH_DBC/Interactions.hpp>

