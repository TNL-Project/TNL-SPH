// SPDX-FileComment: This file is part of TNL-SPH (https://gitlab.com/tnl-project/tnl-sph)
// SPDX-License-Identifier: MIT

#pragma once

#include <complex>
#include <limits>

#include <SPH/Models/EquationOfState.h>
#include <SPH/Models/DiffusiveTerms.h>
#include <SPH/Models/ViscousTerms.h>
#include <SPH/Kernels.h>
#include <SPH/Models/WCSPH_DBC/IntegrationSchemes/VerletScheme.h>
#include <SPH/Models/WCSPH_DBC/BoundaryConditionsTypes.h>
#include <SPH/SPHTraits.h>
#include <SPH/TimeStep.h>
#include <SPH/Models/WCSPH_DBC/OpenBoundaryConfig.h>

#include <SPH/ParseConfigFile.h>

namespace TNL::SPH {

/**
 * \brief Class used to store core parameters of SPH scheme.
 */
template< typename SPHDefs >
class WCSPH_DBCConfig
{
public:
   using SPHConfig = typename SPHDefs::SPHConfig;
   using SPHTraitsType = SPHFluidTraits< SPHConfig >;
   using RealType = typename SPHTraitsType::RealType;
   using VectorType = typename SPHTraitsType::VectorType;

   static void
   configSetupModel( TNL::Config::ConfigDescription& config )
   {
      config.addDelimiter( "WCSPH-DBC model parameters" );
      config.addEntry< double >( "dp", "Initial particle distance.", 0 );
      config.addEntry< double >( "h", "SPH method smoothing lentgh.", 0 );
      config.addEntry< double >( "mass", "Mass of particle, constant for all particles.", 0 );
      config.addEntry< double >( "delta", "Coefficient of artificial delta-WCSPH diffusive term.", 0 );
      config.addEntry< double >( "alpha", "Coefficient of artificial viscous term.", 0 );
      config.addEntry< double >( "dynamicViscosity", "Dynamic viscosity coefficient.", 0 );
      config.addEntry< double >( "speedOfSound", "Numerical speed of sound.", 0 );
      config.addEntry< double >( "rho0", "Referential density of the medium.", 0 );
      config.addEntry< double >( "p0", "Background pressure.", 0 );
      config.addEntry< double >( "initialTimeStep", "Initial time step.", 0 );
      config.addEntry< double >( "CFL", "CFL number.", 0 );
      config.addEntry< double >( "minimalTimeStep", "Minimal allowed time step.", 0 );
      config.addEntry< double >( "externalForce-x", "External bulk forces.", 0 );
      config.addEntry< double >( "externalForce-y", "External bulk forces.", 0 );
      config.addEntry< double >( "externalForce-z", "External bulk forces.", 0 );
      config.addEntry< double >( "eps", "Coefficient to prevent denominator from zero.", 0 );
      config.addEntry< double >( "mdbcExtrapolationDetTreshold", "Coefficient to set trashold of MDBC determinant.", 1e-3 );
   }

   void
   init( TNL::Config::ParameterContainer& parameters )
   {
      h = parameters.getParameter< double >( "h" );
      dp = parameters.getParameter< double >( "dp" );
      mass = parameters.getParameter< double >( "mass" );
      delta = parameters.getParameter< double >( "delta" );
      alpha = parameters.getParameter< double >( "alpha" );
      dynamicViscosity = parameters.getParameter< double >( "dynamicViscosity" );
      speedOfSound = parameters.getParameter< double >( "speedOfSound" );
      rho0 = parameters.getParameter< double >( "rho0" );
      p0 = parameters.getParameter< double >( "p0" );
      dtInit = parameters.getParameter< double >( "initialTimeStep" );
      cfl = parameters.getParameter< double >( "CFL" );
      dtMin = parameters.getParameter< double >( "minimalTimeStep" );
      eps = parameters.getParameter< double >( "eps" );
      gravity = getXyzCamelCase< VectorType >( parameters, "externalForce" );
      mdbcExtrapolationDetTreshold = parameters.getParameter< double >( "mdbcExtrapolationDetTreshold" );

      coefB = speedOfSound * speedOfSound * rho0 / 7.f;
      dtMin = 0.05f * dtInit;
   }

   //dp - initial particle distance [m]
   RealType dp = 0.f;
   //h - smoothing length [m]
   RealType h = 0.f;
   //mass - particle mass [kg]
   RealType mass = 0.f;
   // Define coefficient of diffusive term (DT), [-].
   RealType delta = 0.1f;
   //alpha - parameter of artificial viscosity [-]
   RealType alpha = 0.02f;
   //speedOfSound - numerical speed of sound used in the SPH calculations [m/s]
   RealType speedOfSound = 0.f;
   //coefB - coefficient of the Tait equation of state coefB = c^2 * rho0 / gamma
   RealType coefB = 0.f;
   //rho0 - referential density of the fluid [kg/m^3]
   RealType rho0 = 0.f;
   //p0 - background pressure [Pa]
   RealType p0 = 0.f;
   //gravity - external forces [m^2 / s].
   VectorType gravity = 0.f;
   //eps - constant to prevent zero in denominator [-].
   RealType eps = 0.001f;

   //Type of time stepping scheme
   using TimeStepping = typename SPHDefs::TimeStepping;
   //dtInit - initial time step [ s ]
   RealType dtInit = 0.f;
   //cfl - CFL number [-];
   RealType cfl = 0.f;
   //dtMin - minimal allowed time step [s];
   RealType dtMin = 0.f;
};

template< typename ModelParams >
void
writePrologModel( TNL::Logger& logger, ModelParams& modelParams )
{
   logger.writeHeader( "TNL::SPH::WCSPH_DBC (delta-WCSPH) model parameters" );
   logger.writeParameter( "Resolution parameters", "" );
   logger.writeParameter( "Initial particle distance (dp):", modelParams.dp, 1 );
   logger.writeParameter( "Smoothing length (h):", modelParams.h, 1 );
   logger.writeParameter( "Spatial resolution (h/dp):", modelParams.h / modelParams.dp, 1 );
   logger.writeParameter( "Particle mass (mass):", modelParams.mass, 1 );
   logger.writeParameter( "Model parameters", "" );
   logger.writeParameter( "Diffusive term:", "TNL::SPH::MolteniDiffusiveTerm", 1 );
   logger.writeParameter( "Diffusive term coefficient (delta):", modelParams.delta, 1 );
   logger.writeParameter( "Viscous term:", "TNL::SPH::ArtificialViscosity", 1 );
   logger.writeParameter( "Artificial vicosity coefficient (alpha):", modelParams.alpha, 1 );
   logger.writeParameter( "Equation of state:", "TNL::SPH::LinearizedTaitWeaklyCompressibleEOS", 1 );
   logger.writeParameter( "Speed of sound (speedOfSound):", modelParams.speedOfSound, 1 );
   logger.writeParameter( "Referentail density (rho0):", modelParams.rho0, 1 );
   logger.writeParameter( "Background pressure (p0):", modelParams.p0, 1 );
   logger.writeParameter( "Boundary condition type", "TNL::SPH::WCSPH_DBC::DBC", 1 );
   logger.writeParameter( "Integration scheme:", "TNL::SPH::WCSPH_DBC::VerletScheme", 1 );
   if constexpr( std::is_same_v< typename ModelParams::TimeStepping, ConstantTimeStep< typename ModelParams::SPHConfig > > ) {
      logger.writeParameter( "Time stepping:", "TNL::SPH::ConstantTimeStep", 1 );
      logger.writeParameter( "Initial time step (dtInit):", modelParams.dtInit, 1 );
   }
   if constexpr( std::is_same_v< typename ModelParams::TimeStepping, VariableTimeStep< typename ModelParams::SPHConfig > > ) {
      logger.writeParameter( "Time stepping:", "TNL::SPH::VariableTimeStep", 1 );
      logger.writeParameter( "Initial time step (dtInit):", modelParams.dtInit, 1 );
      logger.writeParameter( "Minimal time step (dtMin):", modelParams.dtMin, 1 );
      logger.writeParameter( "CFL number (CFL):", modelParams.cfl, 1 );
   }
   logger.writeParameter( "External bulk force:", modelParams.gravity );
}

}  // namespace TNL::SPH

