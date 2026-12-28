#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>

#include <TNL/Algorithms/Segments/Ellpack.h>
#include <TNL/Devices/Host.h>
#include <TNL/Particles/CellIndexer.h>
#include <TNL/Particles/ParticlesCellList.h>
#include <TNL/Pointers/SharedPointer.h>

#include <SPH/Fluid.h>
#include <SPH/Kernels.h>
#include <SPH/OpenBoundaryBuffers.h>
#include <SPH/Models/BoundaryViscousTerms.h>
#include <SPH/Models/DiffusiveTerms.h>
#include <SPH/Models/EquationOfState.h>
#include <SPH/Models/PressureGradient.h>
#include <SPH/Models/ViscousTerms.h>
#include <SPH/Models/WCSPH_BI/BoundaryConditionsTypes.h>
#include <SPH/Models/WCSPH_BI/IntegrationSchemes/VerletScheme.h>
#include <SPH/Models/WCSPH_BI/Interactions.h>
#include <SPH/TimeStep.h>

namespace {

using Device = TNL::Devices::Host;

template< int Dimension >
class ParticlesConfig
{
public:
   using GlobalIndexType = int;
   using LocalIndexType = int;
   using CellIndexType = int;
   using RealType = float;

   static constexpr int spaceDimension = Dimension;
   using UseWithDomainDecomposition = std::true_type;
   using CellIndexerType = TNL::Particles::SimpleCellIndex<
      spaceDimension,
      std::conditional_t< spaceDimension == 2, std::index_sequence< 0, 1 >, std::index_sequence< 0, 1, 2 > > >;
   using NeighborListType = TNL::Algorithms::Segments::Ellpack< Device, int >;
};

template< int Dimension >
class CaseConfig
{
public:
   using SPHConfig = CaseConfig;
   using DeviceType = Device;
   using GlobalIndexType = int;
   using LocalIndexType = int;
   using CellIndexType = int;
   using RealType = float;

   static constexpr int spaceDimension = Dimension;
};

template< int Dimension >
class SPHParams
{
public:
   using SPHConfig = CaseConfig< Dimension >;

   using KernelFunction = TNL::SPH::KernelFunctions::WendlandKernel< SPHConfig >;
   using PressureGradient = TNL::SPH::PressureGradients::Symmetric< SPHConfig >;
   using DiffusiveTerm = TNL::SPH::DiffusiveTerms::None< SPHConfig >;
   using ViscousTerm = TNL::SPH::BIViscousTerms::None< SPHConfig >;
   using BoundaryViscousTerm = TNL::SPH::BoundaryViscousTerms::None< SPHConfig >;
   using BCType = TNL::SPH::WCSPH_BCTypes::BIConservative_numeric;
   using EOS = TNL::SPH::EquationsOfState::None< SPHConfig >;
   using TimeStepping = TNL::SPH::ConstantTimeStep< SPHConfig >;
   using IntegrationScheme = TNL::SPH::IntegrationSchemes::VerletScheme< SPHConfig >;
};

template< int Dimension >
using Traits = TNL::SPH::SPHFluidTraits< CaseConfig< Dimension > >;

template< int Dimension >
using Point = typename Traits< Dimension >::VectorType;

template< int Dimension >
using Coordinates = typename Traits< Dimension >::CoordinatesType;

template< int Dimension >
using Particles = TNL::Particles::ParticlesCellList< ParticlesConfig< Dimension >, Device >;

template< int Dimension >
using Model = TNL::SPH::WCSPH_BI< Particles< Dimension >, SPHParams< Dimension > >;

template< int Dimension >
using FluidVariables = typename Model< Dimension >::FluidVariables;

template< int Dimension >
using OpenBoundaryVariables = typename Model< Dimension >::OpenBoundaryVariables;

template< int Dimension >
using IntegratorVariables = typename Model< Dimension >::IntegrationSchemeVariables;

template< int Dimension >
using OpenBoundaryConfig = typename Model< Dimension >::OpenBoundaryConfig;

template< int Dimension >
using Fluid = TNL::SPH::Fluid< Particles< Dimension >, CaseConfig< Dimension >, FluidVariables< Dimension >, IntegratorVariables< Dimension > >;

template< int Dimension >
using OpenBoundary = TNL::SPH::OpenBoundary<
   Particles< Dimension >,
   CaseConfig< Dimension >,
   OpenBoundaryVariables< Dimension >,
   IntegratorVariables< Dimension >,
   OpenBoundaryConfig< Dimension > >;

template< int Dimension >
using FluidPointer = TNL::Pointers::SharedPointer< Fluid< Dimension >, Device >;

template< int Dimension >
using OpenBoundaryPointer = TNL::Pointers::SharedPointer< OpenBoundary< Dimension >, Device >;

// Particle-set initialization is kept explicit so OpenBoundary::initialize is not called.
template< int Dimension, typename SetPointer >
void
initializeSet( SetPointer& set, int numberOfParticles )
{
   auto& particles = set->getParticles();
   const Point< Dimension > origin = -8.f;
   const Coordinates< Dimension > dimensions = 40;
   const Coordinates< Dimension > globalOrigin = 0;
   particles->setSize( numberOfParticles );
   particles->setSearchRadius( 0.5f );
   particles->setDimensions( dimensions );
   particles->setOrigin( origin );
   particles->setGlobalOriginCoordinates( globalOrigin );
   particles->setNumberOfParticles( numberOfParticles );
   set->getVariables()->setSize( numberOfParticles );
   set->getIntegratorVariables()->setSize( numberOfParticles );
}

template< int Dimension >
struct Geometry
{
   const char* name;
   Point< Dimension > p;
   Point< Dimension > n;
   Point< Dimension > t;
   Point< Dimension > r;
   Point< Dimension > g;
};

template< int Dimension >
auto
geometryCases()
{
   if constexpr( Dimension == 2 ) {
      return std::array< Geometry< Dimension >, 4 >{ {
         { "unit-x", { 1.f, 2.f }, { 1.f, 0.f }, { 0.f, 0.3f }, { 0.75f, 2.3f }, { 1.25f, 2.3f } },
         { "unit-y", { 1.f, 2.f }, { 0.f, 1.f }, { 0.3f, 0.f }, { 1.3f, 1.75f }, { 1.3f, 2.25f } },
         { "oblique-non-unit", { 1.f, 2.f }, { 2.f, 2.f }, { 0.3f, -0.3f }, { 0.8f, 1.2f }, { 1.8f, 2.2f } },
         { "reversed-scaled", { 1.f, 2.f }, { -4.f, -4.f }, { 0.3f, -0.3f }, { 1.8f, 2.2f }, { 0.8f, 1.2f } },
      } };
   }
   else {
      return std::array< Geometry< Dimension >, 5 >{ {
         { "unit-x", { 1.f, 2.f, 3.f }, { 1.f, 0.f, 0.f }, { 0.f, 0.3f, 0.4f }, { 0.75f, 2.3f, 3.4f }, { 1.25f, 2.3f, 3.4f } },
         { "unit-y", { 1.f, 2.f, 3.f }, { 0.f, 1.f, 0.f }, { 0.3f, 0.f, 0.4f }, { 1.3f, 1.75f, 3.4f }, { 1.3f, 2.25f, 3.4f } },
         { "oblique-non-unit",
           { 1.f, 2.f, 3.f },
           { 2.f, 2.f, 0.f },
           { 0.3f, -0.3f, 0.4f },
           { 0.8f, 1.2f, 3.4f },
           { 1.8f, 2.2f, 3.4f } },
         { "reversed-scaled",
           { 1.f, 2.f, 3.f },
           { -4.f, -4.f, 0.f },
           { 0.3f, -0.3f, 0.4f },
           { 1.8f, 2.2f, 3.4f },
           { 0.8f, 1.2f, 3.4f } },
         { "oblique-xyz-non-unit",
           { 1.f, 2.f, 3.f },
           { 2.f, 2.f, 2.f },
           { 0.3f, -0.3f, 0.f },
           { 0.8f, 1.2f, 3.4f },
           { 1.2f, 1.6f, 3.8f } },
      } };
   }
}

enum class Variant
{
   Combined,
   Density,
   Velocity
};

template< int Dimension >
const char*
functionName( Variant variant )
{
   if constexpr( Dimension == 2 ) {
      switch( variant ) {
         case Variant::Combined:
            return "extrapolateOpenBoundaryData2D";
         case Variant::Density:
            return "extrapolateOpenBoundaryDensity2D";
         case Variant::Velocity:
            return "extrapolateOpenBoundaryVelocity2D";
      }
   }
   else {
      switch( variant ) {
         case Variant::Combined:
            return "extrapolateOpenBoundaryData3D";
         case Variant::Density:
            return "extrapolateOpenBoundaryDensity3D";
         case Variant::Velocity:
            return "extrapolateOpenBoundaryVelocity3D";
      }
   }
   return "unknown";
}

template< int Dimension >
Point< Dimension >
sourceVelocity1()
{
   if constexpr( Dimension == 2 )
      return { 1.f, 2.f };
   else
      return { 1.f, 2.f, 3.f };
}

template< int Dimension >
Point< Dimension >
sourceVelocity2()
{
   if constexpr( Dimension == 2 )
      return { -3.f, 5.f };
   else
      return { -3.f, 5.f, -7.f };
}

void
expectNear( int& failures, const std::string& label, const std::string& quantity, float actual, float expected )
{
   if( ! std::isfinite( actual ) || std::abs( actual - expected ) > 1.e-5f ) {
      ++failures;
      std::cerr << "FAIL: " << label << " " << quantity << ": got " << actual << ", expected " << expected << '\n';
   }
}

void
expectSentinel( int& failures, const std::string& label, const std::string& quantity, float actual )
{
   if( ! std::isfinite( actual ) || actual != -77.f ) {
      ++failures;
      std::cerr << "FAIL: " << label << " " << quantity << ": got " << actual << ", expected unchanged -77\n";
   }
}

template< int Dimension >
bool
runVariant( const Geometry< Dimension >& geometry, Variant variant, int& assertionFailures )
{
   FluidPointer< Dimension > fluid;
   OpenBoundaryPointer< Dimension > openBoundary;
   initializeSet< Dimension >( fluid, 3 );
   initializeSet< Dimension >( openBoundary, 1 );

   const Point< Dimension > u = geometry.n / l2Norm( geometry.n );
   const Point< Dimension > tHat = geometry.t / l2Norm( geometry.t );
   const Point< Dimension > source1 = geometry.g + 0.10f * u;
   const Point< Dimension > source2 = geometry.g + 0.25f * u + 0.05f * tHat;
   const Point< Dimension > velocity1 = sourceVelocity1< Dimension >();
   const Point< Dimension > velocity2 = sourceVelocity2< Dimension >();

   Point< Dimension > decoy = -8.f;
   for( int d = 0; d < Dimension; ++d )
      decoy[ d ] += 0.125f;
   auto& fluidParticles = fluid->getParticles();
   fluidParticles->getPoints().setElement( 0, decoy );
   fluidParticles->getPoints().setElement( 1, source1 );
   fluidParticles->getPoints().setElement( 2, source2 );
   auto& fluidVariables = *fluid->getVariables();
   fluidVariables.rho.getArray().setElement( 0, 1.f );
   fluidVariables.rho.getArray().setElement( 1, 4.f );
   fluidVariables.rho.getArray().setElement( 2, 8.f );
   fluidVariables.v.getArray().setElement( 0, Point< Dimension >( 0.f ) );
   fluidVariables.v.getArray().setElement( 1, velocity1 );
   fluidVariables.v.getArray().setElement( 2, velocity2 );
   fluid->searchForNeighbors();

   openBoundary->getParticles()->getPoints().setElement( 0, geometry.r );
   openBoundary->getVariables()->rho.getArray().setElement( 0, -77.f );
   openBoundary->getVariables()->v.getArray().setElement( 0, Point< Dimension >( -77.f ) );

   OpenBoundaryConfig< Dimension > openBoundaryParams;
   openBoundaryParams.position = geometry.p;
   openBoundaryParams.orientation = geometry.n;
   openBoundaryParams.extrapolationDetTreshold = std::numeric_limits< float >::max();
   openBoundary->config = openBoundaryParams;
   openBoundary->parameters.position = geometry.p;
   openBoundary->parameters.orientation = geometry.n;

   typename Model< Dimension >::ModelParams modelParams;
   modelParams.searchRadius = 0.5f;
   modelParams.h = 0.25f;
   modelParams.mass = 1.f;
   modelParams.dp = 0.2f;

   using KernelFunction = typename Model< Dimension >::KernelFunction;
   const float w1 = KernelFunction::W( l2Norm( geometry.g - source1 ), modelParams.h ) / 4.f;
   const float w2 = KernelFunction::W( l2Norm( geometry.g - source2 ), modelParams.h ) / 8.f;
   const float weightSum = w1 + w2;
   const float expectedRho = ( 4.f * w1 + 8.f * w2 ) / weightSum;
   const Point< Dimension > expectedVelocity = ( velocity1 * w1 + velocity2 * w2 ) / weightSum;

   Model< Dimension > model;
   if constexpr( Dimension == 2 ) {
      switch( variant ) {
         case Variant::Combined:
            model.extrapolateOpenBoundaryData2D( fluid, openBoundary, modelParams, openBoundaryParams );
            break;
         case Variant::Density:
            model.extrapolateOpenBoundaryDensity2D( fluid, openBoundary, modelParams, openBoundaryParams );
            break;
         case Variant::Velocity:
            model.extrapolateOpenBoundaryVelocity2D( fluid, openBoundary, modelParams, openBoundaryParams );
            break;
      }
   }
   else {
      switch( variant ) {
         case Variant::Combined:
            model.extrapolateOpenBoundaryData3D( fluid, openBoundary, modelParams, openBoundaryParams );
            break;
         case Variant::Density:
            model.extrapolateOpenBoundaryDensity3D( fluid, openBoundary, modelParams, openBoundaryParams );
            break;
         case Variant::Velocity:
            model.extrapolateOpenBoundaryVelocity3D( fluid, openBoundary, modelParams, openBoundaryParams );
            break;
      }
   }

   const int failuresBefore = assertionFailures;
   const std::string label = std::to_string( Dimension ) + "D " + geometry.name + " " + functionName< Dimension >( variant );
   const float actualRho = openBoundary->getVariables()->rho.getArray().getElement( 0 );
   const Point< Dimension > actualVelocity = openBoundary->getVariables()->v.getArray().getElement( 0 );

   if( variant != Variant::Velocity )
      expectNear( assertionFailures, label, "rho", actualRho, expectedRho );
   else
      expectSentinel( assertionFailures, label, "rho", actualRho );

   for( int d = 0; d < Dimension; ++d ) {
      const std::string quantity = "v[" + std::to_string( d ) + "]";
      if( variant != Variant::Density )
         expectNear( assertionFailures, label, quantity, actualVelocity[ d ], expectedVelocity[ d ] );
      else
         expectSentinel( assertionFailures, label, quantity, actualVelocity[ d ] );
   }

   if( assertionFailures == failuresBefore ) {
      std::cout << "PASS: " << label << '\n';
      return true;
   }
   return false;
}

}  // namespace

int
main()
{
   std::cout << std::setprecision( 9 );
   std::cerr << std::setprecision( 9 );
   constexpr std::array< Variant, 3 > variants = { Variant::Combined, Variant::Density, Variant::Velocity };
   int calls = 0;
   int failedCalls = 0;
   int assertionFailures = 0;

   for( const auto& geometry : geometryCases< 2 >() )
      for( const Variant variant : variants ) {
         ++calls;
         if( ! runVariant< 2 >( geometry, variant, assertionFailures ) )
            ++failedCalls;
      }
   for( const auto& geometry : geometryCases< 3 >() )
      for( const Variant variant : variants ) {
         ++calls;
         if( ! runVariant< 3 >( geometry, variant, assertionFailures ) )
            ++failedCalls;
      }

   if( failedCalls != 0 || calls != 27 ) {
      std::cerr << "RED: " << failedCalls << " of " << calls << " open-boundary extrapolation case/function calls failed ("
                << assertionFailures << " value assertions)\n";
      return 1;
   }
   std::cout << "PASS: all 27 orientation-aware open-boundary extrapolation checks passed\n";
   return 0;
}
