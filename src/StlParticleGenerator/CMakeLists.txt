add_executable( stlParticleGenerator_cuda stlParticleGenerator.cu )
add_executable( stlParticleGeneratorGeometryTests_cuda Tests/GeometryTests.cu )
add_executable( stlParticleGeneratorParticleTests_cuda Tests/ParticleTests.cu )

set( TARGETS
   stlParticleGenerator_cuda
   stlParticleGeneratorGeometryTests_cuda
   stlParticleGeneratorParticleTests_cuda
)

# Load the same libstdc++/libgomp runtime that the configured host compiler used.
get_filename_component( STL_PARTICLE_GENERATOR_COMPILER_BIN_DIR "${CMAKE_CXX_COMPILER}" DIRECTORY )
get_filename_component( STL_PARTICLE_GENERATOR_COMPILER_ROOT "${STL_PARTICLE_GENERATOR_COMPILER_BIN_DIR}" DIRECTORY )

foreach( target IN ITEMS ${TARGETS} )
   target_link_libraries( ${target} PUBLIC TNL::TNL )
   set_target_properties( ${target} PROPERTIES BUILD_RPATH "${STL_PARTICLE_GENERATOR_COMPILER_ROOT}/lib64" )
   find_package( OpenMP COMPONENTS CXX )
   if( OPENMP_FOUND )
      target_compile_definitions( ${target} PUBLIC "-DHAVE_OPENMP" )
      target_link_libraries( ${target} PUBLIC OpenMP::OpenMP_CXX )
      target_compile_options( ${target} PUBLIC $<$<CUDA_COMPILER_ID:NVIDIA>: -Xcompiler=-fopenmp > )
   endif()
   # Match host preflight arithmetic after the inherited release fast-math options.
   target_compile_options( ${target} PRIVATE
      "$<$<COMPILE_LANG_AND_ID:CUDA,NVIDIA>:-fmad=false;-prec-div=true;-ftz=false>"
   )
endforeach()

add_test( NAME StlParticleGenerator.Geometry
          COMMAND $<TARGET_FILE:stlParticleGeneratorGeometryTests_cuda> )
set_tests_properties( StlParticleGenerator.Geometry PROPERTIES
   LABELS "unit;StlParticleGenerator"
   TIMEOUT 30
)

add_test( NAME StlParticleGenerator.Particles
          COMMAND $<TARGET_FILE:stlParticleGeneratorParticleTests_cuda> )
set_tests_properties( StlParticleGenerator.Particles PROPERTIES
   LABELS "unit;StlParticleGenerator"
   TIMEOUT 60
)

find_package( Python3 COMPONENTS Interpreter REQUIRED )
foreach( case IN ITEMS Cli Default Seed Validation Numeric RealPipe )
   string( TOLOWER "${case}" case_argument )
   add_test( NAME StlParticleGenerator.${case}
             COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Tests/testStlParticleGenerator.py
                     --case ${case_argument} )
   set_tests_properties( StlParticleGenerator.${case} PROPERTIES
      LABELS "unit;StlParticleGenerator"
      TIMEOUT 120
      ENVIRONMENT "STL_PARTICLE_GENERATOR_EXECUTABLE=$<TARGET_FILE:stlParticleGenerator_cuda>;PYTHONDONTWRITEBYTECODE=1"
   )
endforeach()
