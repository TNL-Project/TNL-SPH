if( TNL-SPH_BUILD_BENCHMARKS )
   add_subdirectory( Benchmarks )
endif()

# Unified test suite (migrated under src/Tests in todo 2)
add_subdirectory( Tests )
add_subdirectory( StlParticleGenerator )
add_subdirectory( ParticlePositionAdjuster )
