add_executable( particlePositionAdjuster_cuda particlePositionAdjuster.cu )
target_link_libraries( particlePositionAdjuster_cuda PUBLIC TNL::TNL )

find_package( OpenMP COMPONENTS CXX )
if( OPENMP_FOUND )
   target_compile_definitions( particlePositionAdjuster_cuda PUBLIC "-DHAVE_OPENMP" )
   target_link_libraries( particlePositionAdjuster_cuda PUBLIC OpenMP::OpenMP_CXX )
   target_compile_options( particlePositionAdjuster_cuda PUBLIC $<$<CUDA_COMPILER_ID:NVIDIA>: -Xcompiler=-fopenmp > )
endif()
