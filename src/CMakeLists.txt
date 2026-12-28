add_library(hf_headers INTERFACE)
target_include_directories(hf_headers INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")

if(AIR_PROBE)
  add_library(hf_air STATIC
    physics/transport/ambipolar.cpp physics/chemistry/park_jacobian.cpp
    flow/air/state.cpp flow/air/transport.cpp flow/air/residual.cpp
    flow/air/implicit.cpp flow/air/checkpoint.cpp)
  target_link_libraries(hf_air PUBLIC hf_headers mutation++::mutation++ hdf5_serial_cpp
                        PkgConfig::H5 Eigen3::Eigen OpenMP::OpenMP_CXX)
  if(SANITIZE)
    target_compile_options(hf_air PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
    target_link_options(hf_air INTERFACE -fsanitize=address,undefined)
  endif()
endif()

function(hf_flow_library target)
  add_library(${target} STATIC flow/driver/run.cpp
    flow/driver/spatial.cpp flow/driver/advance.cpp)
  target_link_libraries(${target} PUBLIC hf_headers hdf5_serial_cpp PkgConfig::H5 Eigen3::Eigen OpenMP::OpenMP_CXX)
  if(AIR_PROBE)
    target_compile_definitions(${target} PUBLIC AIR_FLOW)
    target_link_libraries(${target} PUBLIC hf_air)
  endif()
endfunction()

hf_flow_library(hf_flow)
if(DISTRIBUTED)
  hf_flow_library(hf_flow_mpi)
  target_compile_definitions(hf_flow_mpi PUBLIC DISTRIBUTED)
  target_link_libraries(hf_flow_mpi PUBLIC MPI::MPI_CXX)
endif()

target_compile_options(hf_flow PRIVATE -Wall -Wextra -Wpedantic)
if(SANITIZE)
  target_compile_options(hf_flow PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer -fno-pie)
endif()
