# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# lunorbit-gpu: GPU backends and kernel entry points (ADR-0010, ADR-0018), built with LUNORBIT_ENABLE_CUDA: the node-Jacobian
# batch of the Lobatto pass 2 on a CUDA device (spec 0009, "Streamed pass 2"), the collocation's points of continuous
# thrust (spec 0029 increment 2: averaged.cu, averaged_points.cpp) and a commanded law flown by many samples (spec 0031
# increment 3: samples.cu, sample_flights.cpp). The kernels (the .cu files) see tier-K types only and are compiled by
# nvcc as C++23 (C++20 with CUDA 12); the public classes (the .cpp files) by the host compiler.
if(NOT LUNORBIT_ENABLE_CUDA)
    return()
endif()

find_package(CUDAToolkit REQUIRED)
# The averaged points, the attitude and the samples with LUNORBIT_TRANSFER_DESIGN alone (the release presets).
add_library(lunorbit_gpu STATIC src/device.cpp src/kernels.cu)
if(LUNORBIT_TRANSFER_DESIGN)
    target_sources(lunorbit_gpu PRIVATE src/averaged_points.cpp src/averaged.cu src/attitude_blocks.cpp src/attitude.cu
        src/sample_flights.cpp src/samples.cu)
endif()
add_library(lunorbit::gpu ALIAS lunorbit_gpu)
target_include_directories(lunorbit_gpu
    PUBLIC "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
    PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
# The CUDA runtime linked in (cudart_static): the wheel with CUDA then needs the driver alone on another machine.
target_link_libraries(lunorbit_gpu PUBLIC lunorbit::dynamics_host PRIVATE CUDA::cudart_static lunorbit_warnings)
set_target_properties(lunorbit_gpu PROPERTIES CUDA_SEPARABLE_COMPILATION OFF)
set_target_properties(lunorbit_gpu PROPERTIES POSITION_INDEPENDENT_CODE ON) # linked into the Python module (spec 0029)

if(LUNORBIT_BUILD_TESTS)
    add_subdirectory(tests)
endif()
