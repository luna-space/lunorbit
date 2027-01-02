# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# lunorbit — top-level build (ADR-0010, ADR-0025).
cmake_minimum_required(VERSION 3.30)

project(lunorbit
    VERSION 0.92.0
    DESCRIPTION "lunorbit: flight dynamics (prototype)"
    LANGUAGES CXX)

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake")

include(LunorbitOptions)
include(LunorbitCompilerFlags)
include(LunorbitComponent)

# Tier H default language level (ADR-0025). Tier-K targets request C++23
# explicitly and are checked separately (lunorbit_tier_k_header_check).
set(CMAKE_CXX_STANDARD ${LUNORBIT_HOST_CXX_STANDARD})
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(CMAKE_CXX_SCAN_FOR_MODULES OFF)  # no C++20 modules (ADR-0025)

if(LUNORBIT_ENABLE_CUDA)
    enable_language(CUDA)
    # CMake 4.2 does not yet know that nvcc 13.x accepts -std=c++23 (verified
    # on the dev machine, ADR-0025); provide the flag until CMake does.
    if(NOT CMAKE_CUDA23_STANDARD_COMPILE_OPTION)
        set(CMAKE_CUDA23_STANDARD_COMPILE_OPTION "-std=c++23")
        set(CMAKE_CUDA23_EXTENSION_COMPILE_OPTION "-std=c++23")
    endif()
    # The device's code as C++23 (nvcc 13); 20 for nvcc 12.9, whose host compilers stop at GCC 14 (the wheel with CUDA
    # 12 for Volta, compute capability 7.0, which CUDA 13 no longer builds: python/BUILDING.md).
    set(LUNORBIT_CUDA_STANDARD 23 CACHE STRING "The C++ standard of the device's code (23, or 20 for nvcc 12)")
    set(CMAKE_CUDA_STANDARD ${LUNORBIT_CUDA_STANDARD})
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    set(CMAKE_CUDA_EXTENSIONS OFF)
    # With nvcc's host compiler another than the C++ compiler (GCC 14 beside GCC 16 for CUDA 12.9), CMake hands that
    # compiler's runtime directories to every C++ link holding device code, and -static-libstdc++ took GCC 14's
    # libstdc++.a from there in GCC 16's place (symbols of GCC 16's left undefined). The toolkit's own kept alone.
    if(NOT CMAKE_CUDA_HOST_COMPILER STREQUAL CMAKE_CXX_COMPILER)
        get_filename_component(_lunorbit_cuda_root "${CMAKE_CUDA_COMPILER}" DIRECTORY)
        get_filename_component(_lunorbit_cuda_root "${_lunorbit_cuda_root}" DIRECTORY)
        list(FILTER CMAKE_CUDA_IMPLICIT_LINK_DIRECTORIES INCLUDE REGEX "^${_lunorbit_cuda_root}/")
    endif()
endif()

if(LUNORBIT_BUILD_TESTS)
    enable_testing()
endif()
include(LunorbitDependencies)

add_subdirectory(src)
if(LUNORBIT_BUILD_TESTS)
    add_subdirectory(examples)
    if(NOT LUNORBIT_PROFILE STREQUAL "onboard")
        add_subdirectory(bench)
    endif()
endif()
if(LUNORBIT_PYTHON AND NOT LUNORBIT_PROFILE STREQUAL "onboard")
    add_subdirectory(python)
endif()

# The heaviest targets' compiles first (cmake/LunorbitBuildOrder.cmake): the device's library (units up to 10 minutes),
# the Python module's batches, the problem's and the dynamics' test batches.
include(LunorbitBuildOrder)
lunorbit_build_first(lunorbit_gpu _lunorbit lunorbit_problem_tests lunorbit_dynamics_tests lunorbit_estimation_tests lunorbit_products_tests
    lunorbit_gpu_tests)
