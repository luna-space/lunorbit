# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# GCC 16 host toolchain (ADR-0025). Search order:
#   $LUNORBIT_GCC_ROOT/bin, ~/opt/gcc-16.2/bin (source build), then g++-16 on PATH.
# For a GCC outside the system prefix, its libstdc++ is put on the build RPATH
# so binaries run against the matching runtime.
set(_lunorbit_gcc_hints "")
if(DEFINED ENV{LUNORBIT_GCC_ROOT})
    list(APPEND _lunorbit_gcc_hints "$ENV{LUNORBIT_GCC_ROOT}/bin")
endif()
list(APPEND _lunorbit_gcc_hints "$ENV{HOME}/opt/gcc-16.2/bin")
find_program(LUNORBIT_GXX NAMES g++ PATHS ${_lunorbit_gcc_hints} NO_DEFAULT_PATH)
find_program(LUNORBIT_GCC NAMES gcc PATHS ${_lunorbit_gcc_hints} NO_DEFAULT_PATH)
if(NOT LUNORBIT_GXX)
    find_program(LUNORBIT_GXX NAMES g++-16 REQUIRED)
    find_program(LUNORBIT_GCC NAMES gcc-16 REQUIRED)
endif()
set(CMAKE_CXX_COMPILER "${LUNORBIT_GXX}" CACHE FILEPATH "")
set(CMAKE_C_COMPILER "${LUNORBIT_GCC}" CACHE FILEPATH "")
set(CMAKE_CUDA_HOST_COMPILER "${LUNORBIT_GXX}" CACHE FILEPATH "")

get_filename_component(_lunorbit_gcc_prefix "${LUNORBIT_GXX}" DIRECTORY)
get_filename_component(_lunorbit_gcc_prefix "${_lunorbit_gcc_prefix}" DIRECTORY)
if(EXISTS "${_lunorbit_gcc_prefix}/lib64/libstdc++.so" AND NOT _lunorbit_gcc_prefix STREQUAL "/usr")
    set(CMAKE_BUILD_RPATH "${_lunorbit_gcc_prefix}/lib64" CACHE STRING "")
endif()
