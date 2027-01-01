# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# lunorbit-problem: the problem interface (ADR-0016; spec 0021 increment 2), tier H (its entry points of fixed types
# compiled once in lunorbit::problem_host, ADR-0033): the dense form with variables, constraints and the Jacobian by AD, the
# derivative checker, and the small dense solver of spec 0021.
lunorbit_add_component(problem)
# The optimisers are LUNOPT's (ADR-0030); lunorbit::problem forwards their names.
target_link_libraries(lunorbit_problem INTERFACE lunorbit::dynamics_host lunorbit::lunopt)
# The entry points of fixed types compiled once (ADR-0033): the documents' readers, writers and schemas, the scenario's
# solve and rows, a flight's crossings (spec 0037); with LUNORBIT_TRANSFER_DESIGN the collocation, the phases, the
# attitude, the samples, the shooting, the design's law, and the solves and flights in the full dynamics for the
# model's dynamics (transfers.cpp).
set(_lunorbit_problem_sources src/crossings.cpp src/flight_partials.cpp src/problem_config.cpp src/scenario.cpp
    src/scenario_solve.cpp)
if(LUNORBIT_TRANSFER_DESIGN)
    list(APPEND _lunorbit_problem_sources src/design_law.cpp src/collocation.cpp src/phases.cpp src/attitude.cpp
        src/attitude_transfer.cpp src/samples.cpp src/shooting.cpp src/transfers.cpp)
endif()
lunorbit_add_host_library(problem SOURCES ${_lunorbit_problem_sources})

# Spec 0021 revision 6: the optional IPOPT adapter (problem/host/ipopt.hpp). IPOPT is EPL-2.0 (ADR-0020): never on by
# default, the library supplied by whoever builds with it (on Ubuntu: coinor-libipopt-dev), found by pkg-config.
option(LUNORBIT_WITH_IPOPT "Build the optional IPOPT adapter of the planner's optimiser (EPL-2.0, ADR-0020)" OFF)
set(LUNORBIT_IPOPT_ROOT "" CACHE PATH "Where IPOPT is installed when pkg-config cannot find it (e.g. a conda environment)")
if(LUNORBIT_WITH_IPOPT)
    find_package(PkgConfig)
    if(PkgConfig_FOUND AND NOT LUNORBIT_IPOPT_ROOT)
        pkg_check_modules(IPOPT IMPORTED_TARGET ipopt)
    endif()
    if(TARGET PkgConfig::IPOPT)
        target_link_libraries(lunorbit_problem INTERFACE PkgConfig::IPOPT)
    else()
        # Without a usable ipopt.pc (a conda build names pkg-config files of LAPACK and BLAS it does not ship): the
        # C interface's header and the library by name.
        find_path(LUNORBIT_IPOPT_INCLUDE IpStdCInterface.h HINTS "${LUNORBIT_IPOPT_ROOT}/include" PATH_SUFFIXES coin-or coin
                  REQUIRED)
        find_library(LUNORBIT_IPOPT_LIBRARY ipopt HINTS "${LUNORBIT_IPOPT_ROOT}/lib" REQUIRED)
        target_include_directories(lunorbit_problem SYSTEM INTERFACE "${LUNORBIT_IPOPT_INCLUDE}")
        target_link_libraries(lunorbit_problem INTERFACE "${LUNORBIT_IPOPT_LIBRARY}")
    endif()
    target_compile_definitions(lunorbit_problem INTERFACE LUNORBIT_WITH_IPOPT)
endif()

if(LUNORBIT_BUILD_TESTS AND NOT "problem" IN_LIST LUNORBIT_SKIP_TESTS)
    add_subdirectory(tests)
endif()
