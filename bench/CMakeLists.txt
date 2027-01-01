# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Studies on top of all components (not a component, so free to use lunorbit-gpu; ADR-0010): run by hand, not tests.

# Spec 0021 increment 1, test 4: the analytical mean elements against the numerical average on a full model of a
# low orbit (run by hand with a model file).
add_executable(lunorbit_mean_elements_comparison mean_elements_comparison.cpp)
target_link_libraries(lunorbit_mean_elements_comparison PRIVATE lunorbit::dynamics_host lunorbit_warnings)

# Stormer-Cowell against DOP853 where the events are many (spec 0013, "Many events"; run by hand on a model file).
add_executable(lunorbit_integrator_events integrator_events.cpp)
target_link_libraries(lunorbit_integrator_events PRIVATE lunorbit::dynamics_host lunorbit_warnings)

# Lambert's problem on random geometries and times, each solution flown to its end in quadruple precision (spec 0042
# section 4.4; run by hand). GCC alone: the check is in std::float128_t.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    add_executable(lunorbit_lambert_stress lambert_stress.cpp)
    target_link_libraries(lunorbit_lambert_stress PRIVATE lunorbit::dynamics_host lunorbit_warnings)
endif()

# Benchmarks and studies kept outside the public tree.
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/internal/CMakeLists.txt")
    add_subdirectory(internal)
endif()
