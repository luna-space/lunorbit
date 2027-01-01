# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Example programs behind docs/guide/ (built and run with the tests, so the
# guide's code stays correct; tools/check_docs.py checks that the guide quotes
# them verbatim). Each is built where its component's tests are (LUNORBIT_SKIP_TESTS):
# the on-board cross build compiled the ground components' host libraries for
# the orbit determination's example alone (25 CPU-minutes of the full gate).
if(NOT "math" IN_LIST LUNORBIT_SKIP_TESTS)
    add_executable(example_autodiff autodiff.cpp)
    target_link_libraries(example_autodiff PRIVATE lunorbit::math lunorbit_warnings)
    add_test(NAME example_autodiff COMMAND example_autodiff)
endif()

if(NOT "dynamics" IN_LIST LUNORBIT_SKIP_TESTS)
    add_executable(example_propagation propagation.cpp)
    target_link_libraries(example_propagation PRIVATE lunorbit::dynamics_host lunorbit_warnings)
    add_test(NAME example_propagation
        COMMAND example_propagation "${LUNORBIT_DE432S}" "${CMAKE_CURRENT_SOURCE_DIR}/earth_orbit.yaml"
                "${CMAKE_CURRENT_SOURCE_DIR}/leo_drag.yaml" "${CMAKE_CURRENT_SOURCE_DIR}/leo_srp.yaml")
endif()

if(NOT "estimation" IN_LIST LUNORBIT_SKIP_TESTS)
    add_executable(example_orbit_determination orbit_determination.cpp)
    target_link_libraries(example_orbit_determination PRIVATE lunorbit::estimation_host lunorbit_warnings)
    add_test(NAME example_orbit_determination
        COMMAND example_orbit_determination "${CMAKE_CURRENT_SOURCE_DIR}/leo_drag.yaml")
endif()
