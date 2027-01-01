# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# lunorbit-dynamics: force models, integrators, events, propagation (ADR-0010, ADR-0013; specs 0001, 0003, 0004).
lunorbit_add_component(dynamics)
target_link_libraries(lunorbit_dynamics INTERFACE lunorbit::time_frames)
# The entry points of fixed types compiled once (ADR-0033): the documents' readers, writers and schemas, the model's
# build, the universe, the trajectory's checks, plan, variables and flight, the two-pass propagation, the elements'
# forms and Lambert's problem.
lunorbit_add_host_library(dynamics SOURCES src/model_config.cpp src/universe_config.cpp src/trajectory_config.cpp
    src/body_orientation.cpp src/model.cpp src/universe.cpp src/trajectory.cpp src/trajectory_flight.cpp src/two_pass.cpp
    src/orbit_forms.cpp src/lambert.cpp)

if(LUNORBIT_BUILD_TESTS AND NOT "dynamics" IN_LIST LUNORBIT_SKIP_TESTS)
    add_subdirectory(tests)
endif()
