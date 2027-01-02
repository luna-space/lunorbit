# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# lunorbit-estimation: orbit determination (ADR-0010; spec 0015), tier H (its entry points of fixed types compiled once in
# lunorbit::estimation_host, ADR-0033): GNSS navigation fixes, the square-root information solver and batch least squares on
# segmented arcs.
lunorbit_add_component(estimation)
target_link_libraries(lunorbit_estimation INTERFACE lunorbit::problem_host)
# The entry points of fixed types compiled once (ADR-0033): the documents' readers, writers and schemas, the fixes,
# the estimate, the prediction and the orbit product, the runs and the plans' runs.
lunorbit_add_host_library(estimation SOURCES src/run_config.cpp src/plan_config.cpp src/od.cpp src/tracking.cpp src/troposphere.cpp src/laser.cpp src/tide_raisers.cpp src/geocentric.cpp src/tdm.cpp src/tdm_writer.cpp src/crd.cpp src/run.cpp src/plan_run.cpp)
# The runs record the version that wrote their documents (run.hpp).
target_compile_definitions(lunorbit_estimation_host PRIVATE LUNORBIT_VERSION="${PROJECT_VERSION}")

if(LUNORBIT_BUILD_TESTS AND NOT "estimation" IN_LIST LUNORBIT_SKIP_TESTS)
    add_subdirectory(tests)
endif()
