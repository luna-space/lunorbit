# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# The transfer design's tests (specs 0028 to 0031) with LUNORBIT_TRANSFER_DESIGN alone (the release preset).
set(_lunorbit_problem_tests test_centre_meeting.cpp test_crossings.cpp test_dense.cpp test_moon_problem.cpp test_plan.cpp
    test_problem_config.cpp test_problem_rows.cpp test_scenario.cpp test_scenario_solve.cpp test_shadow_functions.cpp
    test_sqp.cpp test_sun_geometry.cpp test_three_body_problem.cpp)
if(LUNORBIT_TRANSFER_DESIGN)
    list(APPEND _lunorbit_problem_tests test_attitude.cpp test_attitude_transfer.cpp test_design_law.cpp
        test_full_shooting.cpp test_samples.cpp test_small_setups.cpp test_transfer.cpp test_transfer_config.cpp)
endif()
lunorbit_add_test(lunorbit_problem_tests UNITY_BATCH 3
    SOURCES ${_lunorbit_problem_tests}
    LIBS lunorbit::problem_host)
target_compile_definitions(lunorbit_problem_tests PRIVATE
    LUNORBIT_DE432S_PATH="${LUNORBIT_DE432S}"
    LUNORBIT_DE440S_PATH="${LUNORBIT_DE440S}"
    LUNORBIT_EIGEN5C_PATH="${LUNORBIT_EIGEN5C}"
    LUNORBIT_IERS_TABLES_DIR="${LUNORBIT_IERS_TABLES_DIR}"
    LUNORBIT_EOP_2026_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/finals2000A_2026.txt"
    LUNORBIT_PROBLEM_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/problem.schema.json"
    LUNORBIT_SCENARIO_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/scenario.schema.json"
    LUNORBIT_PCK_PATH="${LUNORBIT_PCK00011}"
    LUNORBIT_MOON_PA_BPC_PATH="${LUNORBIT_MOON_PA_BPC}"
    LUNORBIT_MOON_FK_PATH="${LUNORBIT_MOON_FK}"
    LUNORBIT_MOON_PLACE_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/moon_place_reference.txt"
    LUNORBIT_SHADOW_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/shadow_reference.txt"
    LUNORBIT_ECLIPSE_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/eclipse_reference.txt"
    LUNORBIT_SUN_GEOMETRY_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/sun_geometry_reference.txt"
    LUNORBIT_STATION_VIEW_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/station_view_reference.txt")

# Prints the problem documents' schema, or with `scenario` the scenario documents'; regenerates
# schema/problem.schema.json and schema/scenario.schema.json (spec 0032 sections 7.5 and 7.7).
add_executable(lunorbit_print_problem_schema print_problem_schema.cpp)
target_link_libraries(lunorbit_print_problem_schema PRIVATE lunorbit::problem_host lunorbit_warnings)
