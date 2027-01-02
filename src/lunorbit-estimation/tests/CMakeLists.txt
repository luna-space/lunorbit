# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
lunorbit_add_test(lunorbit_estimation_tests UNITY_BATCH 3
    SOURCES test_srif.cpp test_fixes.cpp test_fixes_file.cpp test_od.cpp test_tracking.cpp test_od_tracking.cpp test_troposphere.cpp test_laser.cpp test_tdm.cpp
            test_crd.cpp test_tide_raisers.cpp test_geocentric.cpp
            test_products.cpp
            test_run.cpp test_plan_run.cpp
    LIBS lunorbit::estimation_host)
target_compile_definitions(lunorbit_estimation_tests PRIVATE
    LUNORBIT_ORACLE_DATA_DIR="${PROJECT_SOURCE_DIR}/oracle/independent/data"
    LUNORBIT_EXAMPLES_DIR="${PROJECT_SOURCE_DIR}/examples"
    LUNORBIT_VERSION="${PROJECT_VERSION}"
    LUNORBIT_RUN_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/run.schema.json"
    LUNORBIT_RESULT_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/result.schema.json"
    LUNORBIT_ERROR_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/error.schema.json"
    LUNORBIT_PLAN_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/plan.schema.json"
    LUNORBIT_PLAN_RESULT_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/plan_result.schema.json"
    LUNORBIT_DE432S_PATH="${LUNORBIT_DE432S}"
    LUNORBIT_EIGEN5C_PATH="${LUNORBIT_EIGEN5C}"
    LUNORBIT_IERS_TABLES_DIR="${LUNORBIT_IERS_TABLES_DIR}"
    LUNORBIT_EOP_2026_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/finals2000A_2026.txt")

# The schema printer of run files and result documents (spec 0018).
add_executable(lunorbit_print_run_schema print_run_schema.cpp)
target_link_libraries(lunorbit_print_run_schema PRIVATE lunorbit::estimation_host lunorbit_warnings)
