# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
lunorbit_add_test(lunorbit_products_tests UNITY_BATCH 4
    SOURCES test_passes.cpp test_light_time.cpp test_passes_run.cpp test_tle.cpp test_tle_run.cpp
        test_events.cpp test_events_run.cpp test_convert.cpp test_opm.cpp test_ephemeris_run.cpp
    LIBS lunorbit::products_host)
target_compile_definitions(lunorbit_products_tests PRIVATE
    LUNORBIT_EXAMPLES_DIR="${PROJECT_SOURCE_DIR}/examples"
    LUNORBIT_VERSION="${PROJECT_VERSION}"
    LUNORBIT_ORACLE_DATA_DIR="${PROJECT_SOURCE_DIR}/oracle/independent/data"
    LUNORBIT_PASSES_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/passes.schema.json"
    LUNORBIT_PASSES_RESULT_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/passes_result.schema.json"
    LUNORBIT_TLE_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/tle.schema.json"
    LUNORBIT_TLE_RESULT_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/tle_result.schema.json"
    LUNORBIT_EVENTS_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/events.schema.json"
    LUNORBIT_EVENTS_RESULT_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/events_result.schema.json"
    LUNORBIT_EPHEMERIS_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/ephemeris.schema.json"
    LUNORBIT_EPHEMERIS_RESULT_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/ephemeris_result.schema.json"
    LUNORBIT_DE432S_PATH="${LUNORBIT_DE432S}"
    LUNORBIT_IERS_TABLES_DIR="${LUNORBIT_IERS_TABLES_DIR}"
    LUNORBIT_EOP_2026_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/finals2000A_2026.txt")

# The schema printer of passes files and passes documents (spec 0022).
add_executable(lunorbit_print_products_schema print_products_schema.cpp)
target_link_libraries(lunorbit_print_products_schema PRIVATE lunorbit::products_host lunorbit_warnings)
