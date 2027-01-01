# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# The GPU batches against the host (spec 0009 tests 11 and 17, spec 0012 test 8, spec 0029 increment 2, spec 0031 test 3,
# spec 0035 test 4); skipped without a device.
set(_lunorbit_gpu_tests test_device.cpp test_trajectory_device.cpp)
if(LUNORBIT_TRANSFER_DESIGN)
    list(APPEND _lunorbit_gpu_tests test_averaged_device.cpp test_attitude_device.cpp test_samples_device.cpp)
endif()
lunorbit_add_test(lunorbit_gpu_tests
    SOURCES ${_lunorbit_gpu_tests}
    LIBS lunorbit::gpu lunorbit::problem_host
    RESOURCE_LOCK gpu)
# The slice test support of lunorbit-dynamics (slice_support.hpp, json_reader.hpp).
target_include_directories(lunorbit_gpu_tests PRIVATE "${PROJECT_SOURCE_DIR}/src/lunorbit-dynamics/tests")
target_compile_definitions(lunorbit_gpu_tests PRIVATE
    LUNORBIT_DE432S_PATH="${LUNORBIT_DE432S}"
    LUNORBIT_EIGEN5C_PATH="${LUNORBIT_EIGEN5C}"
    LUNORBIT_IERS_TABLES_DIR="${LUNORBIT_IERS_TABLES_DIR}"
    LUNORBIT_EOP_2026_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/finals2000A_2026.txt"
    LUNORBIT_SPACE_WEATHER_2026_PATH="${PROJECT_SOURCE_DIR}/src/lunorbit-dynamics/tests/data/sw_2026.csv"
    LUNORBIT_SLICE_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/propagation_slice.json"
    LUNORBIT_SLICE_MODEL_PATH="${PROJECT_SOURCE_DIR}/src/lunorbit-dynamics/tests/data/slice_model.yaml"
    LUNORBIT_PCK_PATH="${LUNORBIT_PCK00011}"
    LUNORBIT_MOON_PA_BPC_PATH="${LUNORBIT_MOON_PA_BPC}"
    LUNORBIT_MOON_FK_PATH="${LUNORBIT_MOON_FK}"
    LUNORBIT_GL1800F_PATH="${LUNORBIT_GL1800F}")
