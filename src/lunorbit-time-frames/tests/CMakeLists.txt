# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
set(_sources
    test_daf.cpp test_spk.cpp test_spk_de432s.cpp test_spk_chain.cpp
    test_duration.cpp test_epoch.cpp test_epoch_text.cpp test_time_erfa.cpp test_format.cpp test_axes.cpp
    test_earth_orientation.cpp test_sp3.cpp test_oem.cpp test_station.cpp test_teme.cpp test_epoch_config.cpp)
if(LUNORBIT_WITH_CALCEPH)
    list(APPEND _sources test_spk_calceph.cpp)
endif()

lunorbit_add_test(lunorbit_time_frames_tests UNITY_BATCH 8
    SOURCES ${_sources}
    LIBS lunorbit::time_frames lunorbit::config)
target_compile_definitions(lunorbit_time_frames_tests PRIVATE
    LUNORBIT_DE432S_PATH="${LUNORBIT_DE432S}"
    LUNORBIT_SPICE_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/de432s_states.txt"
    LUNORBIT_TIME_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/time_reference.txt"
    LUNORBIT_PCK_PATH="${LUNORBIT_PCK00011}"
    LUNORBIT_IAU_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/iau_rotation_reference.txt"
    LUNORBIT_IERS_TABLES_DIR="${LUNORBIT_IERS_TABLES_DIR}"
    LUNORBIT_EOP_2016_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/finals2000A_2016.txt"
    LUNORBIT_EOP_2026_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/finals2000A_2026.txt"
    LUNORBIT_EARTH_ORIENTATION_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/earth_orientation_reference.txt"
    LUNORBIT_STATION_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/station_reference.txt"
    LUNORBIT_SGP4_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/sgp4_reference.txt")
if(LUNORBIT_WITH_CALCEPH)
    target_link_libraries(lunorbit_time_frames_tests PRIVATE lunorbit::calceph)
endif()
# The lunar work's tests (spec 0034: the host and the GPU alone), left out of the on-board cross build.
if(NOT LUNORBIT_PROFILE STREQUAL "onboard")
    target_sources(lunorbit_time_frames_tests PRIVATE test_pck.cpp)
    set(_moon_frames "${PROJECT_SOURCE_DIR}/oracle/independent/data/moon_frames_reference.txt")
    target_compile_definitions(lunorbit_time_frames_tests PRIVATE
        LUNORBIT_MOON_PA_BPC_PATH="${LUNORBIT_MOON_PA_BPC}"
        LUNORBIT_MOON_FRAMES_REFERENCE_PATH="${_moon_frames}"
        LUNORBIT_MOON_FK_PATH="${LUNORBIT_MOON_FK}"
        LUNORBIT_TEST_FRAMES_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/test_frames.tf")
endif()

if(LUNORBIT_ENABLE_CUDA)
    # Kernels live in their own library; the Catch2 test (C++) calls a host launcher, so Catch2 never
    # goes through nvcc (spec 0006, test 9).
    add_library(lunorbit_time_frames_cuda_kernels STATIC cuda/epoch_kernels.cu)
    target_link_libraries(lunorbit_time_frames_cuda_kernels PUBLIC lunorbit::time_frames PRIVATE lunorbit_warnings)
    set_target_properties(lunorbit_time_frames_cuda_kernels PROPERTIES CUDA_SEPARABLE_COMPILATION OFF)
    find_package(CUDAToolkit REQUIRED)
    target_link_libraries(lunorbit_time_frames_cuda_kernels PUBLIC CUDA::cudart)

    lunorbit_add_test(lunorbit_time_frames_cuda_tests
        SOURCES cuda/test_epoch_cuda.cpp
        LIBS lunorbit_time_frames_cuda_kernels)
endif()
