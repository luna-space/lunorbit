# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Helpers for lunorbit components (ADR-0010) and tier checks (ADR-0025).

# lunorbit_add_component(<name>)
#   Creates the header-only tier-K target lunorbit_<name> (alias lunorbit::<name>) with
#   include directory include/, requesting C++23. Tier-H parts of a component
#   (include/lunorbit/<name>/host/, src/) are added by the component itself.
function(lunorbit_add_component name)
    set(target lunorbit_${name})
    add_library(${target} INTERFACE)
    add_library(lunorbit::${name} ALIAS ${target})
    target_include_directories(${target} INTERFACE
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>")
    target_compile_features(${target} INTERFACE cxx_std_23)
    lunorbit_tier_k_header_check(${name})
endfunction()

# lunorbit_add_host_library(<name> SOURCES ... [LIBS ...])
#   The compiled tier-H part of a component (ADR-0033): lunorbit_<name>_host (alias lunorbit::<name>_host), a static library
#   of the entry points whose types are fixed (src/*.cpp), compiled once a build where every caller compiled them
#   before. Built only when something links it (EXCLUDE_FROM_ALL: the on-board cross build links none of the ground
#   components'); position-independent, as the Python module links it. LIBS: the lower components' host libraries.
function(lunorbit_add_host_library name)
    cmake_parse_arguments(ARG "" "" "SOURCES;LIBS" ${ARGN})
    set(target lunorbit_${name}_host)
    add_library(${target} STATIC EXCLUDE_FROM_ALL ${ARG_SOURCES})
    add_library(lunorbit::${name}_host ALIAS ${target})
    target_link_libraries(${target} PUBLIC lunorbit_${name} lunorbit::config ${ARG_LIBS} PRIVATE lunorbit_warnings)
    set_target_properties(${target} PROPERTIES POSITION_INDEPENDENT_CODE ON)
endfunction()

# lunorbit_tier_k_header_check(<name>)
#   Compiles every tier-K header of the component (include/**/*.hpp outside
#   host/ directories) on its own, as C++23 without exceptions and RTTI, and,
#   when CUDA is enabled, as CUDA C++23 device-capable code. Enforces
#   ADR-0025 tier-K rules at build time.
function(lunorbit_tier_k_header_check name)
    file(GLOB_RECURSE headers CONFIGURE_DEPENDS
        RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/include"
        "${CMAKE_CURRENT_SOURCE_DIR}/include/*.hpp")
    list(FILTER headers EXCLUDE REGEX "/host/")
    if(NOT headers)
        return()
    endif()

    set(cxx_sources "")
    set(cuda_sources "")
    foreach(h IN LISTS headers)
        string(MAKE_C_IDENTIFIER "${h}" id)
        set(cpp "${CMAKE_CURRENT_BINARY_DIR}/tier_k_check/${id}.cpp")
        file(CONFIGURE OUTPUT "${cpp}" CONTENT "#include \"${h}\"  // tier-K self-containment check\n")
        list(APPEND cxx_sources "${cpp}")
        if(LUNORBIT_ENABLE_CUDA)
            set(cu "${CMAKE_CURRENT_BINARY_DIR}/tier_k_check/${id}.cu")
            file(CONFIGURE OUTPUT "${cu}" CONTENT "#include \"${h}\"  // tier-K CUDA check\n")
            list(APPEND cuda_sources "${cu}")
        endif()
    endforeach()

    set(check lunorbit_${name}_tier_k_check)
    add_library(${check} OBJECT ${cxx_sources})
    target_link_libraries(${check} PRIVATE lunorbit_${name} lunorbit_warnings)
    set_target_properties(${check} PROPERTIES CXX_STANDARD 23 CXX_STANDARD_REQUIRED ON)
    target_compile_options(${check} PRIVATE -fno-exceptions -fno-rtti)

    if(cuda_sources)
        add_library(${check}_cuda OBJECT ${cuda_sources})
        target_link_libraries(${check}_cuda PRIVATE lunorbit_${name} lunorbit_warnings)
        target_compile_options(${check}_cuda PRIVATE -Xcompiler=-fno-exceptions,-fno-rtti)
    endif()
endfunction()

# lunorbit_add_test(<name> SOURCES ... [LIBS ...] [RESOURCE_LOCK <resource>])
#   Catch2 test executable, one CTest test per test case ("<name>: <test case>"), so that ctest -j runs the
#   cases of one executable in parallel. The cases are listed when ctest starts (PRE_TEST), not at build time;
#   cross builds list and run them through CMAKE_CROSSCOMPILING_EMULATOR. RESOURCE_LOCK: the cases hold that resource,
#   one at a time (the device's memory: its tests run side by side asked for more than a 12 GB device has).
function(lunorbit_add_test name)
    cmake_parse_arguments(ARG "" "RESOURCE_LOCK;UNITY_BATCH" "SOURCES;LIBS" ${ARGN})
    add_executable(${name} ${ARG_SOURCES})
    # LUNORBIT_UNITY_BUILD (the full gate's presets but clang's): UNITY_BATCH test files compiled as one unit, so that the
    # engine's code they share is optimised once a batch, not once a file (the roadmap's full gate: five dynamics tests
    # in 180 s as one, 574 s apart). Each file's code is in its own namespace, lunorbit_unity_id (a name of its own in a
    # unity build), so that their helpers do not meet.
    if(LUNORBIT_UNITY_BUILD AND ARG_UNITY_BATCH)
        set_target_properties(${name} PROPERTIES UNITY_BUILD ON UNITY_BUILD_BATCH_SIZE ${ARG_UNITY_BATCH}
            UNITY_BUILD_UNIQUE_ID lunorbit_unity_id)
        # The test files alone (test_*.cpp, each in its lunorbit_unity_id): a support source stays a unit of its own
        # (alloc_counter.cpp's global operator new and delete, batched with tests, met GCC's mismatched-new-delete
        # under the thread sanitizer).
        foreach(source IN LISTS ARG_SOURCES)
            get_filename_component(file "${source}" NAME)
            if(NOT file MATCHES "^test_")
                set_source_files_properties(${source} PROPERTIES SKIP_UNITY_BUILD_INCLUSION ON)
            endif()
        endforeach()
    endif()
    target_link_libraries(${name} PRIVATE ${ARG_LIBS} lunorbit_warnings Catch2::Catch2WithMain)
    include(Catch)
    set(properties "")
    if(ARG_RESOURCE_LOCK)
        set(properties PROPERTIES RESOURCE_LOCK ${ARG_RESOURCE_LOCK})
    endif()
    # Tags become ctest labels: [regression] marks a regression test (a whole optimisation, minutes long), which only
    # the release preset runs (CMakePresets.json).
    catch_discover_tests(${name} TEST_PREFIX "${name}: " DISCOVERY_MODE PRE_TEST ADD_TAGS_AS_LABELS ${properties})
endfunction()
