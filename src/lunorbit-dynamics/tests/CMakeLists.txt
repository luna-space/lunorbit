# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
lunorbit_add_test(lunorbit_dynamics_tests UNITY_BATCH 6
    SOURCES test_slice_dynamics.cpp test_dop853.cpp test_slice_propagation.cpp test_events.cpp
            test_event_partials.cpp test_propagator_boundary.cpp test_integrate.cpp test_model.cpp test_format.cpp
            test_model_config.cpp test_universe_config.cpp test_trajectory_config.cpp test_arc_plan.cpp test_orbit_state.cpp test_trajectory_flight.cpp test_trajectory_partials.cpp test_orbit_axes.cpp test_trajectory_impulse.cpp test_costate_law.cpp test_model_boundary.cpp test_two_pass.cpp test_lobatto.cpp test_two_pass_events.cpp
            test_gravity_field.cpp test_model_gravity.cpp test_stormer_cowell.cpp test_drag.cpp
            test_srp.cpp test_thrust.cpp test_empirical.cpp test_solid_tides.cpp test_nrlmsise00.cpp test_space_weather.cpp
            test_nrlmsise00_model.cpp test_elements.cpp test_eckstein_ustinov.cpp test_sgp4.cpp
            test_equinoctial_means.cpp test_arcs.cpp test_arcs_shadow.cpp test_trajectory_shadow.cpp
            test_steered_flight.cpp
            test_benchmarks.cpp
            alloc_counter.cpp
    LIBS lunorbit::dynamics_host)
# The averaged dynamics' tests (spec 0028) with LUNORBIT_TRANSFER_DESIGN alone (the release preset).
if(LUNORBIT_TRANSFER_DESIGN)
    target_sources(lunorbit_dynamics_tests PRIVATE test_averaged.cpp test_averaged_samples.cpp test_coasting.cpp
        test_averaged_moon.cpp)
endif()
# The lunar work's tests (spec 0032 section 10: the host and the GPU alone), left out of the on-board cross build.
if(NOT LUNORBIT_PROFILE STREQUAL "onboard")
    target_sources(lunorbit_dynamics_tests PRIVATE test_rotating_axes.cpp test_function_events.cpp
        test_three_body.cpp test_moon_axes.cpp test_moon_field.cpp test_conics.cpp test_centre_change.cpp
        test_flight_columns.cpp test_orbit_forms.cpp test_lambert.cpp)
    # The Moon's frames (spec 0034): the frame kernel, DE440's PA and SPICE's rows; its field (spec
    # 0035): GL1800F's first records, to degree 200, mpmath's field from them, SciPy's flight in it in DE440s;
    # hyperbolas (spec 0036): CSPICE's conics and mpmath's asymptotes; the elements' forms and Lambert's problem
    # (spec 0042 section 4.4): CSPICE's conics and oscelt, mpmath.
    set(_moon_frames "${PROJECT_SOURCE_DIR}/oracle/independent/data/moon_frames_reference.txt")
    target_compile_definitions(lunorbit_dynamics_tests PRIVATE
        LUNORBIT_MOON_PA_BPC_PATH="${LUNORBIT_MOON_PA_BPC}"
        LUNORBIT_MOON_FK_PATH="${LUNORBIT_MOON_FK}"
        LUNORBIT_MOON_FRAMES_REFERENCE_PATH="${_moon_frames}"
        LUNORBIT_GL1800F_PATH="${LUNORBIT_GL1800F}"
        LUNORBIT_DE440S_PATH="${LUNORBIT_DE440S}"
        LUNORBIT_MOON_GRAVITY_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/moon_gravity_reference.txt"
        LUNORBIT_MOON_ORBIT_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/moon_orbit_reference.txt"
        LUNORBIT_HYPERBOLA_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/hyperbola_reference.txt"
        LUNORBIT_ELEMENTS_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/elements_reference.txt"
        LUNORBIT_LAMBERT_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/lambert_reference.txt")
endif()
# The synthetic SPK writer of the time-frames tests (spk_test_support.hpp).
target_include_directories(lunorbit_dynamics_tests PRIVATE "${PROJECT_SOURCE_DIR}/src/lunorbit-time-frames/tests")
target_compile_definitions(lunorbit_dynamics_tests PRIVATE
    LUNORBIT_DE432S_PATH="${LUNORBIT_DE432S}"
    LUNORBIT_GM_DE440_PATH="${LUNORBIT_GM_DE440}"
    LUNORBIT_PCK_PATH="${LUNORBIT_PCK00011}"
    LUNORBIT_SLICE_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/propagation_slice.json"
    LUNORBIT_DOP853_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/dop853_reference.txt"
    LUNORBIT_EVENT_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/event_reference.json"
    LUNORBIT_SLICE_MODEL_PATH="${CMAKE_CURRENT_SOURCE_DIR}/data/slice_model.yaml"
    LUNORBIT_MODEL_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/model.schema.json"
    LUNORBIT_UNIVERSE_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/universe.schema.json"
    LUNORBIT_TRAJECTORY_SCHEMA_PATH="${PROJECT_SOURCE_DIR}/schema/trajectory.schema.json"
    LUNORBIT_EIGEN5C_PATH="${LUNORBIT_EIGEN5C}"
    LUNORBIT_IERS_TABLES_DIR="${LUNORBIT_IERS_TABLES_DIR}"
    LUNORBIT_EOP_2026_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/finals2000A_2026.txt"
    LUNORBIT_EOP_2016_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/finals2000A_2016.txt"
    LUNORBIT_NRLMSISE00_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/nrlmsise00_reference.txt"
    LUNORBIT_NRLMSISE00_DAILY_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/nrlmsise00_daily_reference.txt"
    LUNORBIT_SPACE_WEATHER_2026_PATH="${CMAKE_CURRENT_SOURCE_DIR}/data/sw_2026.csv"
    LUNORBIT_SPACE_WEATHER_EXCERPT_PATH="${CMAKE_CURRENT_SOURCE_DIR}/data/sw_excerpt.csv"
    LUNORBIT_TIDES_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/tides_reference.txt"
    LUNORBIT_GRAVITY_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/gravity_reference.txt"
    LUNORBIT_DRAG_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/drag_reference.txt"
    LUNORBIT_BODIES_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/bodies_reference.txt"
    LUNORBIT_SGP4_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/sgp4_reference.txt"
    LUNORBIT_SRP_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/srp_reference.txt"
    LUNORBIT_THRUST_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/thrust_reference.txt"
    LUNORBIT_THREE_BODY_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/three_body_reference.txt"
    LUNORBIT_CONICS_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/conics_reference.txt"
    LUNORBIT_AVERAGED_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/averaged_reference.json"
    LUNORBIT_FORCE_REFERENCE_PATH="${PROJECT_SOURCE_DIR}/oracle/independent/data/force_reference.json"
    LUNORBIT_EOP_ZERO_2026_PATH="${CMAKE_CURRENT_SOURCE_DIR}/data/eop_zero_2026.txt")
# The same checks against the oracles that are not public, where their folder is there.
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/internal/CMakeLists.txt")
    add_subdirectory(internal)
endif()

# Prints the model-file schema or, given `universe`, the universe's; regenerates schema/model.schema.json (spec 0007,
# "JSON Schema") and schema/universe.schema.json (spec 0032 section 5.3).
add_executable(lunorbit_print_model_schema print_model_schema.cpp)
target_link_libraries(lunorbit_print_model_schema PRIVATE lunorbit::dynamics_host lunorbit_warnings)

if(LUNORBIT_PROFILE STREQUAL "onboard" AND CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    # On-board stack budget (ADR-0025, 128 KiB per call for C <= 24): GCC writes the probes' call graphs with frame
    # sizes (-fcallgraph-info=su) next to the object file; tools/check_stack.py adds up the deepest chains.
    add_library(lunorbit_dynamics_stack_probe OBJECT stack/stack_probe.cpp)
    target_link_libraries(lunorbit_dynamics_stack_probe PRIVATE lunorbit_dynamics lunorbit_warnings)
    set_target_properties(lunorbit_dynamics_stack_probe PROPERTIES CXX_STANDARD 23 CXX_STANDARD_REQUIRED ON)
    target_compile_options(lunorbit_dynamics_stack_probe PRIVATE -fno-exceptions -fno-rtti -fcallgraph-info=su -Wno-psabi)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_test(NAME lunorbit_stack_budget
        COMMAND "${Python3_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tools/check_stack.py"
                --budget 131072 --columns 8,16,24 --probes copropagation,contacts,staggered,stormer_cowell
                "$<TARGET_OBJECTS:lunorbit_dynamics_stack_probe>")
endif()
