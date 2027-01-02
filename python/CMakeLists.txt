# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Python bindings (ADR-0004; spec 0007, "Python"): the extension module _lunorbit (nanobind), the package lunorbit and
# its tests. Needs a Python with development headers and nanobind (LUNORBIT_PYTHON; the presets use
# .venv-python in the source directory, see python/BUILDING.md).
find_package(Python 3.12 COMPONENTS Interpreter Development.Module OPTIONAL_COMPONENTS Development.SABIModule)
if(NOT Python_FOUND)
    message(WARNING "LUNORBIT_PYTHON: no Python 3.12+ with development headers; the bindings are not built")
    return()
endif()
execute_process(COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
    OUTPUT_VARIABLE nanobind_ROOT OUTPUT_STRIP_TRAILING_WHITESPACE RESULT_VARIABLE _nanobind_missing)
if(_nanobind_missing)
    message(WARNING "LUNORBIT_PYTHON: nanobind is not installed for ${Python_EXECUTABLE}; the bindings are not built")
    return()
endif()
find_package(nanobind CONFIG REQUIRED)

set(_package "${CMAKE_BINARY_DIR}/python/lunorbit")
# A build directory from before the stable ABI's module holds one built for its interpreter alone, which Python
# would import first (its suffix comes before .abi3.so) while the tests are meant for the one built now.
file(GLOB _lunorbit_stale "${_package}/_lunorbit.cpython-*.so")
if(_lunorbit_stale)
    file(REMOVE ${_lunorbit_stale})
endif()
# NOMINSIZE: nanobind otherwise adds -Os after the build type's flags, and the whole engine (header-only, compiled
# into these sources) then ran optimised for size: a LEO raise's collocation took 20.3 s on the wheel of 0.47.0 and
# 4.5 s without it (the same iterations and result), three days' flight in a 20 x 20 field 3.6 s against 2.4 s.
# STABLE_ABI: the module is built against Python's stable ABI of 3.12 (the first that nanobind takes), so that one
# file, _lunorbit.abi3.so, loads in that interpreter and every later one.
nanobind_add_module(_lunorbit STABLE_ABI NB_STATIC NOMINSIZE src/module.cpp src/estimation.cpp src/products.cpp
    src/runs.cpp src/stations.cpp src/elements.cpp src/passes.cpp src/tle.cpp src/events.cpp
    src/ephemeris.cpp src/scenario.cpp src/tables.cpp src/solver.cpp src/time.cpp src/intervals.cpp src/orbits.cpp
    src/printed.cpp src/tracking.cpp)
# The transfer design's bindings (spec 0028 to 0031) with LUNORBIT_TRANSFER_DESIGN alone (the release preset, the wheels).
if(LUNORBIT_TRANSFER_DESIGN)
    target_sources(_lunorbit PRIVATE src/transfers.cpp)
    target_compile_definitions(_lunorbit PRIVATE LUNORBIT_PYTHON_TRANSFERS=1)
endif()
target_link_libraries(_lunorbit PRIVATE lunorbit::products_host lunorbit_warnings)
set_target_properties(_lunorbit PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${_package}")
target_compile_definitions(_lunorbit PRIVATE LUNORBIT_VERSION="${PROJECT_VERSION}")
# LUNORBIT_UNITY_BUILD: the bindings four files a unit (the engine's code they share optimised once a unit), each file's
# names in its own lunorbit_unity_id.
if(LUNORBIT_UNITY_BUILD)
    set_target_properties(_lunorbit PROPERTIES UNITY_BUILD ON UNITY_BUILD_BATCH_SIZE 4 UNITY_BUILD_UNIQUE_ID lunorbit_unity_id)
endif()
# Spec 0029: the GPU's batches where lunorbit is built with CUDA (lunorbit.cuda; device="gpu").
if(TARGET lunorbit::gpu)
    target_link_libraries(_lunorbit PRIVATE lunorbit::gpu)
    target_compile_definitions(_lunorbit PRIVATE LUNORBIT_PYTHON_CUDA=1)
endif()
# GCC 16.2's libstdc++ is newer than the system's, which Python may have loaded already (numpy): link it into the
# module, with its symbols hidden. LUNORBIT_SHARED_LIBGCC (the manylinux wheels): GCC's unwinder from the system's
# libgcc_s, which every manylinux platform has, in place of GCC 16's linked in, whose _dl_find_object needs glibc 2.35
# (RHEL 9's 2.34 carries it backported, but pip reads 2.34 and refuses a wheel tagged 2.35); tools/manylinux/build.sh
# points -lgcc_s at the image's system libgcc_s, GCC 16's being too new for the manylinux_2_34 policy.
option(LUNORBIT_SHARED_LIBGCC "The Python module with the system's libgcc_s (the manylinux wheels)" OFF)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    if(LUNORBIT_SHARED_LIBGCC)
        target_link_options(_lunorbit PRIVATE -static-libstdc++ -shared-libgcc -Wl,--exclude-libs,ALL)
    else()
        target_link_options(_lunorbit PRIVATE -static-libstdc++ -static-libgcc -Wl,--exclude-libs,ALL)
    endif()
endif()
# nanobind's headers as system headers, so that lunorbit's warning flags apply to the bindings only (its library
# for the stable ABI is a target of its own name).
set_target_properties(nanobind-static-abi3 PROPERTIES SYSTEM ON)
# GCC 16 optimising (the gate preset's -O2) sees nanobind's argument casters' std::optional members as maybe
# uninitialized where they are inlined into the bindings: false positives in nanobind's code paths, not lunorbit's.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    target_compile_options(_lunorbit PRIVATE -Wno-maybe-uninitialized)
endif()
# A module that has left the package would stay in the build tree as the copy of an earlier configure, and be imported
# from there by the tests: a copy whose source is gone is removed.
file(GLOB _lunorbit_copies "${_package}/*.py")
foreach(_copy IN LISTS _lunorbit_copies)
    cmake_path(GET _copy FILENAME _name)
    if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/lunorbit/${_name}")
        file(REMOVE "${_copy}")
    endif()
endforeach()
configure_file(lunorbit/__init__.py "${_package}/__init__.py" COPYONLY)
configure_file(lunorbit/cli.py "${_package}/cli.py" COPYONLY)
configure_file(lunorbit/plan_cli.py "${_package}/plan_cli.py" COPYONLY)
configure_file(lunorbit/passes_cli.py "${_package}/passes_cli.py" COPYONLY)
configure_file(lunorbit/tle_cli.py "${_package}/tle_cli.py" COPYONLY)
configure_file(lunorbit/events_cli.py "${_package}/events_cli.py" COPYONLY)
configure_file(lunorbit/ephemeris_cli.py "${_package}/ephemeris_cli.py" COPYONLY)
configure_file(lunorbit/data_cli.py "${_package}/data_cli.py" COPYONLY)
configure_file(lunorbit/config.py "${_package}/config.py" COPYONLY)
configure_file(lunorbit/three_body.py "${_package}/three_body.py" COPYONLY)
configure_file(lunorbit/manifolds.py "${_package}/manifolds.py" COPYONLY)
configure_file(lunorbit/od.py "${_package}/od.py" COPYONLY)
configure_file(lunorbit/orbits.py "${_package}/orbits.py" COPYONLY)
configure_file(lunorbit/plan.py "${_package}/plan.py" COPYONLY)
configure_file(lunorbit/_earth_orbits.py "${_package}/_earth_orbits.py" COPYONLY)
configure_file(lunorbit/_patched_conic.py "${_package}/_patched_conic.py" COPYONLY)
configure_file(lunorbit/problem.py "${_package}/problem.py" COPYONLY)
configure_file(lunorbit/products.py "${_package}/products.py" COPYONLY)
configure_file(lunorbit/transfer.py "${_package}/transfer.py" COPYONLY)
configure_file(lunorbit/_drafts.py "${_package}/_drafts.py" COPYONLY)
configure_file(lunorbit/_burns.py "${_package}/_burns.py" COPYONLY)
configure_file(lunorbit/_scans.py "${_package}/_scans.py" COPYONLY)
configure_file(lunorbit/events.py "${_package}/events.py" COPYONLY)
configure_file(lunorbit/time.py "${_package}/time.py" COPYONLY)
# lunorbit.data (spec 0042 section 4.7: the public data files' catalogue and their fetch), and in its folder the seed
# of JPL's Earth-Moon periodic orbits (spec 0033 33.6), package data.
configure_file(lunorbit/data/__init__.py "${_package}/data/__init__.py" COPYONLY)
configure_file(lunorbit/data/jpl_earth_moon.csv "${_package}/data/jpl_earth_moon.csv" COPYONLY)

# The wheel (pyproject.toml, ADR-0004, ADR-0029): scikit-build-core packages python/lunorbit and installs the module next
# to its __init__.py.
if(SKBUILD)
    install(TARGETS _lunorbit LIBRARY DESTINATION lunorbit)
endif()

if(NOT LUNORBIT_BUILD_TESTS)
    return()
endif()

# One test per file, "python_bindings: test_<name>", so that ctest runs them side by side. The optimisations
# (transfers, attitude) take minutes even optimised: regression tests, which only the release preset runs
# (CMakePresets.json), one test per class, "python_bindings: test_<name>.<Class>", so that the full gate's pool runs
# their classes side by side too (2026-12-12: test_transfers took 105 s as one).
file(GLOB _lunorbit_python_tests CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tests/test_*.py")
if(NOT LUNORBIT_TRANSFER_DESIGN)
    list(FILTER _lunorbit_python_tests EXCLUDE REGEX "/test_(attitude|full_shooting|low_thrust_moon|samples|transfers|transfer_tables)\\.py$")
endif()
set(_lunorbit_python_regression test_attitude test_low_thrust_moon test_transfers)
foreach(_file IN LISTS _lunorbit_python_tests)
    get_filename_component(_module "${_file}" NAME_WE)
    set(_names "${_module}")
    if(_module IN_LIST _lunorbit_python_regression)
        file(STRINGS "${_file}" _classes REGEX "^class [A-Za-z0-9_]+\\(unittest\\.TestCase\\):")
        if(_classes)
            list(TRANSFORM _classes REPLACE "^class ([A-Za-z0-9_]+).*" "${_module}.\\1" OUTPUT_VARIABLE _names)
        endif()
    endif()
    foreach(_name IN LISTS _names)
        set(_select "")
        if(NOT _name STREQUAL _module)
            string(REPLACE "${_module}." "" _class "${_name}")
            set(_select -k "*.${_class}.*")
        endif()
        add_test(NAME "python_bindings: ${_name}"
            COMMAND "${Python_EXECUTABLE}" -m unittest discover -s "${CMAKE_CURRENT_SOURCE_DIR}/tests"
                    -p "${_module}.py" ${_select} -v)
        set_tests_properties("python_bindings: ${_name}" PROPERTIES ENVIRONMENT
            "PYTHONPATH=${CMAKE_BINARY_DIR}/python;LUNORBIT_DE432S=${LUNORBIT_DE432S};LUNORBIT_DE440S=${LUNORBIT_DE440S};LUNORBIT_SOURCE_DIR=${PROJECT_SOURCE_DIR};LUNORBIT_IERS_TABLES_DIR=${LUNORBIT_IERS_TABLES_DIR}")
        if(_module IN_LIST _lunorbit_python_regression)
            set_tests_properties("python_bindings: ${_name}" PROPERTIES LABELS regression)
        endif()
    endforeach()
endforeach()

# The example behind docs/guide/python.md.
add_test(NAME example_python
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/model.py" "${PROJECT_SOURCE_DIR}/oracle/cache"
            "${PROJECT_SOURCE_DIR}/examples/earth_orbit.yaml")
set_tests_properties(example_python PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")

# The example behind docs/guide/getting-started.md and python/README.md (spec 0042 section 4.7): its second part in a
# folder as `lunorbit-data fetch data` leaves one, made here of the files the configuration already has (the Earth
# orientation parameters a file of the repository's: the fetched one is IERS's of the day).
set(_first "${CMAKE_BINARY_DIR}/examples/first")
file(MAKE_DIRECTORY "${_first}/data")
configure_file("${PROJECT_SOURCE_DIR}/examples/scenario/first/earth.yaml" "${_first}/earth.yaml" COPYONLY)
foreach(_file "${LUNORBIT_GM_DE440}" "${LUNORBIT_PCK00011}" "${LUNORBIT_DE440S}" "${LUNORBIT_EIGEN5C}"
        "${LUNORBIT_IERS_TABLES_DIR}/tab5.2a.txt" "${LUNORBIT_IERS_TABLES_DIR}/tab5.2b.txt"
        "${LUNORBIT_IERS_TABLES_DIR}/tab5.2d.txt")
    get_filename_component(_name "${_file}" NAME)
    file(CREATE_LINK "${_file}" "${_first}/data/${_name}" SYMBOLIC)
endforeach()
file(CREATE_LINK "${PROJECT_SOURCE_DIR}/oracle/independent/data/finals2000A_2026.txt"
    "${_first}/data/finals2000A.all" SYMBOLIC)
add_test(NAME example_python_first
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/first.py" "${_first}")
set_tests_properties(example_python_first PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")

# The example behind docs/guide/time.md (the interface's acceptance script A1, ADR-0036).
add_test(NAME example_python_time COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/time.py")
set_tests_properties(example_python_time PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")

# The example behind docs/guide/universe.md (the interface's acceptance script A2, ADR-0036).
add_test(NAME example_python_universe COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/universe.py")
set_tests_properties(example_python_universe PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")

# The examples behind docs/guide/flights.md (the interface's acceptance scripts A4, A7, A6 and A5, ADR-0036).
foreach(example orbit burns contacts partials)
    add_test(NAME example_python_${example}
        COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/${example}.py")
    set_tests_properties(example_python_${example} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
endforeach()

# The examples behind docs/guide/orbits.md (the interface's acceptance scripts A3 and A9, ADR-0036).
foreach(example elements porkchop sun_synchronous)
    add_test(NAME example_python_${example}
        COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/${example}.py")
    set_tests_properties(example_python_${example} PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
endforeach()

# The example behind docs/guide/problems.md (the interface's acceptance script A8, ADR-0036).
add_test(NAME example_python_targeting
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/targeting.py")
set_tests_properties(example_python_targeting PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")

# The example behind docs/guide/od.md (the interface's acceptance script A10, ADR-0036).
add_test(NAME example_python_orbit_determination
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/orbit_determination.py")
set_tests_properties(example_python_orbit_determination PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")

# The example behind docs/guide/tracking.md.
add_test(NAME example_python_station_tracking
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/station_tracking.py")
set_tests_properties(example_python_station_tracking PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
add_test(NAME example_python_laser_ranging
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/laser_ranging.py")
set_tests_properties(example_python_laser_ranging PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
add_test(NAME example_python_lunar_tracking
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/lunar_tracking.py")
set_tests_properties(example_python_lunar_tracking PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")

# The example behind docs/guide/products.md (the interface's acceptance script A11, ADR-0036).
add_test(NAME example_python_products
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/products.py")
set_tests_properties(example_python_products PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")

# The example behind docs/guide/planning.md.
add_test(NAME example_python_planning
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/planning.py"
            "${PROJECT_SOURCE_DIR}/examples/leo_plan.yaml" --out "${CMAKE_CURRENT_BINARY_DIR}/plan_out")
set_tests_properties(example_python_planning PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")

# The example behind docs/guide/scenarios.md.
add_test(NAME example_python_scenario
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/scenario.py"
            "${PROJECT_SOURCE_DIR}/examples/scenario/scenario.yaml")
set_tests_properties(example_python_scenario PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
# Section 1 of docs/guide/three-body.md: the Earth and the Moon.
add_test(NAME example_python_scenario_earth_moon
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/scenario_earth_moon.py"
            "${PROJECT_SOURCE_DIR}/examples/scenario/earth_moon/scenario.yaml")
set_tests_properties(example_python_scenario_earth_moon PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
# Sections 2 to 4 of docs/guide/three-body.md: the circular problem, its families, their manifolds.
add_test(NAME example_python_scenario_cr3bp
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/scenario_cr3bp.py"
            "${PROJECT_SOURCE_DIR}/examples/scenario/cr3bp")
set_tests_properties(example_python_scenario_cr3bp PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
add_test(NAME example_python_scenario_periodic_orbits
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/scenario_periodic_orbits.py"
            --out "${CMAKE_CURRENT_BINARY_DIR}/orbits_out")
set_tests_properties(example_python_scenario_periodic_orbits PROPERTIES ENVIRONMENT
    "PYTHONPATH=${CMAKE_BINARY_DIR}/python;MPLBACKEND=Agg")
add_test(NAME example_python_scenario_manifolds
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/scenario_manifolds.py"
            --out "${CMAKE_CURRENT_BINARY_DIR}/manifolds_out")
set_tests_properties(example_python_scenario_manifolds PROPERTIES ENVIRONMENT
    "PYTHONPATH=${CMAKE_BINARY_DIR}/python;MPLBACKEND=Agg")
add_test(NAME example_python_scenario_moon
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/scenario_moon.py"
            "${PROJECT_SOURCE_DIR}/examples/scenario/moon")
set_tests_properties(example_python_scenario_moon PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
# Section 2 of docs/guide/moon.md: transfers to the Moon.
add_test(NAME example_python_scenario_transfer
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/scenario_transfer.py"
            "${PROJECT_SOURCE_DIR}/examples/scenario/cr3bp")
set_tests_properties(example_python_scenario_transfer PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
# Section 3 of docs/guide/moon.md: eclipses and the Sun's geometry.
add_test(NAME example_python_scenario_eclipses
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/scenario_eclipses.py"
            "${PROJECT_SOURCE_DIR}/examples/scenario/moon")
set_tests_properties(example_python_scenario_eclipses PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
# docs/guide/guesses.md: a guess tool of one's own, scanned, and its impulses made finite burns.
add_test(NAME example_python_scenario_guess
    COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/scenario_guess.py"
            --out "${CMAKE_CURRENT_BINARY_DIR}/guess_out")
set_tests_properties(example_python_scenario_guess PROPERTIES ENVIRONMENT
    "PYTHONPATH=${CMAKE_BINARY_DIR}/python;MPLBACKEND=Agg")
# The example behind docs/guide/transfers.md (the interface's acceptance script A12, ADR-0036), on the transfer
# design's bindings.
if(LUNORBIT_TRANSFER_DESIGN)
    add_test(NAME example_python_transfer
        COMMAND "${Python_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/examples/transfer.py")
    set_tests_properties(example_python_transfer PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python")
endif()
