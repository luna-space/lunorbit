# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Third-party dependencies, pinned by version and hash (ADR-0020, ADR-0025).
include(FetchContent)

# Eigen 5.0.1 (MPL-2.0; ADR-0015). Header-only: Eigen's own CMake project is not configured
# (SOURCE_SUBDIR points to a directory that does not exist); lunorbit::eigen exposes the headers as a
# system include so that lunorbit's warning flags do not apply to them.
FetchContent_Declare(Eigen
    URL      https://gitlab.com/libeigen/eigen/-/archive/5.0.1/eigen-5.0.1.tar.gz
    URL_HASH SHA256=e9c326dc8c05cd1e044c71f30f1b2e34a6161a3b6ecf445d56b53ff1669e3dec
    DOWNLOAD_EXTRACT_TIMESTAMP ON
    SOURCE_SUBDIR do-not-configure)
FetchContent_MakeAvailable(Eigen)
add_library(lunorbit_eigen INTERFACE)
add_library(lunorbit::eigen ALIAS lunorbit_eigen)
target_include_directories(lunorbit_eigen SYSTEM INTERFACE "${eigen_SOURCE_DIR}")

# lunad (Luna Space's automatic differentiation: the dual numbers, the Real concept, vector duals, ADR-0031): a copy of
# a tagged release in third_party/lunad (tools/vendor_lunad.sh; the release in its VERSION file), header-only, with
# Eigen for its vector duals. lunorbit::math forwards its names (lunorbit/math/dual.hpp and the rest).
add_library(lunorbit_lunad INTERFACE)
add_library(lunorbit::lunad ALIAS lunorbit_lunad)
target_include_directories(lunorbit_lunad INTERFACE "${PROJECT_SOURCE_DIR}/third_party/lunad/include")
target_link_libraries(lunorbit_lunad INTERFACE lunorbit::eigen)

# LUNOPT (Luna Space's optimiser: the sparse SQP of spec 0028, its diagnosis, the dense SQP; ADR-0030): a copy of a
# tagged release in third_party/lunopt (tools/vendor_lunopt.sh; the release in its VERSION file), header-only on Eigen
# and, since 0.22.0, on lunad for its dual numbers: the copy in third_party/lunad, the same duals as lunorbit's own. A copy
# rather than a fetch: every build the same without the network.
# LUNORBIT_LUNOPT_SOURCE: a LUNOPT working tree in place of the copy, for LUNOPT's benchmarks alone (its docs/benchmarks.md,
# T3: a candidate change measured on lunorbit's transfers before it is tagged). Never in a
# release: a release builds against third_party/lunopt.
set(LUNORBIT_LUNOPT_SOURCE "" CACHE PATH "A LUNOPT working tree in place of third_party/lunopt (LUNOPT's benchmarks only)")
if(LUNORBIT_LUNOPT_SOURCE)
    set(_lunopt_include "${LUNORBIT_LUNOPT_SOURCE}/include")
    message(STATUS "lunorbit: LUNOPT from ${LUNORBIT_LUNOPT_SOURCE}, not third_party/lunopt")
else()
    set(_lunopt_include "${PROJECT_SOURCE_DIR}/third_party/lunopt/include")
endif()
add_library(lunorbit_lunopt INTERFACE)
add_library(lunorbit::lunopt ALIAS lunorbit_lunopt)
target_include_directories(lunorbit_lunopt INTERFACE "${_lunopt_include}")
target_link_libraries(lunorbit_lunopt INTERFACE lunorbit::eigen lunorbit::lunad)

# rapidyaml 0.16.0 (MIT; ADR-0011, ADR-0020): the single-header release, downloaded and checked here,
# compiled once (third_party/rapidyaml/rapidyaml.cpp) into lunorbit_ryml. Only the YAML reader of lunorbit::config
# includes it, so its types never reach lunorbit headers (ADR-0020 item 7). Its errors are exceptions, caught there.
set(_ryml_include "${CMAKE_BINARY_DIR}/_deps/rapidyaml/include")
set(_ryml_header "${_ryml_include}/rapidyaml.hpp")
set(_ryml_sha256 0d0b8076174cf62f034406b03529fda542ebc9a17506d3bd6d949aedc4bfa6ab)
set(_ryml_hash "")
if(EXISTS "${_ryml_header}")
    file(SHA256 "${_ryml_header}" _ryml_hash)
endif()
if(NOT _ryml_hash STREQUAL _ryml_sha256)
    file(DOWNLOAD
        https://github.com/biojppm/rapidyaml/releases/download/v0.16.0/rapidyaml.v0.16.0.singlehdr.hpp
        "${_ryml_header}"
        EXPECTED_HASH SHA256=${_ryml_sha256}
        TLS_VERIFY ON)
endif()
add_library(lunorbit_ryml STATIC "${PROJECT_SOURCE_DIR}/third_party/rapidyaml/rapidyaml.cpp")
target_include_directories(lunorbit_ryml SYSTEM PUBLIC "${_ryml_include}")
target_compile_definitions(lunorbit_ryml PUBLIC RYML_DEFAULT_CALLBACK_USES_EXCEPTIONS)
set_target_properties(lunorbit_ryml PROPERTIES POSITION_INDEPENDENT_CODE ON) # linked into the Python module

if(LUNORBIT_BUILD_TESTS)
    FetchContent_Declare(Catch2
        URL      https://github.com/catchorg/Catch2/archive/refs/tags/v3.16.1.tar.gz
        URL_HASH SHA256=d16bd1b8b2364918bd472cb216394acb93bde6784890df0d91bccfb3f28d777d
        DOWNLOAD_EXTRACT_TIMESTAMP ON
        SYSTEM)
    FetchContent_MakeAvailable(Catch2)
    list(APPEND CMAKE_MODULE_PATH "${catch2_SOURCE_DIR}/extras") # catch_discover_tests
endif()

# CALCEPH 5.0.1 (CeCILL-B option of its CeCILL-C/B/2.1 triple licence; ADR-0020). Built as a
# separate project (its CMake assumes to be the top-level project and always adds its own tests), only
# the C library target, without Fortran, and imported as lunorbit::calceph.
if(LUNORBIT_WITH_CALCEPH)
    include(ExternalProject)
    set(_calceph_prefix "${CMAKE_BINARY_DIR}/_deps/calceph")
    set(_calceph_lib "${_calceph_prefix}/lib/${CMAKE_STATIC_LIBRARY_PREFIX}calceph${CMAKE_STATIC_LIBRARY_SUFFIX}")
    # The archive is downloaded once into oracle/cache, as the test data below is (shared by all presets,
    # git-ignored, verified by hash): a new build directory does not wait on the publisher's server.
    set(_calceph_archive "${PROJECT_SOURCE_DIR}/oracle/cache/calceph-5.0.1.tar.gz")
    set(_calceph_sha256 923d5db2fca10636b64e5529552edf1de8bd3da1da3cc7ac963ae6c3895a31ae)
    set(_calceph_have "")
    if(EXISTS "${_calceph_archive}")
        file(SHA256 "${_calceph_archive}" _calceph_have)
    endif()
    if(NOT _calceph_have STREQUAL _calceph_sha256)
        message(STATUS "Downloading calceph-5.0.1.tar.gz (8.7 MB) into oracle/cache")
        file(DOWNLOAD https://www.imcce.fr/content/medias/recherche/equipes/asd/calceph/calceph-5.0.1.tar.gz
            "${_calceph_archive}" EXPECTED_HASH SHA256=${_calceph_sha256} TLS_VERIFY ON)
    endif()
    ExternalProject_Add(calceph_external
        URL      "${_calceph_archive}"
        URL_HASH SHA256=${_calceph_sha256}
        DOWNLOAD_EXTRACT_TIMESTAMP ON
        PREFIX "${_calceph_prefix}"
        CMAKE_ARGS
            -DCMAKE_BUILD_TYPE=Release
            -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
            -DCMAKE_C_FLAGS=-ffp-contract=off
            -DCMAKE_POSITION_INDEPENDENT_CODE=ON
            -DENABLE_FORTRAN=OFF
            -DBUILD_SHARED_LIBS=OFF
        BUILD_COMMAND ${CMAKE_COMMAND} --build <BINARY_DIR> --target calceph
        INSTALL_COMMAND
            ${CMAKE_COMMAND} -E make_directory "${_calceph_prefix}/include" "${_calceph_prefix}/lib"
            COMMAND ${CMAKE_COMMAND} -E copy <SOURCE_DIR>/src/calceph.h "${_calceph_prefix}/include/"
            COMMAND ${CMAKE_COMMAND} -E copy <BINARY_DIR>/src/libcalceph.a "${_calceph_lib}"
        BUILD_BYPRODUCTS "${_calceph_lib}"
        LOG_CONFIGURE ON
        LOG_BUILD ON)
    file(MAKE_DIRECTORY "${_calceph_prefix}/include")
    find_package(Threads REQUIRED)
    add_library(lunorbit_calceph STATIC IMPORTED GLOBAL)
    add_library(lunorbit::calceph ALIAS lunorbit_calceph)
    set_target_properties(lunorbit_calceph PROPERTIES IMPORTED_LOCATION "${_calceph_lib}")
    target_include_directories(lunorbit_calceph SYSTEM INTERFACE "${_calceph_prefix}/include")
    target_link_libraries(lunorbit_calceph INTERFACE Threads::Threads m)
    add_dependencies(lunorbit_calceph calceph_external)
endif()

# Test data: de432s.bsp (spec 0002), pck00011.tpc (spec 0008), gm_de440.tpc (spec 0032) and the Moon's frames (spec
# 0034) from NAIF, downloaded once into oracle/cache (shared by all presets, git-ignored) and verified by hash.
if(LUNORBIT_BUILD_TESTS)
    set(LUNORBIT_DE432S "${PROJECT_SOURCE_DIR}/oracle/cache/de432s.bsp")
    set(_de432s_sha256 363f32e14f5255359ac32c4d38080cf28ab55564a5e16696a75f63394b666e9b)
    if(EXISTS "${LUNORBIT_DE432S}")
        file(SHA256 "${LUNORBIT_DE432S}" _de432s_have)
    endif()
    if(NOT _de432s_have STREQUAL _de432s_sha256)
        message(STATUS "Downloading de432s.bsp (10.9 MB) into oracle/cache")
        file(DOWNLOAD https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de432s.bsp "${LUNORBIT_DE432S}"
            EXPECTED_HASH SHA256=${_de432s_sha256} TLS_VERIFY ON)
    endif()
    # pck00011.tpc, NAIF's generic text PCK: the IAU orientation models (spec 0008).
    set(LUNORBIT_PCK00011 "${PROJECT_SOURCE_DIR}/oracle/cache/pck00011.tpc")
    set(_pck_sha256 3dff7b1dbeceaa01f25467767d3fa25816051c85d162d1edf04acb310ee28bb1)
    if(EXISTS "${LUNORBIT_PCK00011}")
        file(SHA256 "${LUNORBIT_PCK00011}" _pck_have)
    endif()
    if(NOT _pck_have STREQUAL _pck_sha256)
        message(STATUS "Downloading pck00011.tpc (131 kB) into oracle/cache")
        file(DOWNLOAD https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/pck00011.tpc "${LUNORBIT_PCK00011}"
            EXPECTED_HASH SHA256=${_pck_sha256} TLS_VERIFY ON)
    endif()
    # de440s.bsp, DE440 from 1849 to 2150 (32.7 MB): the lunar work's ephemerides (spec 0034 34.6). The Earth's
    # tests keep DE432s, which their references were made with.
    set(LUNORBIT_DE440S "${PROJECT_SOURCE_DIR}/oracle/cache/de440s.bsp")
    set(_de440s_sha256 c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2)
    unset(_have)
    if(EXISTS "${LUNORBIT_DE440S}")
        file(SHA256 "${LUNORBIT_DE440S}" _have)
    endif()
    if(NOT _have STREQUAL _de440s_sha256)
        message(STATUS "Downloading de440s.bsp (32.7 MB) into oracle/cache")
        file(DOWNLOAD https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp "${LUNORBIT_DE440S}"
            EXPECTED_HASH SHA256=${_de440s_sha256} TLS_VERIFY ON)
    endif()
    # gm_de440.tpc, NAIF's GM values of DE440 (spec 0032 section 10.4: a barycentre's, BODY3_GM).
    set(LUNORBIT_GM_DE440 "${PROJECT_SOURCE_DIR}/oracle/cache/gm_de440.tpc")
    set(_gm_sha256 924ddf4fb9ead9fe8a1aa55780bcabde40b09d00065d58226e24b68d8092f140)
    unset(_have)
    if(EXISTS "${LUNORBIT_GM_DE440}")
        file(SHA256 "${LUNORBIT_GM_DE440}" _have)
    endif()
    if(NOT _have STREQUAL _gm_sha256)
        message(STATUS "Downloading gm_de440.tpc (12 kB) into oracle/cache")
        file(DOWNLOAD https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/gm_de440.tpc "${LUNORBIT_GM_DE440}"
            EXPECTED_HASH SHA256=${_gm_sha256} TLS_VERIFY ON)
    endif()
    # The Moon's frames (spec 0034): DE440's principal axes as a binary PCK (12.9 MB) and NAIF's frame kernel of the
    # Moon's frames (19 kB).
    set(LUNORBIT_MOON_PA_BPC "${PROJECT_SOURCE_DIR}/oracle/cache/moon_pa_de440_200625.bpc")
    set(LUNORBIT_MOON_FK "${PROJECT_SOURCE_DIR}/oracle/cache/moon_de440_250416.tf")
    foreach(_entry
            "pck;moon_pa_de440_200625.bpc;60cd55aa401ea2ea97360636f567554bfe4e37bb829f901b4460a455dfaf783f"
            "fk/satellites;moon_de440_250416.tf;a47c71e9c9f33796bdafb2c9d69a7ee447b6016ecad80f71cd6f3e479f9cf768")
        list(GET _entry 0 _directory)
        list(GET _entry 1 _name)
        list(GET _entry 2 _sha256)
        set(_file "${PROJECT_SOURCE_DIR}/oracle/cache/${_name}")
        set(_url "${_directory}/${_name}")
        unset(_have)
        if(EXISTS "${_file}")
            file(SHA256 "${_file}" _have)
        endif()
        if(NOT _have STREQUAL _sha256)
            message(STATUS "Downloading ${_url} into oracle/cache")
            file(DOWNLOAD "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/${_url}" "${_file}"
                EXPECTED_HASH SHA256=${_sha256} TLS_VERIFY ON)
        endif()
    endforeach()
    # IERS Conventions 2010, chapter 5: the IAU 2006/2000A series of the CIP X, Y and s + XY/2 (spec 0011).
    set(LUNORBIT_IERS_TABLES_DIR "${PROJECT_SOURCE_DIR}/oracle/cache")
    foreach(_entry
            "tab5.2a.txt;19549252df9eb77c8237dbf5b749de82b7fd7713a8b60b35371538cd36b6aa1d"
            "tab5.2b.txt;1f17a3a6ad0b468705b3323bfe72d0320ce996798ec7cba0cdde4405d88f14d9"
            "tab5.2d.txt;fe94c83e1ef6f92b15b3f007779ae70c0984c06ee45d5511b4c821ee9a0ecded")
        list(GET _entry 0 _name)
        list(GET _entry 1 _sha256)
        set(_file "${LUNORBIT_IERS_TABLES_DIR}/${_name}")
        unset(_have)
        if(EXISTS "${_file}")
            file(SHA256 "${_file}" _have)
        endif()
        if(NOT _have STREQUAL _sha256)
            message(STATUS "Downloading IERS ${_name} into oracle/cache")
            file(DOWNLOAD "https://iers-conventions.obspm.fr/content/chapter5/additional_info/${_name}" "${_file}"
                EXPECTED_HASH SHA256=${_sha256} TLS_VERIFY ON)
        endif()
    endforeach()
    # EIGEN-5C (GFZ/GRGS, degree 360, ICGEM format): the gravity field of the tests (spec 0012).
    set(LUNORBIT_EIGEN5C "${PROJECT_SOURCE_DIR}/oracle/cache/EIGEN-5C.gfc")
    set(_eigen5c_sha256 a32fb2d9a87500543f67b7965218e6e834f21b7e12c26875f57d909fa3861659)
    unset(_have)
    if(EXISTS "${LUNORBIT_EIGEN5C}")
        file(SHA256 "${LUNORBIT_EIGEN5C}" _have)
    endif()
    if(NOT _have STREQUAL _eigen5c_sha256)
        message(STATUS "Downloading EIGEN-5C.gfc (4.8 MB) from ICGEM into oracle/cache")
        file(DOWNLOAD
            "https://icgem.gfz.de/getmodel/gfc/fc51e0803271a9355bd55be4eea2790049c50a2e0a96a2077503da1df7db3bd0/EIGEN-5C.gfc"
            "${LUNORBIT_EIGEN5C}" EXPECTED_HASH SHA256=${_eigen5c_sha256} TLS_VERIFY ON)
    endif()
    # GL1800F (JPL's GRAIL field, degree 1800, in DE440's lunar principal axes; a PDS SHADR table of 198 MB) to degree
    # 200, beside EIGEN-5C (spec 0035 35.5): the table's first 2 476 844 bytes, its header (244 bytes) and the
    # records of degrees 1 to 200 (122 bytes each), by a range request.
    set(LUNORBIT_GL1800F "${PROJECT_SOURCE_DIR}/oracle/cache/gl1800f_200_sha.tab")
    set(_gl1800f_sha256 ff8fc2dd17ed2863862dda21b17542b399e8bb1af7ae0abaccfbb7ed45edefdb)
    unset(_have)
    if(EXISTS "${LUNORBIT_GL1800F}")
        file(SHA256 "${LUNORBIT_GL1800F}" _have)
    endif()
    if(NOT _have STREQUAL _gl1800f_sha256)
        message(STATUS "Downloading GL1800F to degree 200 (2.5 MB of the PDS table) into oracle/cache")
        file(DOWNLOAD
            "https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-5-rdr-v1/grail_1001/shadr/jggrx_1800f_sha.tab"
            "${LUNORBIT_GL1800F}" RANGE_END 2476843 EXPECTED_HASH SHA256=${_gl1800f_sha256} TLS_VERIFY ON)
    endif()
endif()
