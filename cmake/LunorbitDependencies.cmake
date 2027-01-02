# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# Third-party dependencies, pinned by version and hash (ADR-0020, ADR-0025).
include(FetchContent)

# lunorbit_fetch(<name> <sha256> [OPTIONAL] SIZE <text> [RANGE_END <n>] URLS <url>...): the file oracle/cache/<name>
# (git-ignored, shared by all presets), downloaded once and checked by its hash: a new build directory does not wait on
# its publisher's server. It comes from the first of its addresses that gives it; where none does, the configuration
# fails and says what each gave (OPTIONAL: says it alone). RANGE_END: the address's first bytes alone, to that one.
function(lunorbit_fetch name sha256)
    cmake_parse_arguments(PARSE_ARGV 2 _f "OPTIONAL" "SIZE;RANGE_END" "URLS")
    set(_path "${PROJECT_SOURCE_DIR}/oracle/cache/${name}")
    if(EXISTS "${_path}")
        file(SHA256 "${_path}" _have)
        if(_have STREQUAL sha256)
            return()
        endif()
    endif()
    set(_range "")
    if(DEFINED _f_RANGE_END)
        set(_range RANGE_END ${_f_RANGE_END})
    endif()
    string(RANDOM LENGTH 8 _mark) # presets configured side by side do not write one another's part
    set(_part "${_path}.${_mark}.part")
    set(_wrong "")
    foreach(_url IN LISTS _f_URLS)
        message(STATUS "Downloading ${name} (${_f_SIZE}) into oracle/cache from ${_url}")
        # A name of our own: the Internet Archive refuses a client that gives curl's.
        file(DOWNLOAD "${_url}" "${_part}" STATUS _status ${_range} TLS_VERIFY ON INACTIVITY_TIMEOUT 60
            HTTPHEADER "User-Agent: lunorbit-build")
        list(GET _status 0 _code)
        if(_code EQUAL 0)
            file(SHA256 "${_part}" _have)
            if(_have STREQUAL sha256)
                file(RENAME "${_part}" "${_path}")
                return()
            endif()
            string(APPEND _wrong "\n  ${_url}: another file (SHA256 ${_have})")
        else()
            list(GET _status 1 _text)
            string(APPEND _wrong "\n  ${_url}: ${_text}")
        endif()
        file(REMOVE "${_part}")
    endforeach()
    if(_f_OPTIONAL)
        message(STATUS "${name}: not fetched${_wrong}")
    else()
        message(SEND_ERROR "${name}: not fetched${_wrong}")
    endif()
endfunction()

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
    # IMCCE's archive, or, where its server does not answer, IMCCE's package on PyPI: the same C sources and build.
    set(_calceph_archive "${PROJECT_SOURCE_DIR}/oracle/cache/calcephpy-5.0.1.tar.gz")
    set(_calceph_sha256 30e880c2559c4e555dec42a707555c613e5dab455c339041960785529cdb1448)
    if(NOT EXISTS "${_calceph_archive}")
        set(_calceph_first "${PROJECT_SOURCE_DIR}/oracle/cache/calceph-5.0.1.tar.gz")
        set(_calceph_first_sha256 923d5db2fca10636b64e5529552edf1de8bd3da1da3cc7ac963ae6c3895a31ae)
        lunorbit_fetch(calceph-5.0.1.tar.gz ${_calceph_first_sha256} OPTIONAL SIZE "8.7 MB" URLS
            https://www.imcce.fr/content/medias/recherche/equipes/asd/calceph/calceph-5.0.1.tar.gz)
        if(EXISTS "${_calceph_first}")
            set(_calceph_archive "${_calceph_first}")
            set(_calceph_sha256 ${_calceph_first_sha256})
        else()
            lunorbit_fetch(calcephpy-5.0.1.tar.gz ${_calceph_sha256} SIZE "8.7 MB" URLS
                https://files.pythonhosted.org/packages/ae/20/3b7866a13265630e8881485f03d145716def63a47b7305e4c322dad11126/calcephpy-5.0.1.tar.gz)
        endif()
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

# The tests' data, each file by lunorbit_fetch. What a user's universe names is in lunorbit.data's catalogue too, by the
# same hashes and addresses (python/tests/test_data.py).
if(LUNORBIT_BUILD_TESTS)
    set(_cache "${PROJECT_SOURCE_DIR}/oracle/cache")
    set(_naif https://naif.jpl.nasa.gov/pub/naif/generic_kernels)
    # DE432s (spec 0002), which the Earth's tests' references were made with; DE440 from 1849 to 2150, the lunar
    # work's ephemerides (spec 0034 34.6).
    set(LUNORBIT_DE432S "${_cache}/de432s.bsp")
    lunorbit_fetch(de432s.bsp 363f32e14f5255359ac32c4d38080cf28ab55564a5e16696a75f63394b666e9b
        SIZE "10.9 MB" URLS ${_naif}/spk/planets/de432s.bsp)
    set(LUNORBIT_DE440S "${_cache}/de440s.bsp")
    lunorbit_fetch(de440s.bsp c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2
        SIZE "32.7 MB" URLS ${_naif}/spk/planets/de440s.bsp)
    # NAIF's generic text PCK, the IAU orientation models (spec 0008), and its GM values of DE440 (spec 0032 section
    # 10.4: a barycentre's, BODY3_GM).
    set(LUNORBIT_PCK00011 "${_cache}/pck00011.tpc")
    lunorbit_fetch(pck00011.tpc 3dff7b1dbeceaa01f25467767d3fa25816051c85d162d1edf04acb310ee28bb1
        SIZE "131 kB" URLS ${_naif}/pck/pck00011.tpc)
    set(LUNORBIT_GM_DE440 "${_cache}/gm_de440.tpc")
    lunorbit_fetch(gm_de440.tpc 924ddf4fb9ead9fe8a1aa55780bcabde40b09d00065d58226e24b68d8092f140
        SIZE "12 kB" URLS ${_naif}/pck/gm_de440.tpc)
    # The Moon's frames (spec 0034): DE440's principal axes as a binary PCK and NAIF's frame kernel of them.
    set(LUNORBIT_MOON_PA_BPC "${_cache}/moon_pa_de440_200625.bpc")
    lunorbit_fetch(moon_pa_de440_200625.bpc 60cd55aa401ea2ea97360636f567554bfe4e37bb829f901b4460a455dfaf783f
        SIZE "12.9 MB" URLS ${_naif}/pck/moon_pa_de440_200625.bpc)
    set(LUNORBIT_MOON_FK "${_cache}/moon_de440_250416.tf")
    lunorbit_fetch(moon_de440_250416.tf a47c71e9c9f33796bdafb2c9d69a7ee447b6016ecad80f71cd6f3e479f9cf768
        SIZE "19 kB" URLS ${_naif}/fk/satellites/moon_de440_250416.tf)
    # IERS Conventions 2010, chapter 5: the IAU 2006/2000A series of the CIP X, Y and s + XY/2 (spec 0011), from the
    # IERS or, byte for byte the same, from a tagged release of Orekit's source.
    set(LUNORBIT_IERS_TABLES_DIR "${_cache}")
    foreach(_entry
            "tab5.2a.txt;19549252df9eb77c8237dbf5b749de82b7fd7713a8b60b35371538cd36b6aa1d;150 kB"
            "tab5.2b.txt;1f17a3a6ad0b468705b3323bfe72d0320ce996798ec7cba0cdde4405d88f14d9;100 kB"
            "tab5.2d.txt;fe94c83e1ef6f92b15b3f007779ae70c0984c06ee45d5511b4c821ee9a0ecded;10 kB")
        list(GET _entry 0 _name)
        list(GET _entry 1 _sha256)
        list(GET _entry 2 _size)
        lunorbit_fetch(${_name} ${_sha256} SIZE ${_size} URLS
            https://iers-conventions.obspm.fr/content/chapter5/additional_info/${_name}
            https://raw.githubusercontent.com/CS-SI/Orekit/13.1/src/main/resources/assets/org/orekit/IERS-conventions/2010/${_name})
    endforeach()
    # EIGEN-5C (GFZ/GRGS, degree 360, ICGEM format): the gravity field of the tests (spec 0012), from ICGEM or, where its
    # server does not answer, the same bytes as the Internet Archive kept them from there (slower: a minute or two).
    set(LUNORBIT_EIGEN5C "${_cache}/EIGEN-5C.gfc")
    lunorbit_fetch(EIGEN-5C.gfc a32fb2d9a87500543f67b7965218e6e834f21b7e12c26875f57d909fa3861659 SIZE "4.8 MB" URLS
        https://icgem.gfz.de/getmodel/gfc/fc51e0803271a9355bd55be4eea2790049c50a2e0a96a2077503da1df7db3bd0/EIGEN-5C.gfc
        https://web.archive.org/web/20200704232329id_/http://icgem.gfz-potsdam.de/getmodel/gfc/fc51e0803271a9355bd55be4eea2790049c50a2e0a96a2077503da1df7db3bd0/EIGEN-5C.gfc)
    # GL1800F (JPL's GRAIL field, degree 1800, in DE440's lunar principal axes; a PDS SHADR table of 198 MB) to degree
    # 200, beside EIGEN-5C (spec 0035 35.5): the table's first 2 476 844 bytes, its header (244 bytes) and the
    # records of degrees 1 to 200 (122 bytes each), by a range request.
    set(LUNORBIT_GL1800F "${_cache}/gl1800f_200_sha.tab")
    lunorbit_fetch(gl1800f_200_sha.tab ff8fc2dd17ed2863862dda21b17542b399e8bb1af7ae0abaccfbb7ed45edefdb
        SIZE "2.5 MB of the PDS table" RANGE_END 2476843 URLS
        https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-5-rdr-v1/grail_1001/shadr/jggrx_1800f_sha.tab)
endif()
