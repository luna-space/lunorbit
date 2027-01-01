# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# lunorbit-math: scalar types, AD (lunad's, forwarded; ADR-0031), polynomials, interpolation (ADR-0005, 0006, 0010).
lunorbit_add_component(math)
target_link_libraries(lunorbit_math INTERFACE lunorbit::eigen lunorbit::lunad)

# Configuration files (tier H, compiled; spec 0007 "Files and API parity"): the field tables, readers, writers
# and schemas are headers in include/lunorbit/host/config/; the YAML reader is compiled here on rapidyaml.
add_library(lunorbit_config STATIC src/config_yaml.cpp)
add_library(lunorbit::config ALIAS lunorbit_config)
target_link_libraries(lunorbit_config PUBLIC lunorbit_math PRIVATE lunorbit_ryml lunorbit_warnings)
set_target_properties(lunorbit_config PROPERTIES POSITION_INDEPENDENT_CODE ON) # linked into the Python module

if(LUNORBIT_BUILD_TESTS AND NOT "math" IN_LIST LUNORBIT_SKIP_TESTS)
    add_subdirectory(tests)
endif()
