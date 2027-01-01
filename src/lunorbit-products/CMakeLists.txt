# SPDX-License-Identifier: MPL-2.0
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
# not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
# lunorbit-products: products computed from an orbit (spec 0022), a component of its own, tier H (its entry points of
# fixed types compiled once in lunorbit::products_host, ADR-0033): ground station passes with light time, their files
# and the `lunorbit-passes` run; TLEs and OMMs (spec 0023); orbit events, eclipses and ground tracks (spec 0024); an
# ephemeris converted and a state as an OPM (spec 0025).
lunorbit_add_component(products)
target_link_libraries(lunorbit_products INTERFACE lunorbit::estimation_host)
# The entry points of fixed types compiled once (ADR-0033): the documents' readers, writers and schemas, the products
# (conversions, events, OPM and OMM, passes, TLEs and their fit) and their runs.
lunorbit_add_host_library(products SOURCES src/events_config.cpp src/passes_config.cpp src/tle_config.cpp
    src/ephemeris_config.cpp src/products.cpp src/events_run.cpp src/passes_run.cpp src/tle_run.cpp src/ephemeris_run.cpp)
# The runs record the version that wrote their documents.
target_compile_definitions(lunorbit_products_host PRIVATE LUNORBIT_VERSION="${PROJECT_VERSION}")

if(LUNORBIT_BUILD_TESTS AND NOT "products" IN_LIST LUNORBIT_SKIP_TESTS)
    add_subdirectory(tests)
endif()
