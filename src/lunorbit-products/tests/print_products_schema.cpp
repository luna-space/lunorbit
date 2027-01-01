// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Prints the JSON Schema of passes files or of passes documents (spec 0022), of TLE descriptions or of their documents
// (spec 0023), of events descriptions or of their documents (spec 0024), of ephemeris conversions or of their
// documents (spec 0025). The committed copies are regenerated with
//
//   build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema passes > schema/passes.schema.json
//   build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema passes_result >
//   schema/passes_result.schema.json build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema tle >
//   schema/tle.schema.json build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema tle_result >
//   schema/tle_result.schema.json build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema events >
//   schema/events.schema.json build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema events_result >
//   schema/events_result.schema.json build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema ephemeris >
//   schema/ephemeris.schema.json build/gcc/src/lunorbit-products/tests/lunorbit_print_products_schema ephemeris_result
//   > schema/ephemeris_result.schema.json
//
// and test_passes_run.cpp checks that they are current.
#include <cstdio>
#include <exception>
#include <print>
#include <string_view>

#include "lunorbit/products/host/ephemeris_config.hpp"
#include "lunorbit/products/host/events_config.hpp"
#include "lunorbit/products/host/passes_config.hpp"
#include "lunorbit/products/host/tle_config.hpp"

int main( int argc, char** argv )
{
    try
    {
        const std::string_view which = argc > 1 ? argv[1] : "";
        if ( which == "passes" )
        {
            std::print( "{}", lunorbit::products::passes_schema() );
            return 0;
        }
        if ( which == "passes_result" )
        {
            std::print( "{}", lunorbit::products::passes_result_schema() );
            return 0;
        }
        if ( which == "tle" )
        {
            std::print( "{}", lunorbit::products::tle_schema() );
            return 0;
        }
        if ( which == "tle_result" )
        {
            std::print( "{}", lunorbit::products::tle_result_schema() );
            return 0;
        }
        if ( which == "events" )
        {
            std::print( "{}", lunorbit::products::events_schema() );
            return 0;
        }
        if ( which == "events_result" )
        {
            std::print( "{}", lunorbit::products::events_result_schema() );
            return 0;
        }
        if ( which == "ephemeris" )
        {
            std::print( "{}", lunorbit::products::ephemeris_schema() );
            return 0;
        }
        if ( which == "ephemeris_result" )
        {
            std::print( "{}", lunorbit::products::ephemeris_result_schema() );
            return 0;
        }
        std::println(
            stderr, "usage: {} passes|passes_result|tle|tle_result|events|events_result|ephemeris|ephemeris_result",
            argv[0] );
        return 2;
    }
    catch ( const std::exception& e )
    {
        std::fputs( e.what(), stderr );
        return 1;
    }
}
