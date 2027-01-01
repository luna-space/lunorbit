// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Prints the JSON Schema of problem documents (spec 0032 section 7.5), or with `scenario` of scenario documents
// (section 7.7). The committed copies are regenerated with
//
//   build/gate/src/lunorbit-problem/tests/lunorbit_print_problem_schema > schema/problem.schema.json
//   build/gate/src/lunorbit-problem/tests/lunorbit_print_problem_schema scenario > schema/scenario.schema.json
//
// and test_problem_config.cpp and test_scenario.cpp check that they are current.
#include <cstddef>
#include <cstdio>
#include <exception>
#include <print>
#include <span>
#include <string_view>

#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/scenario.hpp"

int main( int argc, char** argv )
{
    try
    {
        const std::span< char* > args( argv, static_cast< std::size_t >( argc ) );
        const std::string_view which = args.size() > 1 ? std::string_view{ args[1] } : std::string_view{ "problem" };
        if ( which == "problem" )
        {
            std::print( "{}", lunorbit::problem::problem_schema() );
            return 0;
        }
        if ( which == "scenario" )
        {
            std::print( "{}", lunorbit::problem::scenario_schema() );
            return 0;
        }
        std::println( stderr, "usage: lunorbit_print_problem_schema [problem|scenario]" );
        return 2;
    }
    catch ( const std::exception& e )
    {
        std::fputs( e.what(), stderr );
        return 1;
    }
}
