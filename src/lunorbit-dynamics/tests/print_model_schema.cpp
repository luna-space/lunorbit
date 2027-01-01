// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Prints the JSON Schema of model files (spec 0007, "JSON Schema") or, given `universe` or `trajectory`, of universe
// and trajectory documents (spec 0032 sections 5.3 and 6.1). The committed copies are regenerated with
//
//   build/gate/src/lunorbit-dynamics/tests/lunorbit_print_model_schema > schema/model.schema.json
//   build/gate/src/lunorbit-dynamics/tests/lunorbit_print_model_schema universe > schema/universe.schema.json
//   build/gate/src/lunorbit-dynamics/tests/lunorbit_print_model_schema trajectory > schema/trajectory.schema.json
//
// and test_model_config.cpp, test_universe_config.cpp and test_trajectory_config.cpp check that they are current.
#include <cstdio>
#include <exception>
#include <print>
#include <span>
#include <string_view>

#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"

int main( int argc, char** argv )
{
    try
    {
        const std::span arguments( argv, static_cast< std::size_t >( argc ) );
        const std::string_view kind = arguments.size() > 1 ? std::string_view{ arguments[1] } : "model";
        if ( kind == "model" )
        {
            std::print( "{}", lunorbit::dynamics::model_schema() );
        }
        else if ( kind == "universe" )
        {
            std::print( "{}", lunorbit::dynamics::universe_schema() );
        }
        else if ( kind == "trajectory" )
        {
            std::print( "{}", lunorbit::dynamics::trajectory_schema() );
        }
        else
        {
            std::println( stderr, "usage: lunorbit_print_model_schema [model|universe|trajectory]" );
            return 2;
        }
        return 0;
    }
    catch ( const std::exception& e )
    {
        std::fputs( e.what(), stderr );
        return 1;
    }
}
