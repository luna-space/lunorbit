// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Prints the JSON Schema of run files, of result documents or of error documents (spec 0018), of plan files and of
// plan documents (spec 0021). The committed copies are regenerated with
//
//   build/gcc/src/lunorbit-estimation/tests/lunorbit_print_run_schema run > schema/run.schema.json
//   build/gcc/src/lunorbit-estimation/tests/lunorbit_print_run_schema result > schema/result.schema.json
//   build/gcc/src/lunorbit-estimation/tests/lunorbit_print_run_schema error > schema/error.schema.json
//   build/gcc/src/lunorbit-estimation/tests/lunorbit_print_run_schema plan > schema/plan.schema.json
//   build/gcc/src/lunorbit-estimation/tests/lunorbit_print_run_schema plan_result > schema/plan_result.schema.json
//
// and test_run.cpp checks that they are current.
#include <cstdio>
#include <exception>
#include <print>
#include <string_view>

#include "lunorbit/estimation/host/plan_config.hpp"
#include "lunorbit/estimation/host/run_config.hpp"

int main( int argc, char** argv )
{
    try
    {
        const std::string_view which = argc > 1 ? argv[1] : "";
        if ( which == "run" )
        {
            std::print( "{}", lunorbit::estimation::run_schema() );
            return 0;
        }
        if ( which == "result" )
        {
            std::print( "{}", lunorbit::estimation::result_schema() );
            return 0;
        }
        if ( which == "error" )
        {
            std::print( "{}", lunorbit::estimation::error_schema() );
            return 0;
        }
        if ( which == "plan" )
        {
            std::print( "{}", lunorbit::estimation::plan_schema() );
            return 0;
        }
        if ( which == "plan_result" )
        {
            std::print( "{}", lunorbit::estimation::plan_result_schema() );
            return 0;
        }
        std::println( stderr, "usage: {} run|result|error|plan|plan_result", argv[0] );
        return 2;
    }
    catch ( const std::exception& e )
    {
        std::fputs( e.what(), stderr );
        return 1;
    }
}
