// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// std::format support (lunorbit/time_frames/host/format.hpp).
#include <format>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/format.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit_unity_id
{

using lunorbit::time_frames::Duration;
using lunorbit::time_frames::TimeScale;
using namespace lunorbit::time_frames::literals;

TEST_CASE( "std::format: durations, exact or rounded", "[format]" )
{
    CHECK( std::format( "{}", 1.25_s ) == "1.25 s" );
    CHECK( std::format( "{}", 90_min ) == "5400 s" );
    CHECK( std::format( "{}", -1.25_s ) == "-1.25 s" );
    CHECK( std::format( "{}", 0.000000000000000001_s ) == "0.000000000000000001 s" );
    CHECK( std::format( "{}", Duration{} ) == "0 s" );
    CHECK( std::format( "{:.3}", 1.25_s ) == "1.250 s" );
    CHECK( std::format( "{:.1}", 1.25_s ) == "1.3 s" );   // ties toward the later epoch
    CHECK( std::format( "{:.1}", -1.25_s ) == "-1.2 s" ); // likewise
    CHECK( std::format( "{:.0}", 0.5_s ) == "1 s" );
    CHECK( std::format( "{:.0}", -0.4_s ) == "0 s" );

    const Duration d = 1_s;
    std::string unused;
    CHECK_THROWS_AS( unused = std::vformat( "{:x}", std::make_format_args( d ) ), std::format_error );
    CHECK_THROWS_AS( unused = std::vformat( "{:.19}", std::make_format_args( d ) ), std::format_error );
}

TEST_CASE( "std::format: epochs, scales and errors", "[format]" )
{
    const auto t = lunorbit::time_frames::parse_epoch< TimeScale::TDB >( "2026-01-01T01:32:24.1879763 TDB" ).value();
    CHECK( std::format( "{}", t ) == "2026-01-01T01:32:24.187976300 TDB" );
    CHECK( std::format( "{:.3}", t ) == "2026-01-01T01:32:24.188 TDB" );
    CHECK( std::format( "{:.0}", t ) == "2026-01-01T01:32:24 TDB" );
    CHECK( std::format( "{}", TimeScale::TDB ) == "TDB" );
    CHECK( std::format( "{:>5}", TimeScale::TT ) == "   TT" );
    CHECK(
        std::format( "{}", lunorbit::time_frames::DafError::NoCoverage ) ==
        lunorbit::time_frames::describe( lunorbit::time_frames::DafError::NoCoverage ) );
    CHECK(
        std::format( "{}", lunorbit::time_frames::TimeError::Syntax ) ==
        lunorbit::time_frames::describe( lunorbit::time_frames::TimeError::Syntax ) );
}

} // namespace lunorbit_unity_id
