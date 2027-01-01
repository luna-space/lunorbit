// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// std::format support (lunorbit/dynamics/host/format.hpp).
#include <format>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/format.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/time_frames/daf.hpp"

namespace lunorbit_unity_id
{

TEST_CASE( "std::format: integration status and errors", "[format]" )
{
    using lunorbit::dynamics::IntegrationError;
    using lunorbit::dynamics::IntegrationStatus;
    using lunorbit::time_frames::DafError;
    CHECK( std::format( "{}", IntegrationStatus::TooManySteps ) == "maximum number of steps exceeded" );
    const IntegrationError< DafError > failed{ .status = IntegrationStatus::DynamicsFailed,
                                               .dynamics = DafError::NoCoverage };
    CHECK(
        std::format( "{}", failed ) ==
        std::format( "the dynamics failed: {}", lunorbit::time_frames::describe( DafError::NoCoverage ) ) );
    const IntegrationError< lunorbit::dynamics::NoError > invalid{ .status = IntegrationStatus::InvalidSettings };
    CHECK( std::format( "{}", invalid ) == "invalid integrator settings" );
}

TEST_CASE( "std::format: model errors", "[format][model]" )
{
    using lunorbit::dynamics::ModelError;
    using lunorbit::dynamics::ModelErrorKind;
    using lunorbit::time_frames::DafError;
    CHECK( std::format( "{}", ModelError{ .kind = ModelErrorKind::OutOfSpan } ) == "epoch outside the model's span" );
    CHECK(
        std::format( "{}", ModelError{ .kind = ModelErrorKind::Ephemeris, .ephemeris = DafError::NoCoverage } ) ==
        lunorbit::time_frames::describe( DafError::NoCoverage ) );
}

} // namespace lunorbit_unity_id
