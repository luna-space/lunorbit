// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A prediction for the conversion's tests (spec 0025 tests 1 to 5): the guide's model from a low orbit's state with
// a covariance, three hours, with or without a burn; written as products (spec 0017) in the frames and steps the
// tests compare the conversion with.
#include <cstdint>
#include <filesystem>
#include <numbers>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/products.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace conversion_test
{

using namespace lunorbit;
namespace tf = lunorbit::time_frames;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;

inline const dynamics::Model& model()
{
    static const dynamics::Model m =
        dynamics::load_model( std::filesystem::path{ LUNORBIT_EXAMPLES_DIR } / "leo_empirical.yaml" ).value();
    return m;
}

inline Tdb start()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2026-01-01T06:00:00 TDB" ).value();
}

// A burn 3617 s after the start: off the products' grid.
inline Tdb burn()
{
    return start() + tf::Duration::from_seconds( 3617 );
}

// Circular at 400 km, inclination 51.6 degrees, at the ascending node; 100 m and 0.1 m/s a priori.
inline estimation::Prediction prediction( bool with_burn )
{
    constexpr double mu = 398600.4415;
    const double r = 6378.137 + 400.0;
    const double v = std::sqrt( mu / r );
    const double inc = 51.6 * std::numbers::pi / 180.0;
    Vec6d x;
    x << r, 0.0, 0.0, 0.0, v * std::cos( inc ), v * std::sin( inc );
    Mat6d p = Mat6d::Zero();
    p.diagonal() << 1e-2, 2e-2, 3e-2, 1e-8, 2e-8, 3e-8;
    p( 0, 4 ) = p( 4, 0 ) = 3e-6;
    estimation::PredictionSettings s{ .to = start() + tf::Duration::from_hours( 3 ), .consider = { { "Cd", 0.2 } } };
    if ( with_burn )
    {
        s.manoeuvres = { estimation::Manoeuvre{ .epoch = burn(), .delta_v = Vec3d{ 0.0, 1e-4, 0.0 } } };
    }
    auto out = estimation::predict_from_state(
        model(), estimation::StateStart{ .epoch = start(), .x = x, .covariance = p }, s );
    REQUIRE( out );
    return std::move( *out );
}

inline const estimation::Prediction& coast()
{
    static const estimation::Prediction p = prediction( false );
    return p;
}

inline const estimation::Prediction& burnt()
{
    static const estimation::Prediction p = prediction( true );
    return p;
}

// The prediction as a product (spec 0017): UTC, a covariance at every fifth tag.
inline tf::Oem product(
    const estimation::Prediction& p, estimation::OemFrame frame, estimation::CovarianceFrame covariance,
    std::int64_t step = 60 )
{
    estimation::OemProductSettings s{ .start = p.from,
                                      .stop = p.to,
                                      .step = step,
                                      .frame = frame,
                                      .covariance_frame = covariance,
                                      .object_name = "TEST SAT",
                                      .object_id = "2026-001A",
                                      .originator = "LUNORBIT",
                                      .creation_date = tf::parse_time_tag( "2026-11-17T12:00:00" ).value() };
    if ( &p == &burnt() )
    {
        s.breaks = { burn() };
    }
    auto out = estimation::oem_product( p, s );
    INFO( ( out ? std::string{} : out.error().message ) );
    REQUIRE( out );
    return std::move( *out );
}

} // namespace conversion_test
