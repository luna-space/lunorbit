// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The averaged design's tables (spec 0032 section 6.7, increment 3.9): spec 0028's setups written and read back the
// same, the values that NaN marks as free left out, Eigen's fixed-size matrices as sequences, the choices by name.
#include <cmath>
#include <expected>
#include <format>
#include <limits>
#include <numbers>
#include <string>
#include <string_view>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/averaged_config.hpp"
#include "lunorbit/dynamics/host/integrate_config.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/problem/host/transfer_config.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace pr = lunorbit::problem;
namespace cfg = lunorbit::config;

constexpr double nan = std::numeric_limits< double >::quiet_NaN();
constexpr double deg = std::numbers::pi / 180.0;

// A value of T as YAML (a mapping), and T read from YAML.
template< class T >
[[nodiscard]] std::string text_of( const T& v )
{
    return cfg::emit_yaml( cfg::write( v ) );
}

template< class T >
[[nodiscard]] std::expected< T, std::string > read_as( std::string_view yaml )
{
    const auto tree = cfg::parse_yaml( yaml, "setup.yaml" );
    if ( !tree )
    {
        return std::unexpected{ std::format( "{}", tree.error() ) };
    }
    T out{};
    cfg::ReadContext c{ .file = "setup.yaml" };
    if ( auto r = cfg::read( *tree, "", out, c ); !r )
    {
        return std::unexpected{ std::format( "{}", r.error() ) };
    }
    return out;
}

template< class T >
[[nodiscard]] T round_trip( const T& v )
{
    const std::string text = text_of( v );
    INFO( text );
    const auto back = read_as< T >( text );
    if ( !back )
    {
        FAIL( back.error() );
    }
    return *back;
}

// A model with every field away from its default.
[[nodiscard]] dyn::AveragedModel model()
{
    lunorbit::Mat3d frame;
    frame << 1.0, 0.0, 0.0, 0.0, std::cos( 0.4 ), std::sin( 0.4 ), 0.0, -std::sin( 0.4 ), std::cos( 0.4 );
    return dyn::AveragedModel{
        .mu = 398600.4415,
        .j2 = 1.0826359e-3,
        .radius = 6378.1363,
        .thrust = 1.5e-5,
        .exhaust = 14.7,
        .samples = 64,
        .fraction = 0.8,
        .switch_width = 0.07,
        .placement = dyn::Placement::Effectivity,
        .pointing_r = 1e-3,
        .pointing_t = -2e-3,
        .pointing_n = 3e-3,
        .bias_p = 1e-9,
        .bias_f = 2e-12,
        .bias_g = -3e-12,
        .bias_h = 4e-13,
        .bias_k = -5e-13,
        .j3 = -2.5e-6,
        .drag = { .cd_area = 2.2e-5,
                  .reference_height = 400.0,
                  .reference_density = 3.7e-3,
                  .scale_height = 58.5,
                  .rotation = 7.292115e-5,
                  .flattening = 1.0 / 298.257 },
        .bodies = { .sun = 1.32712440041e11, .moon = 4902.800066, .epoch = 9.5e8, .frame = frame },
        .eclipses = true,
        .shadow_width = 2.0,
        .sun_exclusion = 10.0 * deg,
        .exclusion_width = 1.5
    };
}

[[nodiscard]] pr::TransferTarget target()
{
    return pr::TransferTarget{ .a = 42164.0,
                               .e = 1e-4,
                               .i = 0.1 * deg,
                               .aop = 0.3,
                               .raan = 1.2,
                               .tolerance_a = 1e-2,
                               .tolerance_e = 1e-5,
                               .tolerance_i = 1e-5,
                               .node_rate = 1e-7,
                               .perigee_rate = -2e-7,
                               .a_min = 42000.0,
                               .a_max = 42300.0,
                               .e_min = 0.0,
                               .e_max = 1e-3,
                               .i_min = 0.0,
                               .i_max = 0.2 * deg };
}

} // namespace

TEST_CASE(
    "The averaged model's table: written and read back the same (spec 0032 increment 3.9)", "[config][transfer]" )
{
    const dyn::AveragedModel m = model();
    CHECK( cfg::same( round_trip( m ), m ) );
    const std::string text = text_of( m );
    INFO( text );
    CHECK( text.find( "placement: effectivity" ) != std::string::npos );
    CHECK( text.find( "frame:\n" ) != std::string::npos );
    // The defaults left out: a model of its required fields alone.
    const dyn::AveragedModel plain{ .mu = 398600.4415, .thrust = 1e-5, .exhaust = 15.0 };
    const std::string short_text = text_of( plain );
    CHECK( short_text == "mu: 398600.4415 km^3/s^2\nthrust: 1e-05 kN\nexhaust: 15 km/s\n" );
    CHECK( cfg::same( round_trip( plain ), plain ) );
    // A frame's row of the wrong length and a frame of two rows, at their keys.
    const auto short_row = read_as< dyn::AveragedBodies >( "frame:\n  - - 1\n    - 0\n  - - 0\n    - 1\n    - 0\n"
                                                           "  - - 0\n    - 0\n    - 1\n" );
    REQUIRE( !short_row );
    CHECK( short_row.error() == "setup.yaml:2:5: config: frame[0]: expected 3 numbers, not 2" );
    const auto two_rows =
        read_as< dyn::AveragedBodies >( "frame:\n  - - 1\n    - 0\n    - 0\n  - - 0\n    - 1\n    - 0\n" );
    REQUIRE( !two_rows );
    CHECK( two_rows.error() == "setup.yaml:1:1: config: frame: expected 3 rows, not 2" );
    // A choice by name, with the nearest.
    const auto placement =
        read_as< dyn::AveragedModel >( "mu: 398600 km^3/s^2\nthrust: 1 mN\nexhaust: 15 km/s\nplacement: node\n" );
    REQUIRE( !placement );
    CHECK(
        placement.error().find( "unknown choice 'node' (one of: nodes, effectivity); did you mean 'nodes'?" ) !=
        std::string::npos );
}

TEST_CASE(
    "The target's table: free values left out and NaN after the read (spec 0032 increment 3.9)", "[config][transfer]" )
{
    const pr::TransferTarget full = target();
    CHECK( cfg::same( round_trip( full ), full ) );
    // a, the node, the argument of perigee and the ranges free or open: their keys left out.
    const pr::TransferTarget t{ .a = nan, .e = 0.0, .i = 0.0 };
    const std::string text = text_of( t );
    CHECK( text == "e: 0\ni: 0 rad\n" );
    const pr::TransferTarget back = round_trip( t );
    CHECK( std::isnan( back.a ) );
    CHECK( std::isnan( back.aop ) );
    CHECK( std::isnan( back.raan ) );
    CHECK( std::isnan( back.i_max ) );
    CHECK( back.e == 0.0 );
    CHECK( cfg::same( back, t ) );
    // A path constraint by its function's name, its bounds open where left out.
    const auto sun = read_as< pr::PathConstraint >( "function: sun_angle\nmin: 0.2\nplaces:\n  - 0\n  - 0.5\n" );
    REQUIRE( sun );
    CHECK( sun->function == pr::PathFunction::SunAngle );
    CHECK( sun->min == 0.2 );
    CHECK( std::isnan( sun->max ) );
    CHECK( sun->places == std::vector{ 0.0, 0.5 } );
    const auto unknown = read_as< pr::PathConstraint >( "function: perigee_radiu\n" );
    REQUIRE( !unknown );
    CHECK( unknown.error().find( "did you mean 'perigee_radius'?" ) != std::string::npos );
}

TEST_CASE(
    "The setups' tables: a transfer and a transfer of phases written and read back the same (spec 0032 "
    "increment 3.9)",
    "[config][transfer]" )
{
    pr::TransferSetup s{ .model = model(),
                         .x0 = {},
                         .target = target(),
                         .start = pr::TransferTarget{ .a = 7000.0, .e = 1e-3, .i = 53.0 * deg },
                         .nodes = 12,
                         .gauge = -1.0,
                         .integration = { .rtol = 1e-11, .atol = 1e-12, .h_max = 600.0, .event_tolerance = 1e-8 },
                         .duration = 86400.0 * 120.0,
                         .fraction = pr::FractionForm::PerNode,
                         .fraction_min = 0.1,
                         .fraction_max = 0.9,
                         .path = { pr::PathConstraint{ .function = pr::PathFunction::PerigeeRadius,
                                                       .min = 6578.0,
                                                       .max = nan,
                                                       .margin = 0.05,
                                                       .places = {} },
                                   pr::PathConstraint{ .function = pr::PathFunction::SunAngle,
                                                       .min = 10.0 * deg,
                                                       .max = nan,
                                                       .margin = 2.0 * deg,
                                                       .places = { 0.25, 0.75 } } } };
    s.x0 << 6878.0, 1e-3, -2e-3, 0.4, 0.1, 1000.0;
    const pr::TransferSetup s_back = round_trip( s );
    CHECK( cfg::same( s_back.model, s.model ) );
    CHECK( cfg::same( s_back.x0, s.x0 ) );
    CHECK( cfg::same( s_back.target, s.target ) );
    CHECK( cfg::same( s_back.start, s.start ) );
    CHECK( cfg::same( s_back.integration, s.integration ) );
    CHECK( cfg::same( s_back.path, s.path ) );
    CHECK( cfg::same( s_back, s ) );
    CHECK( text_of( s ).find( "fraction: nodes" ) != std::string::npos );

    pr::PhaseSetup thrusting{ .model = model(),
                              .nodes = 3,
                              .intervals = 12,
                              .fraction = pr::FractionForm::One,
                              .fraction_min = 0.2,
                              .fraction_max = 0.8,
                              .fraction_joined = true,
                              .duration_min = 7200.0,
                              .duration_max = 86400.0 * 30.0,
                              .guess_nodes = { dyn::Costates< double >::Constant( 0.1 ),
                                               dyn::Costates< double >::Constant( 0.2 ),
                                               dyn::Costates< double >::Constant( -0.3 ) },
                              .guess_duration = 86400.0 * 20.0,
                              .guess_fractions = { 0.5, 0.6, 0.7 } };
    const pr::PhaseSetup coast{ .model = dyn::AveragedModel{ .mu = 398600.4415, .thrust = 0.0, .exhaust = 15.0 },
                                .nodes = 0 };
    const pr::PhasedSetup phased{ .x0 = s.x0,
                                  .target = target(),
                                  .phases = { thrusting, coast },
                                  .duration = 86400.0 * 60.0,
                                  .integration = { .rtol = 1e-9, .atol = 1e-9 },
                                  .threads = 4 };
    CHECK( cfg::same( round_trip( phased ), phased ) );
    const std::string text = text_of( phased );
    INFO( text );
    CHECK( text.find( "guess_nodes:\n" ) != std::string::npos );
    // A costate node of four numbers refused at its key.
    const auto four = read_as< pr::PhaseSetup >(
        "model:\n  mu: 398600 km^3/s^2\n  thrust: 1 mN\n  exhaust: 15 km/s\nguess_nodes:\n  - - 1\n    - 2\n    - 3\n"
        "    - 4\n" );
    REQUIRE( !four );
    CHECK( four.error() == "setup.yaml:6:5: config: guess_nodes[0]: expected 5 numbers, not 4" );
    // The schema: a costate node an array of five numbers.
    const std::string schema = cfg::document_schema< pr::PhasedSetup >( "A transfer of phases", 1 );
    CHECK( schema.find( R"("minItems": 5)" ) != std::string::npos );
    CHECK( schema.find( R"("minItems": 6)" ) != std::string::npos );
}

} // namespace lunorbit_unity_id
