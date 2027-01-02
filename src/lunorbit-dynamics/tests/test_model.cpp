// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The model layer (spec 0007): a model built from a description against the hand-written SliceDynamics,
// parameters through dual inputs, build errors, purity and threads, plans from static arrays (acceptance tests 1
// and 3-6; test 2 is in lunorbit-time-frames, test 7 in test_benchmarks.cpp).
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <random>
#include <span>
#include <string>
#include <thread>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/jacobian.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"

#include "alloc_counter.hpp"
#include "slice_support.hpp"
#include "test_models.hpp"

namespace lunorbit_unity_id
{

using Catch::Matchers::ContainsSubstring;
using lunorbit::Mat;
using lunorbit::Vec;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using lunorbit::dynamics::Dop853Settings;
using lunorbit::dynamics::ForceKind;
using lunorbit::dynamics::ForceTerm;
using lunorbit::dynamics::ModelDescription;
using lunorbit::dynamics::ModelDynamics;
using lunorbit::dynamics::ModelErrorKind;
using lunorbit::dynamics::ModelView;
using lunorbit::dynamics::ParameterDescription;
using lunorbit::dynamics::PointMass;
using lunorbit::dynamics::SliceDynamics;
using lunorbit::dynamics::SphericalHarmonics;
using lunorbit::dynamics::ThirdBody;
using lunorbit::dynamics::ZonalJ2;
using lunorbit::dynamics::test::Json;
using lunorbit::dynamics::test::ParametrizedSlice;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::slice_description;
using lunorbit::dynamics::test::Tdb;
using lunorbit::dynamics::test::vec6;
using lunorbit::time_frames::Duration;

namespace
{

using D2 = lunorbit::math::Dual< double, lunorbit::math::Static< 2 > >;
using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
using D7 = lunorbit::math::Dual< double, lunorbit::math::Static< 7 > >;

constexpr Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };

bool identical( double a, double b )
{
    return std::bit_cast< std::uint64_t >( a ) == std::bit_cast< std::uint64_t >( b );
}

// Values and derivative columns bit for bit.
template< class T, int N >
bool identical( const Vec< T, N >& a, const Vec< T, N >& b )
{
    if constexpr ( std::same_as< T, double > )
    {
        for ( Eigen::Index i = 0; i < N; ++i )
        {
            if ( !identical( a[i], b[i] ) )
            {
                return false;
            }
        }
        return true;
    }
    else
    {
        const auto ja = lunorbit::math::jacobian( a );
        const auto jb = lunorbit::math::jacobian( b );
        for ( Eigen::Index i = 0; i < ja.size(); ++i )
        {
            if ( !identical( ja.data()[i], jb.data()[i] ) ) // NOLINT(*-pointer-arithmetic)
            {
                return false;
            }
        }
        return identical(
            Vec< double, N >{ lunorbit::math::values( a ) }, Vec< double, N >{ lunorbit::math::values( b ) } );
    }
}

lunorbit::dynamics::Model build_slice( const std::string& name )
{
    auto m = lunorbit::dynamics::build( slice_description( name ) );
    REQUIRE( m );
    return std::move( *m );
}

// A random orbit-like state: |r| in [6600, 45000] km, |v| in [1, 8] km/s.
Vec6d random_state( std::mt19937_64& rng )
{
    std::normal_distribution< double > normal{ 0.0, 1.0 };
    std::uniform_real_distribution< double > radius{ 6600.0, 45'000.0 };
    std::uniform_real_distribution< double > speed{ 1.0, 8.0 };
    const Vec3d r{ normal( rng ), normal( rng ), normal( rng ) };
    const Vec3d v{ normal( rng ), normal( rng ), normal( rng ) };
    Vec6d x;
    x << radius( rng ) * r.normalized(), speed( rng ) * v.normalized();
    return x;
}

// The build error, formatted ("dynamics.model: path: message"), for a description changed by `edit`.
template< class Edit >
std::string build_error( Edit edit )
{
    ModelDescription d = slice_description( "J2ThirdBody" );
    edit( d );
    const auto m = lunorbit::dynamics::build( std::move( d ) );
    REQUIRE( !m );
    return std::format( "{}", m.error() );
}

} // namespace

TEST_CASE( "Model equals SliceDynamics bit for bit: right-hand sides (spec 0007 test 1)", "[model]" )
{
    const auto& data = slice_data();
    std::mt19937_64 rng{ 2026 };
    std::uniform_int_distribution< std::int64_t > seconds{ 0, ( 10 * 86'400 ) - 1 };
    std::uniform_real_distribution< double > fraction{ 0.0, 600.0 };
    for ( const std::string name : { "TwoBodyJ2", "J2ThirdBody" } )
    {
        const SliceDynamics slice = data.dynamics( name );
        const lunorbit::dynamics::Model model = build_slice( name );
        const ModelDynamics< double > f = model.dynamics();
        int failures = 0;
        for ( int k = 0; k < 1000; ++k )
        {
            const Vec6d x = random_state( rng );
            const Tdb t = data.t0 + Duration::from_seconds( seconds( rng ) );
            const double dt = fraction( rng );

            const auto a = slice( t, dt, x );
            const auto b = f( t, dt, x );
            failures += a && b && identical( *a, *b ) ? 0 : 1;

            const Vec< D6, 6 > x6 = lunorbit::math::seed< D6 >( x );
            const auto a6 = slice( t, dt, x6 );
            const auto b6 = f( t, dt, x6 );
            failures += a6 && b6 && identical( *a6, *b6 ) ? 0 : 1;

            const Vec< D7, 6 > x7 = lunorbit::math::seed< D7 >( x );
            const D7 dt7 = D7::variable( dt, 6 );
            const auto a7 = slice( t, dt7, x7 );
            const auto b7 = f( t, dt7, x7 );
            failures += a7 && b7 && identical( *a7, *b7 ) ? 0 : 1;
        }
        CHECK( failures == 0 );
    }
}

TEST_CASE( "Model equals SliceDynamics bit for bit: propagations (spec 0007 test 1)", "[model]" )
{
    const auto& data = slice_data();
    const SliceDynamics slice = data.dynamics( "J2ThirdBody" );
    const lunorbit::dynamics::Model model = build_slice( "J2ThirdBody" );
    const ModelDynamics< double > f = model.dynamics();
    for ( const Json& sc : data.reference["scenarios"].items )
    {
        INFO( sc["name"].str() );
        const Vec6d x0 = vec6( sc["x0_km_kms"] );
        const Tdb t1 = data.t0 + Duration::from_seconds( static_cast< std::int64_t >( sc["duration_s"].num() ) );
        const auto a = lunorbit::dynamics::propagate( slice, settings, data.t0, x0, t1 );
        const auto b = lunorbit::dynamics::propagate( f, settings, data.t0, x0, t1 );
        REQUIRE( a );
        REQUIRE( b );
        CHECK( identical( a->end.x, b->end.x ) );
        CHECK( a->end.accepted == b->end.accepted );
        CHECK( a->end.rejected == b->end.rejected );

        // With the STM: one day.
        const Tdb t_day = data.t0 + Duration::from_days( 1 );
        const auto a6 =
            lunorbit::dynamics::propagate( slice, settings, data.t0, lunorbit::math::seed< D6 >( x0 ), t_day );
        const auto b6 = lunorbit::dynamics::propagate( f, settings, data.t0, lunorbit::math::seed< D6 >( x0 ), t_day );
        REQUIRE( a6 );
        REQUIRE( b6 );
        CHECK( identical( a6->end.x, b6->end.x ) );
    }
}

TEST_CASE( "Model parameters: derivatives of scaled terms (spec 0007 test 3)", "[model][parameters]" )
{
    const auto& data = slice_data();
    ModelDescription d = slice_description( "J2ThirdBody" );
    d.parameters = { ParameterDescription{ .name = "earth_gm_scale" }, ParameterDescription{ .name = "j2_scale" } };
    std::get< PointMass >( d.dynamics.forces[0] ).scale = "earth_gm_scale";
    std::get< ZonalJ2 >( d.dynamics.forces[1] ).scale = "j2_scale";
    const auto model = lunorbit::dynamics::build( std::move( d ) );
    REQUIRE( model );
    REQUIRE( model->parameter_index( "j2_scale" ) == 1 );

    // Nominal values change nothing: bitwise equal to the unscaled model.
    const lunorbit::dynamics::Model plain = build_slice( "J2ThirdBody" );
    const Vec6d x0 = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t1 = data.t0 + Duration::from_days( 1 );
    const auto nominal = lunorbit::dynamics::propagate( model->dynamics(), settings, data.t0, x0, t1 );
    const auto unscaled = lunorbit::dynamics::propagate( plain.dynamics(), settings, data.t0, x0, t1 );
    REQUIRE( nominal );
    REQUIRE( unscaled );
    CHECK( identical( nominal->end.x, unscaled->end.x ) );

    // d x / d p from dual parameter values.
    const std::array< D2, 2 > p{ D2::variable( 1.0, 0 ), D2::variable( 1.0, 1 ) };
    const auto f = model->dynamics( std::span< const D2 >{ p } );
    REQUIRE( f );
    Vec< D2, 6 > x0d;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        x0d[i] = D2{ x0[i] };
    }
    const auto with_p = lunorbit::dynamics::propagate( *f, settings, data.t0, x0d, t1 );
    REQUIRE( with_p );
    const Mat< double, 6, 2 > dx_dp = lunorbit::math::jacobian( with_p->end.x );

    // Against the augmented state ( x, p ) of spec 0004 test 10. Its error norm averages over 8 components, two
    // with zero error; tolerances scaled by sqrt( 6 / 8 ) give the same norm and so the same steps.
    const ParametrizedSlice augmented{ .slice = data.dynamics( "J2ThirdBody" ) };
    const double scale = std::sqrt( 6.0 / 8.0 );
    const Dop853Settings settings8{ .rtol = settings.rtol * scale, .atol = settings.atol * scale };
    Vec< D2, 8 > x8;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        x8[i] = D2{ x0[i] };
    }
    x8[6] = D2::variable( 1.0, 0 );
    x8[7] = D2::variable( 1.0, 1 );
    const auto reference = lunorbit::dynamics::propagate( augmented, settings8, data.t0, x8, t1 );
    REQUIRE( reference );
    CHECK( reference->end.accepted == with_p->end.accepted );
    const Mat< double, 6, 2 > expected = lunorbit::math::jacobian( reference->end.x ).topRows< 6 >();
    const double ref_scale = expected.cwiseAbs().maxCoeff();
    CHECK( ( dx_dp - expected ).cwiseAbs().maxCoeff() <= 1e-12 * ref_scale );

    // Central finite differences. Steps per parameter: the GM scale moves the orbit far (|dx/dp| ~ 1e6 km), so its
    // truncation error limits h; the J2 scale moves it little, so the integrations' noise / 2h does. Both reach
    // about 5e-9 relative.
    constexpr std::array< double, 2 > steps{ 1e-6, 1e-4 };
    for ( std::size_t k = 0; k < 2; ++k )
    {
        const double h = steps[k];
        std::array< double, 2 > plus{ 1.0, 1.0 };
        std::array< double, 2 > minus{ 1.0, 1.0 };
        plus[k] += h;
        minus[k] -= h;
        const auto fp = model->dynamics( std::span< const double >{ plus } );
        const auto fm = model->dynamics( std::span< const double >{ minus } );
        const auto xp = lunorbit::dynamics::propagate( *fp, settings, data.t0, x0, t1 );
        const auto xm = lunorbit::dynamics::propagate( *fm, settings, data.t0, x0, t1 );
        REQUIRE( xp );
        REQUIRE( xm );
        const Vec6d fd = ( xp->end.x - xm->end.x ) / ( 2.0 * h );
        const Vec6d column = dx_dp.col( static_cast< Eigen::Index >( k ) );
        CHECK( ( fd - column ).cwiseAbs().maxCoeff() <= 1e-7 * column.cwiseAbs().maxCoeff() );
    }

    // Wrong number of values.
    const std::array< double, 1 > one{ 1.0 };
    CHECK( !model->dynamics( std::span< const double >{ one } ) );
}

TEST_CASE( "Model build errors name the entry (spec 0007 test 4)", "[model][build]" )
{
    CHECK(
        build_error( []( ModelDescription& d ) { std::get< ThirdBody >( d.dynamics.forces[2] ).body = "Mon"; } ) ==
        "dynamics.model: dynamics.forces[2].body: unknown body 'Mon'" );
    CHECK(
        build_error( []( ModelDescription& d ) { std::get< ZonalJ2 >( d.dynamics.forces[1] ).scale = "j2_scale"; } ) ==
        "dynamics.model: dynamics.forces[1].scale: unknown parameter 'j2_scale'" );
    CHECK(
        build_error( []( ModelDescription& d ) { d.bodies[2].name = "Moon"; } ) ==
        "dynamics.model: bodies[2].name: duplicate name 'Moon'" );
    CHECK(
        build_error( []( ModelDescription& d ) { d.bodies[2].naif_id = 301; } ) ==
        "dynamics.model: bodies[2].naif_id: NAIF ID 301 already used by 'Moon'" );
    CHECK(
        build_error(
            []( ModelDescription& d )
            { d.parameters = { ParameterDescription{ .name = "a" }, ParameterDescription{ .name = "a" } }; } ) ==
        "dynamics.model: parameters[1].name: duplicate name 'a'" );
    CHECK(
        build_error( []( ModelDescription& d ) { d.bodies[1].gm = 0.0; } ) ==
        "dynamics.model: bodies[1].gm: gm must be positive and finite, got 0 km^3/s^2" );
    CHECK_THAT(
        build_error( []( ModelDescription& d ) { d.bodies[1].gm = std::nan( "" ); } ),
        ContainsSubstring( "bodies[1].gm: gm must be positive" ) );
    CHECK(
        build_error( []( ModelDescription& d ) { d.bodies[0].radius = -1.0; } ) ==
        "dynamics.model: bodies[0].radius: radius must be non-negative and finite" );
    CHECK(
        build_error( []( ModelDescription& d ) { d.dynamics.center = "Mars"; } ) ==
        "dynamics.model: dynamics.center: unknown body 'Mars'" );
    CHECK(
        build_error( []( ModelDescription& d ) { std::get< PointMass >( d.dynamics.forces[0] ).body = "Moon"; } ) ==
        "dynamics.model: dynamics.forces[0].body: point_mass body 'Moon' is not the centre 'Earth'" );
    CHECK(
        build_error( []( ModelDescription& d ) { std::get< ThirdBody >( d.dynamics.forces[3] ).body = "Earth"; } ) ==
        "dynamics.model: dynamics.forces[3].body: third_body 'Earth' is the centre" );
    CHECK(
        build_error( []( ModelDescription& d ) { d.bodies[0].radius = 0.0; } ) ==
        "dynamics.model: dynamics.forces[1]: the centre 'Earth' needs a radius" );
    // The oblateness twice (spec 0042 section 4.13 (2)): at the second of the two terms, whichever it is.
    const SphericalHarmonics field{ .body = "Earth", .field = "no-such-field.gfc", .degree = 8, .order = 8 };
    CHECK_THAT(
        build_error( [&]( ModelDescription& d ) { d.dynamics.forces.emplace_back( field ); } ),
        ContainsSubstring( "dynamics.model: dynamics.forces[4]: zonal_j2 beside spherical_harmonics: the field's" ) );
    CHECK_THAT(
        build_error( [&]( ModelDescription& d ) { d.dynamics.forces.insert( d.dynamics.forces.begin(), field ); } ),
        ContainsSubstring( "dynamics.model: dynamics.forces[2]: zonal_j2 beside spherical_harmonics" ) );
    CHECK(
        build_error( []( ModelDescription& d ) { d.dynamics.forces.clear(); } ) ==
        "dynamics.model: dynamics.forces: no force terms" );
    CHECK_THAT(
        build_error( []( ModelDescription& d ) { d.ephemerides = { "no-such-file.bsp" }; } ),
        ContainsSubstring( "dynamics.model: ephemerides[0]: cannot open no-such-file.bsp" ) );
    // de432s.bsp ends in 2050: the span is not covered; the error names the term and the bodies.
    CHECK_THAT(
        build_error( []( ModelDescription& d )
                     { d.dynamics.span->end = d.dynamics.span->start + Duration::from_days( 40 * 365 ); } ),
        ContainsSubstring( "dynamics.forces[2].body: no ephemeris for 'Moon' w.r.t. 'Earth'" ) );
    CHECK_THAT(
        build_error( []( ModelDescription& d ) { d.dynamics.span->end = d.dynamics.span->start; } ),
        ContainsSubstring( "dynamics.model: dynamics.span: start" ) );
}

TEST_CASE( "Model evaluation outside the span is OutOfSpan (spec 0007 test 2)", "[model]" )
{
    const auto& data = slice_data();
    const lunorbit::dynamics::Model model = build_slice( "J2ThirdBody" );
    const ModelDynamics< double > f = model.dynamics();
    const Vec6d x = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb end = model.span().value_or( lunorbit::dynamics::SpanDescription{} ).end;
    CHECK( f( data.t0, 0.0, x ) );
    CHECK( f( end, 0.0, x ) );
    CHECK( f( data.t0, -1e-6, x ).error().kind == ModelErrorKind::OutOfSpan );
    CHECK( f( end, 1e-6, x ).error().kind == ModelErrorKind::OutOfSpan );
    CHECK( f( end - Duration::from_seconds( 1 ), 1.0, x ) );

    // Propagating past the end stops with the model's error.
    const auto beyond = lunorbit::dynamics::propagate( f, settings, data.t0, x, end + Duration::from_days( 1 ) );
    REQUIRE( !beyond );
    CHECK_THAT( beyond.error().message, ContainsSubstring( "outside the model's span" ) );
}

TEST_CASE( "Model purity: no allocations, threads bitwise equal to serial (spec 0007 test 5)", "[model][threads]" )
{
    const auto& data = slice_data();
    const lunorbit::dynamics::Model model = build_slice( "J2ThirdBody" );
    const ModelDynamics< double > f = model.dynamics();
    const Vec6d x = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Vec< D6, 6 > x6 = lunorbit::math::seed< D6 >( x );

    const std::size_t before = lunorbit::dynamics::test::allocation_count();
    double sink = 0.0;
    for ( int k = 0; k < 100; ++k )
    {
        sink += ( *f( data.t0, static_cast< double >( k ), x ) )[3];
        sink += ( *f( data.t0, static_cast< double >( k ), x6 ) )[3].v;
    }
    CHECK( lunorbit::dynamics::test::allocation_count() == before );
    CHECK( std::isfinite( sink ) );

    // 8 threads, each propagating every scenario for a day with the STM.
    const auto& scenarios = data.reference["scenarios"].items;
    const Tdb t1 = data.t0 + Duration::from_days( 1 );
    const auto run = [&]( std::size_t s )
    {
        return lunorbit::dynamics::propagate(
            f, settings, data.t0, lunorbit::math::seed< D6 >( vec6( scenarios[s]["x0_km_kms"] ) ), t1 );
    };
    std::vector< Vec< D6, 6 > > serial;
    for ( std::size_t s = 0; s < scenarios.size(); ++s )
    {
        const auto r = run( s );
        REQUIRE( r );
        serial.push_back( r->end.x );
    }
    constexpr std::size_t threads = 8;
    std::vector< std::vector< Vec< D6, 6 > > > parallel( threads ); // ( n ): n empty lists
    std::vector< std::thread > pool;
    pool.reserve( threads );
    for ( std::size_t i = 0; i < threads; ++i )
    {
        pool.emplace_back(
            [&, i]
            {
                for ( std::size_t s = 0; s < scenarios.size(); ++s )
                {
                    const auto r = run( ( s + i ) % scenarios.size() );
                    parallel[i].push_back( r ? r->end.x : Vec< D6, 6 >{} );
                }
            } );
    }
    for ( std::thread& t : pool )
    {
        t.join();
    }
    int failures = 0;
    for ( std::size_t i = 0; i < threads; ++i )
    {
        for ( std::size_t s = 0; s < scenarios.size(); ++s )
        {
            failures += identical( parallel[i][s], serial[( s + i ) % scenarios.size()] ) ? 0 : 1;
        }
    }
    CHECK( failures == 0 );
}

TEST_CASE( "Model plan from static arrays, as on board (spec 0007 test 6)", "[model][tier-k]" )
{
    // The plan of the slice model written out by hand (no build()): the ephemeris image comes from the host
    // loader here; on board it would be a static buffer as well (spec 0002 test 8).
    const auto& data = slice_data();
    const auto segments = data.kernels.segments();
    const double et = lunorbit::time_frames::spk_et( data.t0, 0.0 );
    const auto segment = [&]( std::int32_t target )
    { return static_cast< std::uint32_t >( *lunorbit::time_frames::find_spk_segment( segments, target, et ) ); };

    // Moon - Earth = ( 301 w.r.t. 3 ) - ( 399 w.r.t. 3 ); Sun - Earth = ( 10 w.r.t. 0 ) - ( 399 w.r.t. 3 ) - ( 3 w.r.t.
    // 0 ).
    using lunorbit::time_frames::ChainBlock;
    using lunorbit::time_frames::ChainLink;
    using lunorbit::time_frames::PointPair;
    const std::array< ChainLink, 5 > links{ ChainLink{ .sign = 1.0, .segment = segment( 301 ) },
                                            ChainLink{ .sign = -1.0, .segment = segment( 399 ) },
                                            ChainLink{ .sign = 1.0, .segment = segment( 10 ) },
                                            ChainLink{ .sign = -1.0, .segment = segment( 399 ) },
                                            ChainLink{ .sign = -1.0, .segment = segment( 3 ) } };
    const double et1 = lunorbit::time_frames::spk_et( data.t0 + Duration::from_days( 11 ), 0.0 );
    const std::array< ChainBlock, 2 > blocks{ ChainBlock{ .start = et, .end = et1, .first = 0, .count = 2 },
                                              ChainBlock{ .start = et, .end = et1, .first = 2, .count = 3 } };
    const std::array< PointPair, 2 > pairs{
        PointPair{ .target = 301, .center = 399, .first_block = 0, .block_count = 1 },
        PointPair{ .target = 10, .center = 399, .first_block = 1, .block_count = 1 }
    };
    const lunorbit::dynamics::EarthField earth = data.earth;
    const std::array< ForceTerm, 4 > terms{
        ForceTerm{ .field = earth, .kind = ForceKind::PointMass },
        ForceTerm{ .field = earth, .kind = ForceKind::ZonalJ2 },
        ForceTerm{
            .field = earth, .mu = data.mu_moon, .pair = 0, .kind = ForceKind::ThirdBody, .indirect_oblateness = true },
        ForceTerm{
            .field = earth, .mu = data.mu_sun, .pair = 1, .kind = ForceKind::ThirdBody, .indirect_oblateness = true },
    };
    const ModelView view{
        .chains = { .images = data.kernels.images(), .segments = segments, .blocks = blocks, .links = links },
        .pairs = pairs,
        .terms = terms,
        .start = data.t0,
        .end = data.t0 + Duration::from_days( 11 )
    };
    const ModelDynamics<> by_hand{ .model = view };

    const lunorbit::dynamics::Model model = build_slice( "J2ThirdBody" );
    const auto f = model.dynamics();
    std::mt19937_64 rng{ 3 };
    int failures = 0;
    for ( int k = 0; k < 100; ++k )
    {
        const Vec6d x = random_state( rng );
        const Tdb t = data.t0 + Duration::from_hours( k );
        const auto a = by_hand( t, 0.25, x );
        const auto b = f( t, 0.25, x );
        failures += a && b && identical( *a, *b ) ? 0 : 1;
    }
    CHECK( failures == 0 );
}

} // namespace lunorbit_unity_id
