// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Integration in one call (host/integrate.hpp): the forms of f, double and epoch times, stop conditions, events
// found afterwards, derivatives through lunorbit::ad, and equality with the lower-level propagate.
#include <cmath>
#include <numbers>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/ad.hpp"
#include "lunorbit/time_frames/duration.hpp"

#include "slice_support.hpp"

namespace lunorbit_unity_id
{

namespace
{

using lunorbit::Vec;
using lunorbit::Vec6d;
using Vec2d = Vec< double, 2 >;
using lunorbit::Crossing;
using lunorbit::dynamics::Options;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using lunorbit::dynamics::test::vec6;
using namespace lunorbit::time_frames::literals;

constexpr double pi = std::numbers::pi;

// x'' = -x as x = ( x, v ): x( t ) = ( cos t, -sin t ) from ( 1, 0 ).
const auto oscillator = []( const auto& x )
{ return Vec< std::remove_cvref_t< decltype( x[0] ) >, 2 >{ x[1], -x[0] }; };

} // namespace

TEST_CASE( "integrate: f( x ), f( t, x ) and f( t_ref, dt, x ) on an oscillator", "[integrate]" )
{
    const Vec2d x0{ 1.0, 0.0 };
    const auto a = lunorbit::integrate( oscillator, 0.0, x0, 10.0 );
    const auto b = lunorbit::integrate( []( double /*t*/, const auto& x ) { return oscillator( x ); }, 0.0, x0, 10.0 );
    const auto c = lunorbit::integrate(
        []( const auto& /*t_ref*/, const auto& /*dt*/, const auto& x ) { return oscillator( x ); }, 0.0, x0, 10.0 );
    REQUIRE( a );
    REQUIRE( b );
    REQUIRE( c );
    CHECK( std::fabs( a->end.x[0] - std::cos( 10.0 ) ) < 1e-10 );
    CHECK( std::fabs( a->end.x[1] + std::sin( 10.0 ) ) < 1e-10 );
    CHECK( a->end.x == b->end.x );
    CHECK( a->end.x == c->end.x );
    CHECK( a->time( a->end.t ) == 10.0 );
    // Dense output at any time.
    const auto mid = a->state( 2.5 );
    REQUIRE( mid );
    CHECK( std::fabs( ( *mid )[0] - std::cos( 2.5 ) ) < 1e-10 );
}

TEST_CASE( "integrate: f( t, x ) receives the time; backward integration", "[integrate]" )
{
    // x' = cos t from t0 = 5: x( t ) = x0 + sin t - sin t0.
    const auto f = []( const auto& t, const auto& x )
    { return Vec< std::remove_cvref_t< decltype( x[0] ) >, 1 >{ lunorbit::cos( t ) }; };
    const Vec< double, 1 > x0{ 2.0 };
    const auto fwd = lunorbit::integrate( f, 5.0, x0, 12.0 );
    const auto bwd = lunorbit::integrate( f, 5.0, x0, -3.0 );
    REQUIRE( fwd );
    REQUIRE( bwd );
    CHECK( std::fabs( fwd->end.x[0] - ( 2.0 + std::sin( 12.0 ) - std::sin( 5.0 ) ) ) < 1e-11 );
    CHECK( std::fabs( bwd->end.x[0] - ( 2.0 + std::sin( -3.0 ) - std::sin( 5.0 ) ) ) < 1e-11 );
}

TEST_CASE( "integrate: stop conditions, the first one wins", "[integrate]" )
{
    const Vec2d x0{ 1.0, 0.0 };
    const auto position = []( const auto& x ) { return x[0]; };
    const auto velocity = []( const auto& x ) { return x[1]; };
    // x falls through zero at pi/2; v rises through zero at pi.
    const auto one =
        lunorbit::integrate( oscillator, 0.0, x0, 10.0, {}, lunorbit::stop_at( position, Crossing::Falling ) );
    REQUIRE( one );
    REQUIRE( one->stopped() );
    CHECK( std::fabs( one->time( one->end.t ) - pi / 2.0 ) < 1e-9 );
    const auto two = lunorbit::integrate(
        oscillator, 0.0, x0, 10.0, {}, lunorbit::stop_at( velocity, Crossing::Rising ),
        lunorbit::stop_at( position, Crossing::Rising ) );
    REQUIRE( two );
    REQUIRE( two->events.size() == 1 );
    CHECK( two->events[0].index == 0 ); // v rises at pi, x rises at 3 pi / 2
    CHECK( std::fabs( two->time( two->end.t ) - pi ) < 1e-9 );
    const auto none = lunorbit::integrate( oscillator, 0.0, x0, 1.0, {}, lunorbit::stop_at( position ) );
    REQUIRE( none );
    CHECK_FALSE( none->stopped() );
}

TEST_CASE( "find_events: crossings on a stored solution", "[integrate]" )
{
    const Vec2d x0{ 1.0, 0.0 };
    const auto sol = lunorbit::integrate( oscillator, 0.0, x0, 10.0 );
    REQUIRE( sol );
    const auto all = lunorbit::find_events( *sol, []( const auto& x ) { return x[0]; } );
    REQUIRE( all );
    REQUIRE( all->size() == 3 ); // pi/2, 3 pi/2, 5 pi/2
    for ( std::size_t k = 0; k < all->size(); ++k )
    {
        CHECK( std::fabs( ( *all )[k].time - ( pi / 2.0 + static_cast< double >( k ) * pi ) ) < 1e-9 );
        CHECK( ( *all )[k].rising == ( k % 2 == 1 ) );
    }
    const auto rising = lunorbit::find_events( *sol, []( const auto& x ) { return x[0]; }, Crossing::Rising );
    REQUIRE( rising );
    CHECK( rising->size() == 1 );
}

TEST_CASE( "integrate with lunorbit::ad: the STM in one call", "[integrate][ad]" )
{
    const Vec2d x0{ 1.0, 0.0 };
    const auto [x10, phi] = lunorbit::ad::jacobian(
        [&]( const auto& x ) { return lunorbit::integrate( oscillator, 0.0, x, 10.0 ).value().end.x; }, x0 );
    // Phi( t ) = [ cos t, sin t; -sin t, cos t ].
    CHECK( std::fabs( phi( 0, 0 ) - std::cos( 10.0 ) ) < 1e-10 );
    CHECK( std::fabs( phi( 0, 1 ) - std::sin( 10.0 ) ) < 1e-10 );
    CHECK( std::fabs( phi( 1, 0 ) + std::sin( 10.0 ) ) < 1e-10 );
    CHECK( std::fabs( phi( 1, 1 ) - std::cos( 10.0 ) ) < 1e-10 );
    CHECK( x10 == lunorbit::integrate( oscillator, 0.0, x0, 10.0 ).value().end.x ); // values as without derivatives
}

TEST_CASE( "integrate: epochs and the slice model, equal to propagate", "[integrate]" )
{
    const auto f = slice_data().dynamics( "J2ThirdBody" );
    const Vec6d x0 = vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t0 = slice_data().t0;
    const auto a = lunorbit::integrate( f, t0, x0, t0 + 1_day );
    const auto b = lunorbit::dynamics::propagate( f, lunorbit::dynamics::Dop853Settings{}, t0, x0, t0 + 1_day );
    REQUIRE( a );
    REQUIRE( b );
    CHECK( a->end.x == b->end.x );
    CHECK( a->steps == b->end.accepted );

    // A stop condition in plain form with a model that can fail (DafError): the error types fit by themselves.
    const auto node = lunorbit::integrate(
        f, t0, x0, t0 + 1_day, Options{}, lunorbit::stop_at( []( const auto& x ) { return x[2]; }, Crossing::Rising ) );
    REQUIRE( node );
    CHECK( node->stopped() );
    CHECK( std::fabs( node->end.x[2] ) < 1e-6 );

    // Outside the ephemeris: the model's error comes back as a message.
    const Tdb late = lunorbit::time_frames::epoch_from_calendar< lunorbit::time_frames::TimeScale::TDB >(
                         lunorbit::time_frames::DateTime{ .date = { .year = 2100, .month = 1, .day = 1 }, .time = {} } )
                         .value();
    const auto failed = lunorbit::integrate( f, late, x0, late + 1_h );
    REQUIRE_FALSE( failed );
    CHECK( failed.error().message.find( "dynamics failed" ) != std::string::npos );
}

} // namespace lunorbit_unity_id
