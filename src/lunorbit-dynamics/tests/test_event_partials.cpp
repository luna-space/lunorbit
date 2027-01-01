// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Derivatives through epochs and events (spec 0004): epoch partials (8a), (8b) (test 12), event-terminated arcs
// (10), (11) (test 13), chaining through an event (test 14), saltation at internal events (13) (test 15), and
// bitwise value parts with events (test 2).
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"

#include "json_reader.hpp"
#include "slice_support.hpp"
#include "test_models.hpp"

namespace lunorbit_unity_id
{

namespace
{

using lunorbit::Vec;
using lunorbit::dynamics::Crossing;
using lunorbit::dynamics::Dop853Settings;
using lunorbit::dynamics::EventSettings;
using lunorbit::dynamics::NoStop;
using lunorbit::dynamics::StopCondition;
using lunorbit::dynamics::test::Json;
using lunorbit::dynamics::test::NodeEvent;
using lunorbit::dynamics::test::NorthKick;
using lunorbit::dynamics::test::ScaledSlice;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using lunorbit::dynamics::test::vec6;
using lunorbit::time_frames::DafError;
using lunorbit::time_frames::Duration;
using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
using D7 = lunorbit::math::Dual< double, lunorbit::math::Static< 7 > >;
using D8 = lunorbit::math::Dual< double, lunorbit::math::Static< 8 > >;
using lunorbit::Mat6d;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Vec7 = Vec< double, 7 >;
using Node = StopCondition< NodeEvent< DafError > >;
using namespace lunorbit::time_frames::literals;

constexpr Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };

// x with derivative columns 0 .. N-1 seeded (identity), further columns zero.
template< class D, int N >
Vec< D, N > seeded( const Vec< double, N >& x )
{
    Vec< D, N > xd;
    for ( Eigen::Index i = 0; i < N; ++i )
    {
        xd[i] = D::variable( x[i], static_cast< std::size_t >( i ) );
    }
    return xd;
}

template< class D, int N >
Vec< double, N > values( const Vec< D, N >& x )
{
    Vec< double, N > v;
    for ( Eigen::Index i = 0; i < N; ++i )
    {
        v[i] = x[i].v;
    }
    return v;
}

template< class D, int N >
Vec< double, N > column( const Vec< D, N >& x, std::size_t k )
{
    Vec< double, N > c;
    for ( Eigen::Index i = 0; i < N; ++i )
    {
        c[i] = x[i].d[k];
    }
    return c;
}

template< class D >
Mat6d stm( const Vec< D, 6 >& x )
{
    Mat6d m;
    for ( Eigen::Index j = 0; j < 6; ++j )
    {
        m.col( j ) = column( x, static_cast< std::size_t >( j ) );
    }
    return m;
}

template< class A, class B >
double relative( const A& a, const B& b )
{
    return ( a - b ).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

template< int N >
bool bitwise_equal( const Vec< double, N >& a, const Vec< double, N >& b )
{
    for ( Eigen::Index i = 0; i < N; ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a[i] ) != std::bit_cast< std::uint64_t >( b[i] ) )
        {
            return false;
        }
    }
    return true;
}

NorthKick north_kick()
{
    static const Json ref = lunorbit::dynamics::test::load_json( LUNORBIT_EVENT_REFERENCE_PATH );
    const Json& a = ref["accel_km_s2"];
    return NorthKick{ .mu = ref["mu_km3_s2"].num(), .accel = Vec3d{ a[0].num(), a[1].num(), a[2].num() } };
}

// The initial epoch's partials against a reference file's (slice_support.hpp's check_epoch_partials).
void epoch_partials_against( const Json& reference )
{
    const auto& data = slice_data();
    const Tdb t0 = data.t0;
    for ( const std::size_t k : { std::size_t{ 0 }, std::size_t{ 3 } } )
    {
        const Json& sc = reference["scenarios"][k];
        const Vec6d x0 = vec6( sc["x0_km_kms"] );
        const Json& offsets = sc["offsets_s"];
        const Tdb t_end = t0 + Duration::from_seconds( static_cast< std::int64_t >( sc["duration_s"].num() ) );
        for ( std::size_t run = 0; run < sc["runs"].size(); ++run )
        {
            const Json& ref = sc["runs"][run];
            const std::string name = ref["dynamics"].str();
            const auto f = data.dynamics( name );
            const D7 delta0 = D7::variable( 0.0, 6 );
            const auto traj = lunorbit::dynamics::propagate( f, settings, t0, seeded< D7 >( x0 ), t_end, delta0 );
            const auto plus = lunorbit::dynamics::propagate( f, settings, t0 + 1_s, x0, t_end );
            const auto minus = lunorbit::dynamics::propagate( f, settings, t0 - 1_s, x0, t_end );
            const auto f0 = f( t0, 0.0, x0 );
            REQUIRE( traj );
            REQUIRE( plus );
            REQUIRE( minus );
            REQUIRE( f0 );

            double ab_max = 0.0;          // (8b) vs (8a)
            double fd_max = 0.0;          // (8b) vs finite differences
            double shift_max = 0.0;       // (8b) vs -xdot( t )
            double reference_max = 0.0;   // the reference vs (8b)
            double reference_shift = 0.0; // the reference vs -xdot( t )
            for ( std::size_t i = 1; i < offsets.size(); ++i )
            {
                const Tdb t = t0 + Duration::from_seconds( static_cast< std::int64_t >( offsets[i].num() ) );
                const auto x_shifted = traj->state( t ); // the state at t + delta0
                REQUIRE( x_shifted );
                const auto x_fixed = lunorbit::dynamics::at_exact_epoch( f, t, delta0, *x_shifted );
                REQUIRE( x_fixed );
                const Vec6d chi_b = column( *x_fixed, 6 );
                const Vec6d chi_a = -( stm( *x_fixed ) * *f0 );
                const auto xp = plus->state( t );
                const auto xm = minus->state( t );
                const auto xdot = f( t, 0.0, values( *x_shifted ) );
                REQUIRE( xp );
                REQUIRE( xm );
                REQUIRE( xdot );
                const Vec6d chi_fd = 0.5 * ( *xp - *xm );
                const Vec6d chi_ref = vec6( ref["dt0_partials"][i] );
                ab_max = std::max( ab_max, relative( chi_b, chi_a ) );
                fd_max = std::max( fd_max, relative( chi_b, chi_fd ) );
                shift_max = std::max( shift_max, relative( chi_b, Vec6d{ -*xdot } ) );
                reference_max = std::max( reference_max, relative( chi_ref, chi_b ) );
                reference_shift = std::max( reference_shift, relative( chi_ref, Vec6d{ -*xdot } ) );
            }
            INFO(
                sc["name"].str() << " " << name << ": (8b) vs (8a) " << ab_max << ", vs finite differences " << fd_max
                                 << ", vs -xdot " << shift_max << "; the reference vs (8b) " << reference_max
                                 << ", the reference vs -xdot " << reference_shift );
            // (8b) is the derivative of the discrete map; (8a) = -Phi f0 carries the integration error of Phi,
            // amplified by cancellation (|Phi| |f0| >> |f( t )| on the lunar HEO).
            const double phi_accuracy = k == 0 ? 1e-10 : 1e-7;
            CHECK( ab_max <= phi_accuracy );
            CHECK( fd_max <= 1e-6 );
            if ( name == "TwoBodyJ2" )
            {
                CHECK( shift_max == 0.0 ); // autonomous: the t0 column stays zero, chi = -xdot( t ) exactly
            }
            else
            {
                CHECK( shift_max > 1e-9 ); // third bodies: chi differs from -xdot( t )
            }
            // The reference has the same semantics (initial state at the moved epoch, forces at absolute epochs).
            CHECK( reference_max <= phi_accuracy );
        }
    }
}

} // namespace

TEST_CASE(
    "Epoch partials: (8a), (8b), finite differences in t0 and the reference (spec 0004 test 12)", "[events][stm]" )
{
    epoch_partials_against( slice_data().reference );
}

TEST_CASE(
    "Event-terminated arc: t_e.d and x_e.d of (10), (11) against finite differences (spec 0004 test 13)",
    "[events][stm]" )
{
    const auto& data = slice_data();
    const ScaledSlice f{ .slice = data.dynamics( "J2ThirdBody" ) };
    const Vec6d leo = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    Vec7 x0;
    x0 << leo, 1.0;
    const Tdb t0 = data.t0;
    const Tdb t_max = t0 + 1_day;
    const EventSettings ev{ .tol_t = 1e-12, .cooldown = 1e-11 };
    const Node stop{ .crossing = Crossing::Rising };

    const auto arc = lunorbit::dynamics::propagate_to_event(
        f, settings, ev, stop, t0, seeded< D8 >( x0 ), t_max, D8::variable( 0.0, 7 ) );
    REQUIRE( arc );
    REQUIRE( arc->end.stopped );

    // Value parts equal the double run (rule 1).
    const auto plain = lunorbit::dynamics::propagate_to_event( f, settings, ev, stop, t0, x0, t_max, 0.0 );
    REQUIRE( plain );
    CHECK( plain->end.t == arc->end.t );
    CHECK( bitwise_equal( plain->end.x, values( arc->end.x ) ) );
    CHECK( arc->end.offset.v == 0.0 );
    const auto f_end = f( arc->end.t, 0.0, plain->end.x );
    REQUIRE( f_end );
    const Vec7 f_e = *f_end;

    // Finite-difference steps: km, km/s, mu scale, s.
    constexpr std::array< double, 8 > steps{ 1e-3, 1e-3, 1e-3, 1e-6, 1e-6, 1e-6, 1e-6, 1.0 };
    double t_err = 0.0;
    double x_err = 0.0;
    for ( std::size_t k = 0; k < 8; ++k )
    {
        const double h = steps[k];
        Vec7 xp = x0;
        Vec7 xm = x0;
        Tdb tp = t0;
        Tdb tm = t0;
        if ( k < 7 )
        {
            xp[static_cast< Eigen::Index >( k )] += h;
            xm[static_cast< Eigen::Index >( k )] -= h;
        }
        else
        {
            tp = t0 + 1_s;
            tm = t0 - 1_s;
        }
        const auto ep = lunorbit::dynamics::propagate_to_event( f, settings, ev, stop, tp, xp, t_max, 0.0 );
        const auto em = lunorbit::dynamics::propagate_to_event( f, settings, ev, stop, tm, xm, t_max, 0.0 );
        REQUIRE( ep );
        REQUIRE( em );
        REQUIRE( ep->end.stopped );
        REQUIRE( em->end.stopped );
        const double fd_t = ( ep->end.t - em->end.t ).to_seconds() / ( 2.0 * h );
        const Vec7 fd_x = ( ep->end.x - em->end.x ) / ( 2.0 * h );
        const double d_t = arc->end.offset.d[k];
        const Vec7 d_x = column( arc->end.x, k );
        // x_e.d = x( t_e ).d + f t_e.d (11): the two terms nearly cancel for t0 (the node state hardly moves when
        // the arc start moves), so differences are relative to the larger of x_e.d and f t_e.d.
        const double scale = std::max( d_x.cwiseAbs().maxCoeff(), f_e.cwiseAbs().maxCoeff() * std::fabs( d_t ) );
        INFO( "column " << k << ": t_e.d " << d_t << " (finite differences " << fd_t << ")" );
        t_err = std::max( t_err, std::fabs( d_t - fd_t ) / std::fabs( d_t ) );
        x_err = std::max( x_err, ( fd_x - d_x ).cwiseAbs().maxCoeff() / scale );
    }
    INFO( "max relative difference: t_e.d " << t_err << ", x_e.d " << x_err );
    CHECK( t_err <= 1e-6 );
    CHECK( x_err <= 1e-6 );
}

TEST_CASE( "Chaining through an event: the event-time terms cancel (spec 0004 test 14)", "[events][stm]" )
{
    const auto& data = slice_data();
    const auto f = data.dynamics( "J2ThirdBody" );
    const Vec6d x0 = vec6( data.reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t0 = data.t0;
    const Tdb t_f = t0 + 3_h;
    const EventSettings ev{};

    // Arc A to the ascending node: (t_e + offset, x_e) with the event-time derivatives of (10), (11).
    const auto a = lunorbit::dynamics::propagate_to_event(
        f, settings, ev, Node{ .crossing = Crossing::Rising }, t0, seeded< D6 >( x0 ), t_f, 0.0 );
    REQUIRE( a );
    REQUIRE( a->end.stopped );
    // Arc B from the moving epoch t_e + offset (stage offsets carry the offset, Dt = T) to t_f + offset, then
    // back to the fixed epoch t_f.
    const auto b = lunorbit::dynamics::propagate( f, settings, a->end.t, a->end.x, t_f, a->end.offset );
    REQUIRE( b );
    const auto chained = lunorbit::dynamics::at_exact_epoch( f, t_f, a->end.offset, b->end.x );
    REQUIRE( chained );
    // A single arc to t_f.
    const auto single = lunorbit::dynamics::propagate( f, settings, t0, seeded< D6 >( x0 ), t_f );
    REQUIRE( single );
    const double chain_err = relative( stm( *chained ), stm( single->end.x ) );
    // Ignoring the offset in arc B (x_e at the fixed epoch t_e) is wrong by the event-time terms.
    const auto wrong = lunorbit::dynamics::propagate( f, settings, a->end.t, a->end.x, t_f );
    REQUIRE( wrong );
    const double wrong_err = relative( stm( wrong->end.x ), stm( single->end.x ) );
    INFO( "chained vs single arc: " << chain_err << "; without the offset in arc B: " << wrong_err );
    CHECK( chain_err <= 1e-10 );
    CHECK( wrong_err > 1e-3 );
}

TEST_CASE( "Saltation at internal events against finite differences (spec 0004 test 15)", "[events][stm]" )
{
    const NorthKick f = north_kick();
    const Vec6d x0 = vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t0 = slice_data().t0;
    const Tdb t_end = t0 + 3_h;
    const auto mode0 = NorthKick::mode_at( x0 );

    const auto with = lunorbit::dynamics::propagate_events(
        f, settings, EventSettings{}, NoStop{}, t0, seeded< D6 >( x0 ), t_end, 0.0, mode0 );
    const auto without = lunorbit::dynamics::propagate_events(
        f, settings, EventSettings{ .saltation = false }, NoStop{}, t0, seeded< D6 >( x0 ), t_end, 0.0, mode0 );
    const auto plain =
        lunorbit::dynamics::propagate_events( f, settings, EventSettings{}, NoStop{}, t0, x0, t_end, 0.0, mode0 );
    REQUIRE( with );
    REQUIRE( without );
    REQUIRE( plain );
    REQUIRE( with->events.size() >= 3 );

    // Value parts and switching epochs are those of the double run (rule 1).
    CHECK( bitwise_equal( values( with->trajectory.end.x ), plain->trajectory.end.x ) );
    REQUIRE( with->events.size() == plain->events.size() );
    for ( std::size_t k = 0; k < plain->events.size(); ++k )
    {
        CHECK( with->events[k].t == plain->events[k].t );
    }

    Mat6d phi_fd;
    for ( Eigen::Index j = 0; j < 6; ++j )
    {
        const double h = j < 3 ? 1e-3 : 1e-6;
        Vec6d xp = x0;
        Vec6d xm = x0;
        xp[j] += h;
        xm[j] -= h;
        const auto p =
            lunorbit::dynamics::propagate_events( f, settings, EventSettings{}, NoStop{}, t0, xp, t_end, 0.0, mode0 );
        const auto m =
            lunorbit::dynamics::propagate_events( f, settings, EventSettings{}, NoStop{}, t0, xm, t_end, 0.0, mode0 );
        REQUIRE( p );
        REQUIRE( m );
        phi_fd.col( j ) = ( p->trajectory.end.x - m->trajectory.end.x ) / ( 2.0 * h );
    }
    const double err = relative( stm( with->trajectory.end.x ), phi_fd );
    const double err_without = relative( stm( without->trajectory.end.x ), phi_fd );
    INFO(
        "switches " << with->events.size() << "; STM vs finite differences: " << err << " with saltation, "
                    << err_without << " without" );
    CHECK( err <= 1e-6 );
    CHECK( err_without > 1e-4 );
}

} // namespace lunorbit_unity_id

void lunorbit::dynamics::test::check_epoch_partials( const Json& reference )
{
    lunorbit_unity_id::epoch_partials_against( reference );
}
