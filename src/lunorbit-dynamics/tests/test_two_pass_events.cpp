// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Two-pass sensitivities with events (spec 0009 revision 3, tests 12 and 13): saltation at switches (9) and the arc
// end at a stop condition (10), against the co-propagated event arcs of spec 0004 (13), (10), (11), with a model
// parameter and the epoch partials.
#include <array>
#include <bit>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/lobatto.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/host/two_pass_events.hpp"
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
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using lunorbit::dynamics::Crossing;
using lunorbit::dynamics::EventSettings;
using lunorbit::dynamics::NoStop;
using lunorbit::dynamics::StopCondition;
using lunorbit::dynamics::TwoPassOptions;
using lunorbit::dynamics::test::NorthKick;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using lunorbit::dynamics::test::vec6;
using D8 = lunorbit::math::Dual< double, lunorbit::math::Static< 8 > >;
using namespace lunorbit::time_frames::literals;

// Kepler plus scale * accel while north of the equator (z > 0): NorthKick with the kick scaled by a parameter of
// type Tp (double for pass 1, a dual seeded on column 6 for pass 2 and co-propagation).
template< class Tp >
struct ScaledKick
{
    using Error = lunorbit::dynamics::NoError;
    using Mode = NorthKick::Mode;
    static constexpr std::size_t switch_count = 1;
    double mu{ 1.0 };
    Vec3d accel{ Vec3d::Zero() };
    Tp scale{ 1.0 };

    template< lunorbit::math::Real T, lunorbit::math::Real Dt >
    lunorbit::Expected< Vec< T, 6 >, Error > operator()(
        const Tdb& t, const Dt& dt, const Vec< T, 6 >& x, Mode m ) const noexcept
    {
        auto f = lunorbit::dynamics::test::Kepler{ .mu = mu }( t, dt, x );
        if ( m == Mode::North )
        {
            for ( Eigen::Index i = 0; i < 3; ++i )
            {
                if constexpr ( std::same_as< T, Tp > || std::same_as< Tp, double > )
                {
                    f.value()[3 + i] += scale * accel[i];
                }
                else
                {
                    f.value()[3 + i] += lunorbit::math::primal( scale ) * accel[i]; // on values (at_exact_epoch)
                }
            }
        }
        return f;
    }

    template< class Dt, class T >
    lunorbit::Expected< std::array< T, 1 >, Error > switching(
        const Tdb& /*t*/, const Dt& /*dt*/, const Vec< T, 6 >& x ) const noexcept
    {
        return std::array< T, 1 >{ x[2] };
    }

    [[nodiscard]] static Mode next_mode( Mode /*m*/, std::size_t /*j*/, bool rising ) noexcept
    {
        return rising ? Mode::North : Mode::South;
    }
};

// Stop at y = 0.
struct YPlane
{
    template< lunorbit::time_frames::TimeScale S, class Dt, class T, int N >
    lunorbit::Expected< T, lunorbit::dynamics::NoError > operator()(
        const lunorbit::time_frames::Epoch< S >& /*t*/, const Dt& /*dt*/, const Vec< T, N >& x ) const noexcept
    {
        return x[1];
    }
};

struct Models
{
    ScaledKick< double > f;
    ScaledKick< D8 > fl;
};

Models models()
{
    static const auto ref = lunorbit::dynamics::test::load_json( LUNORBIT_EVENT_REFERENCE_PATH );
    const auto& a = ref["accel_km_s2"];
    const double mu = ref["mu_km3_s2"].num();
    const Vec3d accel{ a[0].num(), a[1].num(), a[2].num() };
    return { .f = { .mu = mu, .accel = accel, .scale = 1.0 },
             .fl = { .mu = mu, .accel = accel, .scale = D8::variable( 1.0, 6 ) } };
}

Vec< D8, 6 > seeded( const Vec6d& x )
{
    Vec< D8, 6 > xd;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        xd[i] = D8::variable( x[i], static_cast< std::size_t >( i ) );
    }
    return xd;
}

// The 6 x 8 derivative part of a dual state: columns x0, scale, t0.
Eigen::Matrix< double, 6, 8 > derivatives( const Vec< D8, 6 >& x )
{
    Eigen::Matrix< double, 6, 8 > m;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        for ( Eigen::Index c = 0; c < 8; ++c )
        {
            m( i, c ) = x[i].d[static_cast< std::size_t >( c )];
        }
    }
    return m;
}

double relative( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    return ( a - b ).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

bool identical( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    for ( Eigen::Index i = 0; i < a.size(); ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a.data()[i] ) != std::bit_cast< std::uint64_t >( b.data()[i] ) )
        {
            return false;
        }
    }
    return a.rows() == b.rows() && a.cols() == b.cols();
}

const TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };
constexpr lunorbit::dynamics::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };

} // namespace

TEST_CASE( "Two-pass with switches: saltation (9) against co-propagation (spec 0009 test 12)", "[two_pass][events]" )
{
    const auto [f, fl] = models();
    const Vec6d x0 = vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t0 = slice_data().t0;
    const Tdb t_end = t0 + 3_h;
    const auto mode0 = NorthKick::mode_at( x0 );

    // Co-propagated: x0 on columns 0-5, the kick scale on 6 (inside fl), the initial epoch on 7 (delta0); at the
    // end converted to the fixed epoch (spec 0004 (8b)).
    const auto co = lunorbit::dynamics::propagate_events(
        fl, settings, EventSettings{}, NoStop{}, t0, seeded( x0 ), t_end, D8::variable( 0.0, 7 ), mode0 );
    REQUIRE( co );
    REQUIRE( co->events.size() >= 3 );
    const auto fixed = lunorbit::dynamics::at_exact_epoch(
        lunorbit::dynamics::InMode< ScaledKick< D8 > >{ .model = &fl, .mode = co->state.mode }, co->end.t,
        co->end.offset, co->end.x );
    REQUIRE( fixed );
    const Eigen::MatrixXd lc = derivatives( *fixed );

    const auto two =
        lunorbit::dynamics::propagate_two_pass_events< 8 >( f, fl, 1, NoStop{}, t0, x0, t_end, mode0, options );
    REQUIRE( two );
    CHECK( two->nominal.events.size() == co->events.size() );
    CHECK( !two->end.stopped );
    const auto& lt = two->end.x;
    const double e_phi = relative( lt.phi, lc.leftCols( 6 ) );
    const double e_psi = relative( lt.psi, lc.col( 6 ) );
    const double e_chi = relative( lt.chi, lc.col( 7 ) );
    UNSCOPED_INFO(
        co->events.size() << " switches; two-pass vs co-propagated: Phi " << e_phi << ", Psi " << e_psi << ", chi "
                          << e_chi );
    CHECK( e_phi <= 1e-9 );
    CHECK( e_psi <= 1e-9 );
    CHECK( e_chi <= 1e-9 );
    CHECK( identical( two->local( t_end ).value().all, lt.all ) );

    // Without (9) the derivatives are wrong: the test is sensitive to the saltation.
    const auto without = lunorbit::dynamics::propagate_two_pass_events< 8 >(
        f, fl, 1, NoStop{}, t0, x0, t_end, mode0, options, EventSettings{ .saltation = false } );
    REQUIRE( without );
    const double e_without = relative( without->end.x.all, lc );
    UNSCOPED_INFO( "without saltation: " << e_without );
    CHECK( e_without > 1e-4 );

    // Bitwise the same with any number of threads.
    for ( const std::size_t threads : { 2U, 8U } )
    {
        TwoPassOptions o = options;
        o.threads = threads;
        const auto again =
            lunorbit::dynamics::propagate_two_pass_events< 8 >( f, fl, 1, NoStop{}, t0, x0, t_end, mode0, o );
        REQUIRE( again );
        CHECK( identical( again->end.x.all, lt.all ) );
    }
}

TEST_CASE(
    "Two-pass with a stop condition: the arc end (10) against co-propagation (spec 0009 test 13)",
    "[two_pass][events]" )
{
    const auto [f, fl] = models();
    const Vec6d x0 = vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t0 = slice_data().t0;
    const Tdb t_max = t0 + 1_day;
    const auto mode0 = NorthKick::mode_at( x0 );
    const StopCondition< YPlane > stop{ .crossing = Crossing::Rising };

    const auto co = lunorbit::dynamics::propagate_events(
        fl, settings, EventSettings{}, stop, t0, seeded( x0 ), t_max, D8::variable( 0.0, 7 ), mode0 );
    REQUIRE( co );
    REQUIRE( co->end.stopped );
    const Eigen::MatrixXd lc = derivatives( co->end.x );
    Eigen::RowVectorXd tc( 8 );
    for ( Eigen::Index c = 0; c < 8; ++c )
    {
        tc[c] = co->end.offset.d[static_cast< std::size_t >( c )];
    }

    const auto two =
        lunorbit::dynamics::propagate_two_pass_events< 8 >( f, fl, 1, stop, t0, x0, t_max, mode0, options );
    REQUIRE( two );
    REQUIRE( two->end.stopped );
    CHECK( two->end.t == co->end.t );
    const double e_x = relative( two->end.x.all, lc );
    const double e_t = relative( two->end.t_dot, tc );
    UNSCOPED_INFO(
        "stop after " << ( co->end.t - t0 ).to_seconds() << " s, " << co->events.size() - 1 << " switches; x_e.d "
                      << e_x << ", t_e.d " << e_t );
    CHECK( e_x <= 1e-9 );
    CHECK( e_t <= 1e-9 );
}

TEST_CASE(
    "Two-pass with events from node Jacobians found elsewhere: the same arc (spec 0030 increment 5)",
    "[two_pass][events]" )
{
    const auto [f, fl] = models();
    const Vec6d x0 = vec6( slice_data().reference["scenarios"][0]["x0_km_kms"] );
    const Tdb t0 = slice_data().t0;
    const auto mode0 = NorthKick::mode_at( x0 );
    const auto tableau = lunorbit::dynamics::lobatto_tableau( options.nodes );
    REQUIRE( tableau );
    const auto check = [&]( const auto& stop, const Tdb& t_max )
    {
        auto one = lunorbit::dynamics::two_pass_events_pass1( f, stop, t0, x0, t_max, mode0, options );
        REQUIRE( one );
        const auto nodes = lunorbit::dynamics::event_nodes( *tableau, *one );
        const std::size_t steps = one->nominal.trajectory.segments.size();
        REQUIRE( nodes.first.size() == steps );
        // The steps after a switch have their first node of their own, in their own mode.
        std::size_t own = 0;
        for ( std::size_t i = 1; i < steps; ++i )
        {
            own += nodes.first[i] != nodes.first[i - 1] + tableau->nodes - 1 ? 1U : 0U;
        }
        CHECK( own >= 1 );
        CHECK( nodes.nodes.size() == 1 + own + steps * ( tableau->nodes - 1 ) );
        std::vector< lunorbit::dynamics::NodeJacobian< 8 > > jac;
        for ( std::size_t i = 0; i < nodes.nodes.size(); ++i )
        {
            const auto& node = nodes.nodes[i];
            const auto j = lunorbit::dynamics::node_jacobian< 8 >(
                lunorbit::dynamics::InMode< ScaledKick< D8 > >{ .model = &fl, .mode = one->modes[nodes.step[i]] },
                node.t_ref, node.dt, node.x );
            REQUIRE( j );
            jac.push_back( *j );
        }
        const auto from = lunorbit::dynamics::two_pass_events_from< 8 >(
            f, fl, 1, stop, std::move( *one ), *tableau, nodes,
            std::span< const lunorbit::dynamics::NodeJacobian< 8 > >{ jac } );
        REQUIRE( from );
        const auto two =
            lunorbit::dynamics::propagate_two_pass_events< 8 >( f, fl, 1, stop, t0, x0, t_max, mode0, options );
        REQUIRE( two );
        CHECK( from->end.t == two->end.t );
        CHECK( from->end.stopped == two->end.stopped );
        CHECK( identical( from->end.x.all, two->end.x.all ) );
        CHECK( identical( from->end.t_dot, two->end.t_dot ) );
        REQUIRE( from->start.size() == two->start.size() );
        REQUIRE( from->k.size() == two->k.size() );
        bool same = true;
        for ( std::size_t i = 0; i < from->start.size(); ++i )
        {
            same = same && identical( from->start[i], two->start[i] );
        }
        for ( std::size_t i = 0; i < from->k.size(); ++i )
        {
            same = same && identical( from->k[i], two->k[i] );
        }
        CHECK( same );
        // A Jacobian short is refused.
        auto again = lunorbit::dynamics::two_pass_events_pass1( f, stop, t0, x0, t_max, mode0, options );
        REQUIRE( again );
        CHECK( !lunorbit::dynamics::two_pass_events_from< 8 >(
            f, fl, 1, stop, std::move( *again ), *tableau, nodes,
            std::span< const lunorbit::dynamics::NodeJacobian< 8 > >{ jac }.first( jac.size() - 1 ) ) );
    };
    check( NoStop{}, t0 + 3_h );
    check( StopCondition< YPlane >{ .crossing = Crossing::Rising }, t0 + 1_day );
}

} // namespace lunorbit_unity_id
