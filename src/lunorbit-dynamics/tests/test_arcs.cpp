// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0030 tests 1 and 2: a segment of a law flown with the thrust's arcs exact (dynamics/host/arcs.hpp): the engine's
// on-time and the mass; the segment's partials against central differences of its flight.
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <print>
#include <vector>

#include <Eigen/Core>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Vec;
using lunorbit::Vec6d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;

constexpr double mu = 398600.4418;
constexpr double radius = 6378.137;
constexpr double j2 = 1.0826359e-3;

// A point mass and J2: a model's dynamics without contacts, in the form the pieces read.
struct J2Body
{
    using Error = dyn::NoError;
    struct Mode
    {
        bool operator==( const Mode& ) const = default;
    };
    static constexpr std::size_t switch_count = 0;
    static constexpr bool continuous_switches = true;

    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
    lunorbit::Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& /*t*/, const Dt& /*dt*/, const Vec< S, 6 >& x ) const
    {
        const S r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        const S r = sqrt( r2 );
        const S k = 1.5 * j2 * mu * radius * radius / ( r2 * r2 * r );
        const S z2 = 5.0 * x[2] * x[2] / r2;
        Vec< S, 6 > out;
        out[0] = x[3];
        out[1] = x[4];
        out[2] = x[5];
        out[3] = -mu * x[0] / ( r2 * r ) - k * x[0] * ( 1.0 - z2 );
        out[4] = -mu * x[1] / ( r2 * r ) - k * x[1] * ( 1.0 - z2 );
        out[5] = -mu * x[2] / ( r2 * r ) - k * x[2] * ( 3.0 - z2 );
        return out;
    }

    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
    lunorbit::Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t, const Dt& dt, const Vec< S, 6 >& x, const Mode& /*mode*/ ) const
    {
        return ( *this )( t, dt, x );
    }

    [[nodiscard]] static bool has_contacts() noexcept { return false; }

    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
    lunorbit::Expected< std::array< S, 0 >, Error > switching(
        const Tdb& /*t*/, const Dt& /*dt*/, const Vec< S, 6 >& /*x*/ ) const
    {
        return std::array< S, 0 >{};
    }

    [[nodiscard]] static Mode next_mode( const Mode& m, std::size_t /*j*/, bool /*rising*/ ) noexcept { return m; }
};

// A circle at 500 km, 53 deg, the node at 20 deg, the argument of latitude u.
Vec6d circle( double u )
{
    const double r = radius + 500.0;
    const double v = std::sqrt( mu / r );
    const double i = 53.0 * std::numbers::pi / 180.0;
    const double node = 20.0 * std::numbers::pi / 180.0;
    const Eigen::Vector3d p{ std::cos( node ), std::sin( node ), 0.0 };
    const Eigen::Vector3d q{ -std::cos( i ) * std::sin( node ), std::cos( i ) * std::cos( node ), std::sin( i ) };
    Vec6d x;
    x.head< 3 >() = r * ( std::cos( u ) * p + std::sin( u ) * q );
    x.tail< 3 >() = v * ( -std::sin( u ) * p + std::cos( u ) * q );
    return x;
}

Tdb epoch0()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2027-01-01T00:00:00 TDB" ).value();
}

const dyn::TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };

// A segment of a law of three nodes over 40 000 s, from a quarter to a half of it: 1.76 revolutions, the engine on
// for 80 % of the argument of latitude (the arcs at the nodes), an exaggerated thrust (1 N on 150 kg) and flow.
dyn::ArcSegment segment()
{
    const Tdb t0 = epoch0();
    dyn::ArcSegment s{ .start = t0 + tf::Duration::from_seconds( 10'000 ),
                       .end = t0 + tf::Duration::from_seconds( 20'000 ),
                       .start_rate = 0.25,
                       .end_rate = 0.5,
                       .x = circle( 0.3 ),
                       .mass = 150.0,
                       .thrust = 1e-3,
                       .flow = 1e-4,
                       .mu = mu,
                       .threshold = std::pow( std::cos( 0.4 * std::numbers::pi ), 2 ) };
    s.law.start = t0;
    s.law.duration = 40'000.0;
    s.law.values.resize( 3 );
    s.law.values[0] << 1.0, 0.10, -0.05, 0.20, 0.10;
    s.law.values[1] << 0.9, -0.05, 0.10, 0.25, -0.10;
    s.law.values[2] << 1.1, 0.02, 0.03, 0.15, 0.05;
    s.active = { 0, 1 };
    return s;
}

} // namespace

TEST_CASE( "A segment with exact arcs: the on-time and the mass (spec 0030 test 1)", "[arcs]" )
{
    const dyn::ArcSegment s = segment();
    const auto r = dyn::fly_arcs< 24 >( J2Body{}, s, J2Body::Mode{}, options );
    INFO( ( r ? std::string{} : r.error().message ) );
    REQUIRE( r );
    const double span = ( s.end - s.start ).to_seconds();
    std::println(
        "1: {} switches in {:.2f} revolutions; the engine on for {:.4f} of the time; the mass {:.6f} kg", r->switches,
        span / ( 2.0 * std::numbers::pi * std::sqrt( std::pow( radius + 500.0, 3 ) / mu ) ), r->on_time / span,
        r->mass );
    // Four switches a revolution; the share of the time within what the segment's ends and J2 leave of 0.8.
    CHECK( r->switches >= 6 );
    CHECK( r->switches <= 8 );
    CHECK( std::fabs( r->on_time / span - 0.8 ) < 0.03 );
    CHECK( std::fabs( r->mass - ( s.mass - s.flow * r->on_time ) ) < 1e-12 * s.mass );
    // The engine on throughout: no switch, the whole span.
    dyn::ArcSegment whole = s;
    whole.threshold = 0.0;
    const auto w = dyn::fly_arcs< 24 >( J2Body{}, whole, J2Body::Mode{}, options );
    REQUIRE( w );
    CHECK( w->switches == 0 );
    CHECK( w->on_time == span );
}

TEST_CASE( "A segment's partials against central differences (spec 0030 test 2)", "[arcs]" )
{
    const dyn::ArcSegment s = segment();
    const auto r = dyn::fly_arcs< 24 >( J2Body{}, s, J2Body::Mode{}, options );
    REQUIRE( r );
    const auto columns = static_cast< Eigen::Index >( s.columns() );
    REQUIRE( r->dx.cols() == columns );
    // Each column's step: the state [km, km/s], the costates, the duration [s] (the segment's two epochs move by
    // their rates: whole seconds), the mass [kg].
    const auto duration_column = static_cast< Eigen::Index >( s.duration_column() );
    const auto moved = [&]( Eigen::Index c, double sign )
    {
        dyn::ArcSegment m = s;
        double h = 0.0;
        if ( c < 6 )
        {
            h = c < 3 ? 1e-3 : 1e-6;
            m.x[c] += sign * h;
        }
        else if ( c < duration_column )
        {
            h = 1e-3;
            const auto a = static_cast< std::size_t >( c - 6 ) / 5;
            m.law.values[s.active[a]][static_cast< int >( ( c - 6 ) % 5 )] += sign * h;
        }
        else if ( c == duration_column )
        {
            h = 4.0;
            m.law.duration += sign * h;
            m.start = s.start + tf::Duration::from_seconds( sign > 0.0 ? 1 : -1 );
            m.end = s.end + tf::Duration::from_seconds( sign > 0.0 ? 2 : -2 );
        }
        else
        {
            h = 0.05;
            m.mass += sign * h;
        }
        return std::pair{ m, h };
    };
    double e_x = 0.0;
    double e_m = 0.0;
    double e_on = 0.0;
    for ( Eigen::Index c = 0; c < columns; ++c )
    {
        const auto [up, h] = moved( c, 1.0 );
        const auto [down, same] = moved( c, -1.0 );
        const auto a = dyn::fly_arcs< 24 >( J2Body{}, up, J2Body::Mode{}, options );
        const auto b = dyn::fly_arcs< 24 >( J2Body{}, down, J2Body::Mode{}, options );
        REQUIRE( a );
        REQUIRE( b );
        REQUIRE( a->switches == r->switches );
        REQUIRE( b->switches == r->switches );
        const Vec6d fd = ( a->x - b->x ) / ( 2.0 * h );
        const double scale = std::max( fd.cwiseAbs().maxCoeff(), 1e-12 );
        const double ex = ( r->dx.col( c ) - fd ).cwiseAbs().maxCoeff() / scale;
        const double fm = ( a->mass - b->mass ) / ( 2.0 * h );
        const double fo = ( a->on_time - b->on_time ) / ( 2.0 * h );
        // The on-time's differences are of edge epochs found to 1e-9 s: the steps are sized for that noise.
        const double em = std::fabs( r->dmass[c] - fm ) / std::max( std::fabs( fm ), 1e-9 );
        const double eo = std::fabs( r->don[c] - fo ) / std::max( std::fabs( fo ), 1e-5 );
        std::println(
            "2: column {:2}: the state's partials within {:.1e} of the differences, the mass's {:.1e}, the on-time's "
            "{:.1e}",
            c, ex, em, eo );
        e_x = std::max( e_x, ex );
        e_m = std::max( e_m, em );
        e_on = std::max( e_on, eo );
    }
    CHECK( e_x < 1e-5 );
    CHECK( e_m < 1e-5 );
    CHECK( e_on < 1e-5 );
}

namespace
{

// The dynamics of F with its own node Jacobian hidden: lobatto.hpp's evaluation of the whole.
template< class F >
struct Whole
{
    using Error = F::Error;
    const F* f{ nullptr };

    template< tf::TimeScale Sc, class Dt, class X >
    auto operator()( const tf::Epoch< Sc >& t, const Dt& dt, const X& x ) const
    {
        return ( *f )( t, dt, x );
    }
};

} // namespace

TEST_CASE( "A piece's node Jacobian by parts is the whole's (spec 0030 increment 5)", "[arcs]" )
{
    // The model in the state's columns, the thrust in all: each column the same sum as the whole's in 24 columns.
    using D = lunorbit::math::Dual< double, lunorbit::math::Static< 24 > >;
    const dyn::ArcSegment s = segment();
    const dyn::NormalisedLaw< D > law = dyn::detail::arcs_impl::dual_law< D >( s );
    const J2Body base{};
    for ( const bool on : { true, false } )
    {
        const dyn::ArcPiece< J2Body, D > piece{ .f = &base,
                                                .law = &law,
                                                .mu = mu,
                                                .on = on,
                                                .thrust = D{ s.thrust },
                                                .flow = s.flow,
                                                .intercept = D::variable( s.mass, 6 + 5 * 2 + 1 ),
                                                .origin = s.start };
        STATIC_REQUIRE( dyn::OwnNodeJacobian< dyn::ArcPiece< J2Body, D >, 24, tf::TimeScale::TDB > );
        STATIC_REQUIRE( dyn::OwnNodeJacobian< dyn::InMode< dyn::ArcPiece< J2Body, D > >, 24, tf::TimeScale::TDB > );
        STATIC_REQUIRE( !dyn::OwnNodeJacobian< Whole< dyn::ArcPiece< J2Body, D > >, 24, tf::TimeScale::TDB > );
        for ( const double u : { 0.3, 1.9, 4.0 } )
        {
            const double dt = 1234.5 * u;
            const auto whole =
                dyn::node_jacobian< 24 >( Whole< dyn::ArcPiece< J2Body, D > >{ &piece }, s.start, dt, circle( u ) );
            const auto parts = dyn::node_jacobian< 24 >( piece, s.start, dt, circle( u ) );
            const auto in_mode = dyn::node_jacobian< 24 >(
                dyn::InMode< dyn::ArcPiece< J2Body, D > >{ .model = &piece, .mode = {} }, s.start, dt, circle( u ) );
            REQUIRE( whole );
            REQUIRE( parts );
            REQUIRE( in_mode );
            CHECK( ( *parts ).cwiseEqual( *whole ).all() );
            CHECK( ( *in_mode ).cwiseEqual( *whole ).all() );
            CHECK( ( whole->rightCols< 18 >().array() != 0.0 ).any() == on );
        }
    }
}

TEST_CASE( "A segment by pass 1, then pass 2 from the base's Jacobians: fly_arcs's (spec 0030 increment 5)", "[arcs]" )
{
    const J2Body base{};
    for ( const double threshold : { segment().threshold, 0.0 } )
    {
        dyn::ArcSegment s = segment();
        s.threshold = threshold; // 0: the engine on throughout, one piece without a stop
        const auto whole = dyn::fly_arcs< 24 >( base, s, J2Body::Mode{}, options );
        REQUIRE( whole );
        auto flight = dyn::fly_arcs_pass1( base, s, J2Body::Mode{}, options );
        REQUIRE( flight );
        CHECK( flight->pieces.size() == whole->switches + 1 );
        CHECK( ( threshold > 0.0 ) == ( whole->switches > 0 ) );
        const auto jac = dyn::base_jacobians( base, *flight );
        REQUIRE( jac );
        CHECK( jac->size() == flight->node_count() );
        const auto from = dyn::fly_arcs_from< 24 >( base, s, std::move( *flight ), *jac );
        REQUIRE( from );
        CHECK( from->switches == whole->switches );
        CHECK( ( from->x.array() == whole->x.array() ).all() );
        CHECK( from->mass == whole->mass );
        CHECK( from->on_time == whole->on_time );
        CHECK( ( from->dx.array() == whole->dx.array() ).all() );
        CHECK( ( from->dmass.array() == whole->dmass.array() ).all() );
        CHECK( ( from->don.array() == whole->don.array() ).all() );
    }
    // Jacobians of another flight are refused.
    auto flight = dyn::fly_arcs_pass1( base, segment(), J2Body::Mode{}, options );
    REQUIRE( flight );
    const std::vector< dyn::StateJacobian > few( 3, dyn::StateJacobian::Zero() );
    CHECK( !dyn::fly_arcs_from< 24 >( base, segment(), std::move( *flight ), few ) );
}

} // namespace lunorbit_unity_id
