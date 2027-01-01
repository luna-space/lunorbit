// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0041 tests 1 to 3: a segment of a law flown with the engine off where the light falls below a threshold, an
// exact switch beside the thrust's arcs (dynamics/host/arcs.hpp): the edges where the light crosses it, the mass, the
// segment's partials against central differences, and pass 2 from the base's Jacobians.
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <numbers>
#include <print>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/srp.hpp"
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
constexpr double au = 149597870.7;
constexpr double sun_radius = 695700.0;
constexpr double year = 365.25 * 86400.0;
constexpr double obliquity = 23.44 * std::numbers::pi / 180.0;

Tdb epoch0()
{
    return tf::parse_epoch< tf::TimeScale::TDB >( "2027-01-01T00:00:00 TDB" ).value();
}

// A point mass and J2.
template< lunorbit::math::Real S >
[[nodiscard]] Vec< S, 6 > j2_field( const Vec< S, 6 >& x ) noexcept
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

// A point mass and J2 with the Earth's shadow of a Sun on a circle in the ecliptic (its longitude 0 at `epoch`): the
// contacts as switches that do not change f, and the shadow factor of spec 0014 (9), both moving with the epoch.
struct ShadowedJ2
{
    using Error = dyn::NoError;
    struct Mode
    {
        bool operator==( const Mode& ) const = default;
    };
    static constexpr std::size_t switch_count = 2;
    static constexpr bool continuous_switches = true;

    Tdb epoch{ epoch0() };

    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
    [[nodiscard]] Vec< S, 3 > sun( const Tdb& t, const Dt& dt ) const
    {
        const double rate = 2.0 * std::numbers::pi / year;
        const S angle = S{ rate * ( t - epoch ).to_seconds() } + rate * S{ dt };
        const S c = cos( angle );
        const S s = sin( angle );
        return Vec< S, 3 >{ au * c, au * s * std::cos( obliquity ), au * s * std::sin( obliquity ) };
    }

    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
    lunorbit::Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& /*t*/, const Dt& /*dt*/, const Vec< S, 6 >& x ) const
    {
        return j2_field( x );
    }

    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
    lunorbit::Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t, const Dt& dt, const Vec< S, 6 >& x, const Mode& /*mode*/ ) const
    {
        return ( *this )( t, dt, x );
    }

    [[nodiscard]] static bool has_contacts() noexcept { return true; }

    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
        requires std::constructible_from< S, Dt >
    lunorbit::Expected< std::array< S, 2 >, Error > switching( const Tdb& t, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        const Vec< S, 3 > r{ x.template head< 3 >() };
        const auto c = dyn::contacts( Vec< S, 3 >{ sun< S >( t, dt ) - r }, Vec< S, 3 >{ -r }, sun_radius, radius );
        return std::array< S, 2 >{ c.outer, c.inner };
    }

    [[nodiscard]] static Mode next_mode( const Mode& m, std::size_t /*j*/, bool /*rising*/ ) noexcept { return m; }

    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
        requires std::constructible_from< S, Dt >
    lunorbit::Expected< S, Error > shadow( const Tdb& t, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        const Vec< S, 3 > r{ x.template head< 3 >() };
        return dyn::shadow_factor( Vec< S, 3 >{ sun< S >( t, dt ) - r }, Vec< S, 3 >{ -r }, sun_radius, radius );
    }
};

static_assert( dyn::Shaded< ShadowedJ2 > );

// A circle at 500 km, 53 deg, the node at 20 deg, the argument of latitude u: the Sun at the start 15.8 deg off its
// plane, so that the shadow takes some 37 % of each revolution.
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

// The same dynamics without a shadow.
struct Plain
{
    using Error = dyn::NoError;
    using Mode = ShadowedJ2::Mode;
    static constexpr std::size_t switch_count = 0;
    static constexpr bool continuous_switches = true;
    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
    lunorbit::Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& /*t*/, const Dt& /*dt*/, const Vec< S, 6 >& x ) const
    {
        return j2_field( x );
    }
    template< lunorbit::math::Real S, lunorbit::math::Real Dt >
    lunorbit::Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& /*t*/, const Dt& /*dt*/, const Vec< S, 6 >& x, const Mode& /*mode*/ ) const
    {
        return j2_field( x );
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

const dyn::TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };

// Spec 0030 test 1's segment (1.76 revolutions, three nodes, 1 N on 150 kg), with eclipses; `arcs`: its thrust arcs
// at the nodes too (80 % of the argument of latitude), else the engine on wherever it is light.
dyn::ArcSegment segment( bool arcs )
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
                       .threshold = arcs ? std::pow( std::cos( 0.4 * std::numbers::pi ), 2 ) : 0.0,
                       .eclipses = true };
    s.law.start = t0;
    s.law.duration = 40'000.0;
    s.law.values.resize( 3 );
    s.law.values[0] << 1.0, 0.10, -0.05, 0.20, 0.10;
    s.law.values[1] << 0.9, -0.05, 0.10, 0.25, -0.10;
    s.law.values[2] << 1.1, 0.02, 0.03, 0.15, 0.05;
    s.active = { 0, 1 };
    return s;
}

double period()
{
    return 2.0 * std::numbers::pi * std::sqrt( std::pow( radius + 500.0, 3 ) / mu );
}

} // namespace

TEST_CASE( "The engine off in the shadow: the edges and the mass (spec 0041 tests 1 and 3)", "[arcs]" )
{
    const ShadowedJ2 base{};
    const dyn::ArcSegment s = segment( false );
    auto flight = dyn::fly_arcs_pass1( base, s, ShadowedJ2::Mode{}, options );
    INFO( ( flight ? std::string{} : flight.error().message ) );
    REQUIRE( flight );
    const double span = ( s.end - s.start ).to_seconds();
    // The geometric shadow of a cylinder at 500 km with the Sun 15.8 deg off the plane: what an off piece between two
    // edges lasts, the conical shadow's half light within seconds of it.
    const double r = radius + 500.0;
    const Vec6d x0 = circle( 0.0 );
    const Eigen::Vector3d n = Eigen::Vector3d{ x0.head< 3 >() }.cross( Eigen::Vector3d{ x0.tail< 3 >() } ).normalized();
    const double beta = std::asin( n.dot( base.sun< double >( s.start, 0.0 ).normalized() ) );
    const double shadow =
        std::acos( std::sqrt( ( r * r ) - ( radius * radius ) ) / ( r * std::cos( beta ) ) ) / std::numbers::pi;
    std::size_t edges = 0;
    double off = 0.0;
    for ( std::size_t i = 0; i < flight->pieces.size(); ++i )
    {
        const auto& piece = flight->pieces[i];
        const auto& end = piece.pass1.nominal.trajectory.end;
        const double length = ( end.t - piece.origin ).to_seconds();
        CHECK( piece.on == piece.engine.lit ); // no arcs: the engine on wherever it is light
        if ( i + 1 < flight->pieces.size() )
        {
            const double nu = base.shadow( end.t, 0.0, end.x ).value();
            CHECK( std::fabs( nu - s.light ) < 1e-6 ); // spec 0041 test 1: the edge where the light crosses one half
            ++edges;
        }
        if ( !piece.on )
        {
            off += length;
            if ( i > 0 && i + 1 < flight->pieces.size() )
            {
                std::println(
                    "1: a passage of the shadow {:.1f} s; the cylinder's {:.1f} s", length, shadow * period() );
                CHECK( std::fabs( length - ( shadow * period() ) ) < 30.0 );
            }
        }
    }
    CHECK( edges >= 3 );
    CHECK( flight->end.switches == edges );
    // Spec 0041 test 3: the mass burnt while the light was the threshold's or more, here and in the flight with its
    // partials, which chains the same pieces on its own.
    CHECK( std::fabs( flight->end.on_time - ( span - off ) ) < 1e-9 * span );
    CHECK( std::fabs( flight->end.mass - ( s.mass - ( s.flow * flight->end.on_time ) ) ) < 1e-12 * s.mass );
    const auto whole = dyn::fly_arcs< 24 >( base, s, ShadowedJ2::Mode{}, options );
    REQUIRE( whole );
    CHECK( whole->switches == edges );
    CHECK( std::fabs( whole->on_time - flight->end.on_time ) < 1e-9 );
    CHECK( std::fabs( whole->mass - flight->end.mass ) < 1e-12 * s.mass );
    const auto values = dyn::fly_arcs_values( base, s, ShadowedJ2::Mode{}, options );
    REQUIRE( values );
    CHECK( ( values->x.array() == flight->end.x.array() ).all() );
    CHECK( values->mass == flight->end.mass );
    // With the thrust's arcs too: the engine on where both hold, so for less than either alone allows and no less than
    // what the two leave together.
    const dyn::ArcSegment both = segment( true );
    dyn::ArcSegment arcs_alone = both;
    arcs_alone.eclipses = false;
    const auto b = dyn::fly_arcs_values( base, both, ShadowedJ2::Mode{}, options );
    const auto a = dyn::fly_arcs_values( base, arcs_alone, ShadowedJ2::Mode{}, options );
    REQUIRE( b );
    REQUIRE( a );
    std::println(
        "3: on {:.1f} s of {:.1f}: {:.1f} with the arcs alone, {:.1f} in the light alone", b->on_time, span, a->on_time,
        flight->end.on_time );
    CHECK( b->on_time < a->on_time );
    CHECK( b->on_time < flight->end.on_time );
    CHECK( b->on_time > a->on_time + flight->end.on_time - span - 1.0 );
    CHECK( std::fabs( b->mass - ( both.mass - ( both.flow * b->on_time ) ) ) < 1e-12 * both.mass );
    // A base without a shadow is refused.
    CHECK( !dyn::fly_arcs_values( Plain{}, s, Plain::Mode{}, options ) );
}

namespace
{

// Spec 0041 test 2: the segment with its column c moved by sign times its step, and the step. Each column's step as
// spec 0030 test 2's: the state, the costates, the duration (the segment's epochs by their rates, whole seconds), the
// mass; the velocity's 1e-5 km/s, since at 1e-6 the mass's difference (some 1e-9 kg) is within a few hundred of its
// rounding at 150 kg.
std::pair< dyn::ArcSegment, double > moved( const dyn::ArcSegment& s, Eigen::Index c, double sign )
{
    const auto duration_column = static_cast< Eigen::Index >( s.duration_column() );
    dyn::ArcSegment m = s;
    double h = 0.0;
    if ( c < 6 )
    {
        h = c < 3 ? 1e-3 : 1e-5;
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
}

} // namespace

TEST_CASE( "The engine off in the shadow: the partials against central differences (spec 0041 test 2)", "[arcs]" )
{
    const ShadowedJ2 base{};
    for ( const bool arcs : { false, true } )
    {
        const dyn::ArcSegment s = segment( arcs );
        const auto r = dyn::fly_arcs< 24 >( base, s, ShadowedJ2::Mode{}, options );
        REQUIRE( r );
        const auto columns = static_cast< Eigen::Index >( s.columns() );
        double e_x = 0.0;
        double e_m = 0.0;
        double e_on = 0.0;
        for ( Eigen::Index c = 0; c < columns; ++c )
        {
            const auto [up, h] = moved( s, c, 1.0 );
            const auto [down, same] = moved( s, c, -1.0 );
            const auto a = dyn::fly_arcs< 24 >( base, up, ShadowedJ2::Mode{}, options );
            const auto b = dyn::fly_arcs< 24 >( base, down, ShadowedJ2::Mode{}, options );
            REQUIRE( a );
            REQUIRE( b );
            REQUIRE( a->switches == r->switches );
            REQUIRE( b->switches == r->switches );
            const Vec6d fd = ( a->x - b->x ) / ( 2.0 * h );
            const double scale = std::max( fd.cwiseAbs().maxCoeff(), 1e-12 );
            const double ex = ( r->dx.col( c ) - fd ).cwiseAbs().maxCoeff() / scale;
            // The mass by the on-time's difference (the flight's mass is its start's less the flow times the on-time,
            // test 3): the mass's own difference is of some 1e-9 kg at 150 kg, within a few of its rounding where the
            // partial is 1e-7 or less.
            const double fo = ( a->on_time - b->on_time ) / ( 2.0 * h );
            const double fm = ( std::cmp_equal( c, s.mass_column() ) ? 1.0 : 0.0 ) - ( s.flow * fo );
            const double em = std::fabs( r->dmass[c] - fm ) / std::max( std::fabs( fm ), 1e-9 );
            const double eo = std::fabs( r->don[c] - fo ) / std::max( std::fabs( fo ), 1e-5 );
            e_x = std::max( e_x, ex );
            e_m = std::max( e_m, em );
            e_on = std::max( e_on, eo );
        }
        std::println(
            "2 ({}): {} switches; the state's partials within {:.1e} of the differences, the mass's {:.1e}, the "
            "on-time's {:.1e}",
            arcs ? "arcs and shadow" : "shadow", r->switches, e_x, e_m, e_on );
        CHECK( e_x < 1e-5 );
        CHECK( e_m < 1e-5 );
        CHECK( e_on < 1e-5 );
    }
}

TEST_CASE( "The engine off in the shadow: pass 2 from the base's Jacobians is fly_arcs's (spec 0041)", "[arcs]" )
{
    const ShadowedJ2 base{};
    for ( const bool arcs : { false, true } )
    {
        const dyn::ArcSegment s = segment( arcs );
        const auto whole = dyn::fly_arcs< 24 >( base, s, ShadowedJ2::Mode{}, options );
        REQUIRE( whole );
        auto flight = dyn::fly_arcs_pass1( base, s, ShadowedJ2::Mode{}, options );
        REQUIRE( flight );
        CHECK( flight->pieces.size() == whole->switches + 1 );
        const auto jac = dyn::base_jacobians( base, *flight );
        REQUIRE( jac );
        const auto from = dyn::fly_arcs_from< 24 >( base, s, std::move( *flight ), *jac );
        REQUIRE( from );
        CHECK( from->switches == whole->switches );
        CHECK( ( from->x.array() == whole->x.array() ).all() );
        CHECK( from->mass == whole->mass );
        CHECK( ( from->dx.array() == whole->dx.array() ).all() );
        CHECK( ( from->dmass.array() == whole->dmass.array() ).all() );
        CHECK( ( from->don.array() == whole->don.array() ).all() );
    }
}

} // namespace lunorbit_unity_id
