// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Spec 0031 increment 1: the law flown as tier-K functions of plain data (dynamics/steered_flight.hpp). Its lookups
// against the host's algorithms they replace (std::upper_bound's interval, std::clamp), bitwise; Steered forwards to
// it; Rotated turns the state there and back.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include <Eigen/Geometry>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/averaged.hpp"
#include "lunorbit/dynamics/host/steered.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;

// The host's interpolation before spec 0031 (AdjointNodes::at), kept here as the reference.
dyn::Costates< double > old_at( const dyn::AdjointNodes< double >& n, const Tdb& t_ref, double dt )
{
    if ( n.epochs.size() < 2 || !( n.epochs.front() < t_ref ) )
    {
        return n.values.front();
    }
    if ( !( t_ref < n.epochs.back() ) )
    {
        return n.values.back();
    }
    const auto after = std::ranges::upper_bound( n.epochs, t_ref );
    const auto i = static_cast< std::size_t >( after - n.epochs.begin() ) - 1;
    const double length = ( n.epochs[i + 1] - n.epochs[i] ).to_seconds();
    const double s = ( ( t_ref - n.epochs[i] ).to_seconds() + dt ) / length;
    dyn::Costates< double > out;
    for ( int j = 0; j < 5; ++j )
    {
        out[j] = n.values[i][j] + s * ( n.values[i + 1][j] - n.values[i][j] );
    }
    return out;
}

// SwitchTable::at before spec 0031.
dyn::SwitchEntry old_switch( const dyn::SwitchTable& table, const Tdb& t_ref, double dt )
{
    const auto& epochs = table.epochs;
    if ( epochs.size() < 2 || !( epochs.front() < t_ref ) )
    {
        return table.entries.front();
    }
    if ( !( t_ref < epochs.back() ) )
    {
        return table.entries.back();
    }
    const auto after = std::ranges::upper_bound( epochs, t_ref );
    const auto i = static_cast< std::size_t >( after - epochs.begin() ) - 1;
    const double length = ( epochs[i + 1] - epochs[i] ).to_seconds();
    const double s = std::clamp( ( ( t_ref - epochs[i] ).to_seconds() + dt ) / length, 0.0, 1.0 );
    const auto& a = table.entries[i];
    const auto& b = table.entries[i + 1];
    return dyn::SwitchEntry{ .state = a.state + s * ( b.state - a.state ),
                             .threshold = a.threshold + s * ( b.threshold - a.threshold ),
                             .radius = a.radius + s * ( b.radius - a.radius ) };
}

Tdb epoch( double seconds )
{
    return Tdb{} + *tf::Duration::nearest( seconds );
}

// Two bodies, for Rotated.
struct Kepler
{
    using Error = dyn::NoError;
    struct Mode
    {
    };
    static constexpr std::size_t switch_count = 0;
    static constexpr bool continuous_switches = true;
    lunorbit::Expected< lunorbit::Vec6d, Error > operator()(
        const Tdb& /*t*/, double /*dt*/, const lunorbit::Vec6d& x ) const
    {
        lunorbit::Vec6d out;
        const double r = x.head< 3 >().norm();
        out.head< 3 >() = x.tail< 3 >();
        out.tail< 3 >() = -398600.4415 * x.head< 3 >() / ( r * r * r );
        return out;
    }
};

} // namespace

TEST_CASE( "The law's and the switch's lookups as before, bitwise (spec 0031 test 1)", "[steered]" )
{
    dyn::AdjointNodes< double > nodes;
    dyn::SwitchTable table;
    for ( int k = 0; k < 7; ++k )
    {
        nodes.epochs.push_back( epoch( 1000.0 * k + 0.25 * k * k ) );
        dyn::Costates< double > c;
        c << 1.0, 0.1 * k, -0.05 * k, std::sin( k ), std::cos( 0.5 * k );
        nodes.values.push_back( c );
    }
    for ( int k = 0; k < 23; ++k )
    {
        table.epochs.push_back( epoch( 317.0 * k ) );
        dyn::SwitchEntry e;
        e.state << 7000.0 + k, 1e-3 * k, -2e-3 * k, 0.1 + 1e-4 * k, 0.2 - 1e-4 * k, 150.0 - 0.01 * k;
        e.threshold = 0.3 + 0.01 * std::sin( k );
        e.radius = 0.05 + 0.001 * k;
        table.entries.push_back( e );
    }
    std::size_t checked = 0;
    for ( int n = 0; n < 530; ++n )
    {
        const double seconds = -50.0 + ( 13.7 * n );
        for ( const double dt : { 0.0, 0.5, -0.25 } )
        {
            const Tdb t = epoch( seconds );
            CHECK( ( nodes.at< double >( t, dt ).array() == old_at( nodes, t, dt ).array() ).all() );
            const auto a = table.at( t, dt );
            const auto b = old_switch( table, t, dt );
            CHECK( ( a.state.array() == b.state.array() ).all() );
            CHECK( a.threshold == b.threshold );
            CHECK( a.radius == b.radius );
            ++checked;
        }
    }
    // The nodes' own epochs and the ends.
    for ( const Tdb& t : table.epochs )
    {
        CHECK( ( table.at( t, 0.0 ).state.array() == old_switch( table, t, 0.0 ).state.array() ).all() );
    }
    CHECK( checked > 1000 );
}

TEST_CASE( "Rotated turns the state there and back (spec 0031)", "[steered]" )
{
    const Kepler kepler{};
    const lunorbit::Mat3d q = Eigen::AngleAxisd( 0.3, Eigen::Vector3d::UnitZ() ).toRotationMatrix();
    const dyn::Rotated< Kepler > turned{ .f = &kepler, .q = q };
    // The switched model's members forwarded.
    STATIC_REQUIRE( dyn::Rotated< Kepler >::switch_count == Kepler::switch_count );
    STATIC_REQUIRE( dyn::Rotated< Kepler >::continuous_switches == Kepler::continuous_switches );
    lunorbit::Vec6d x;
    x << 7000.0, 100.0, -50.0, 0.1, 7.5, 0.2;
    const auto a = turned( Tdb{}, 0.0, x );
    REQUIRE( a );
    const auto b = kepler( Tdb{}, 0.0, turned.turned( lunorbit::Mat3d( q.transpose() ), x ) );
    REQUIRE( b );
    CHECK( ( *a - turned.turned( q, *b ) ).cwiseAbs().maxCoeff() == 0.0 );
}

} // namespace lunorbit_unity_id
