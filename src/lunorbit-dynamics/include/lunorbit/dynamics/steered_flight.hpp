// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0031 increment 1, tier K: the law of spec 0028 flown in a model's dynamics ((16), (35), (41), (64)) as functions
// of plain data, for the host's flights (host/steered.hpp's Steered forwards here) and the device's batches alike: the
// law's nodes and the design's switch table by spans, the model's dynamics in the transfer's axes (Rotated).
#include <cstddef>
#include <span>
#include <type_traits>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

namespace detail::steered_flight_impl
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

// The interval holding t: epochs[i] <= t < epochs[i + 1], for epochs.front() < t < epochs.back() (std::upper_bound's
// place less one, by bisection).
[[nodiscard]] LUNORBIT_HD inline std::size_t interval( std::span< const Tdb > epochs, const Tdb& t ) noexcept
{
    std::size_t low = 0;
    std::size_t high = epochs.size() - 1;
    while ( high - low > 1 )
    {
        const std::size_t middle = low + ( ( high - low ) / 2 );
        if ( t < epochs[middle] )
        {
            high = middle;
        }
        else
        {
            low = middle;
        }
    }
    return low;
}

template< math::Real S, class T >
[[nodiscard]] LUNORBIT_HD S cast( const T& v ) noexcept
{
    if constexpr ( std::is_same_v< S, T > )
    {
        return v;
    }
    else
    {
        return S{ math::primal( v ) };
    }
}

} // namespace detail::steered_flight_impl

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0028 (8), (36): a law's nodes in time, the costates (and the free fractions) linear between them, constant
// outside. T: double, or the dual of the law's partials.
template< class T = double >
struct LawView
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    std::span< const Tdb > epochs{};
    std::span< const Costates< T > > values{};
    std::span< const T > fractions{};

    // The costates at t_ref + dt (dt seconds, of value zero or a small offset within a step).
    template< math::Real S, math::Real Dt >
    [[nodiscard]] LUNORBIT_HD Costates< S > at( const Tdb& t_ref, const Dt& dt ) const noexcept
    {
        using detail::steered_flight_impl::cast;
        const auto costates = [&]( std::size_t i )
        {
            Costates< S > out;
            for ( int j = 0; j < 5; ++j )
            {
                out[j] = cast< S >( values[i][j] );
            }
            return out;
        };
        if ( epochs.size() < 2 || !( epochs.front() < t_ref ) )
        {
            return costates( 0 );
        }
        if ( !( t_ref < epochs.back() ) )
        {
            return costates( values.size() - 1 );
        }
        const std::size_t i = detail::steered_flight_impl::interval( epochs, t_ref );
        const double length = ( epochs[i + 1] - epochs[i] ).to_seconds();
        const S s = ( S{ ( t_ref - epochs[i] ).to_seconds() } + S{ dt } ) / length;
        const Costates< S > a = costates( i );
        const Costates< S > b = costates( i + 1 );
        Costates< S > out;
        for ( int j = 0; j < 5; ++j )
        {
            out[j] = a[j] + s * ( b[j] - a[j] );
        }
        return out;
    }

    // The fraction at t_ref + dt; `fractions` not empty.
    template< math::Real S, math::Real Dt >
    [[nodiscard]] LUNORBIT_HD S fraction_at( const Tdb& t_ref, const Dt& dt ) const noexcept
    {
        using detail::steered_flight_impl::cast;
        if ( epochs.size() < 2 || !( epochs.front() < t_ref ) )
        {
            return cast< S >( fractions.front() );
        }
        if ( !( t_ref < epochs.back() ) )
        {
            return cast< S >( fractions.back() );
        }
        const std::size_t i = detail::steered_flight_impl::interval( epochs, t_ref );
        const double length = ( epochs[i + 1] - epochs[i] ).to_seconds();
        const S s = ( S{ ( t_ref - epochs[i] ).to_seconds() } + S{ dt } ) / length;
        return cast< S >( fractions[i] ) + s * ( cast< S >( fractions[i + 1] ) - cast< S >( fractions[i] ) );
    }
};

// Spec 0028 (35): the design's switch at an epoch: its mean state, threshold and radius.
struct SwitchEntry
{
    AveragedState< double > state{};
    double threshold{ 0.0 };
    double radius{ 0.0 };
};

// The design's switch in time, linear between its epochs, constant outside; empty: none (the thrust on throughout).
struct SwitchView
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    std::span< const Tdb > epochs{};
    std::span< const SwitchEntry > entries{};

    [[nodiscard]] LUNORBIT_HD bool empty() const noexcept { return entries.empty(); }

    [[nodiscard]] LUNORBIT_HD SwitchEntry at( const Tdb& t_ref, double dt ) const noexcept
    {
        if ( epochs.size() < 2 || !( epochs.front() < t_ref ) )
        {
            return entries.front();
        }
        if ( !( t_ref < epochs.back() ) )
        {
            return entries.back();
        }
        const std::size_t i = detail::steered_flight_impl::interval( epochs, t_ref );
        const double length = ( epochs[i + 1] - epochs[i] ).to_seconds();
        double s = ( ( t_ref - epochs[i] ).to_seconds() + dt ) / length;
        if ( s < 0.0 ) // std::clamp's order: below, then above
        {
            s = 0.0;
        }
        else if ( 1.0 < s )
        {
            s = 1.0;
        }
        const SwitchEntry& a = entries[i];
        const SwitchEntry& b = entries[i + 1];
        return SwitchEntry{ .state = a.state + s * ( b.state - a.state ),
                            .threshold = a.threshold + s * ( b.threshold - a.threshold ),
                            .radius = a.radius + s * ( b.radius - a.radius ) };
    }
};

// Spec 0028 (16), (35), (41), (76): the model's dynamics f plus the thrust along the law's direction on the osculating
// state (turned by the model's pointing error), over the falling mass (linear in time) or, with the design's switch,
// switched by it at the osculating true longitude over the design's mass, and off in the model's own shadow where the
// design has eclipses; `coasting` (an outage, spec 0031 (3)): the thrust off throughout. A switched model as f is.
template< class F, class L = double >
struct SteeredFlight
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    using Error = F::Error;
    using Mode = F::Mode;
    static constexpr std::size_t switch_count = F::switch_count;
    static constexpr bool continuous_switches = true;

    const F* f{ nullptr };
    LawView< L > law{};
    double mu{ 0.0 };     // km^3/s^2, of the elements the law reads
    double thrust{ 0.0 }; // kN
    double flow{ 0.0 };   // kg/s
    double mass{ 0.0 };   // kg at `start`
    Tdb start{};
    SwitchView design{};                   // spec 0028 (35); empty: the thrust on throughout, the mass linear in time
    const AveragedModel* model{ nullptr }; // the design's (its switch's score, its eclipses, its pointing error)
    bool coasting{ false };

    [[nodiscard]] LUNORBIT_HD bool switched() const noexcept { return model->fraction < 1.0 || !law.fractions.empty(); }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] LUNORBIT_HD Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        auto xdot = ( *f )( t_ref, dt, x );
        if ( !xdot || coasting )
        {
            return xdot;
        }
        const Costates< S > lambda = law.template at< S >( t_ref, dt );
        const Vec3< S > u = steered_direction( x, lambda, mu, model ); // the model's pointing error (41), where any
        if ( design.empty() )
        {
            const S m = S{ mass - flow * ( t_ref - start ).to_seconds() } - flow * S{ dt };
            for ( int k = 0; k < 3; ++k )
            {
                ( *xdot )[3 + k] = ( *xdot )[3 + k] + thrust * u[k] / m;
            }
            return xdot;
        }
        // (35): the design's mean state, threshold and radius at t; the score on the mean orbit at the osculating true
        // longitude.
        const SwitchEntry entry = design.at( t_ref, math::primal( dt ) );
        AveragedState< S > mean;
        for ( int j = 0; j < 6; ++j )
        {
            mean[j] = S{ entry.state[j] };
        }
        S on{ 1.0 };
        if ( switched() )
        {
            const S longitude = equinoctial( x, mu ).L;
            const S score = switch_score( mean, lambda, longitude, *model );
            on = throttle( score, ThrustSwitch< S >{ .threshold = entry.threshold, .radius = S{ entry.radius } } );
        }
        // (76): off in the flight model's shadow (its contacts end the steps).
        if constexpr ( requires { f->shadow( t_ref, dt, x ); } )
        {
            if ( model->eclipses )
            {
                const auto nu = f->shadow( t_ref, dt, x );
                if ( !nu )
                {
                    return Unexpected{ nu.error() };
                }
                on = on * *nu;
            }
        }
        for ( int k = 0; k < 3; ++k )
        {
            ( *xdot )[3 + k] = ( *xdot )[3 + k] + thrust * on * u[k] / mean[5];
        }
        return xdot;
    }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] LUNORBIT_HD Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x, const Mode& /*mode*/ ) const
    {
        return ( *this )( t_ref, dt, x );
    }

    [[nodiscard]] LUNORBIT_HD bool has_contacts() const noexcept { return f->has_contacts(); }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] LUNORBIT_HD auto switching( const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        return f->switching( t_ref, dt, x );
    }

    [[nodiscard]] LUNORBIT_HD Mode next_mode( const Mode& m, std::size_t j, bool rising ) const noexcept
    {
        return f->next_mode( m, j, rising );
    }
};

// The model's dynamics f in axes turned by a fixed rotation (spec 0028 increment 3: the transfer's frame, the Earth's
// equator at the start): y = Q x for the position and the velocity, dy/dt = Q f( Q^T y ); a switched model as f is,
// its switching functions on the state turned back.
template< class F >
struct Rotated
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    using Error = F::Error;
    using Mode = F::Mode;
    static constexpr std::size_t switch_count = F::switch_count;
    static constexpr bool continuous_switches = F::continuous_switches;

    const F* f{ nullptr };
    Mat3d q{ Mat3d::Identity() }; // rows: the axes in f's frame

    template< math::Real S >
    [[nodiscard]] LUNORBIT_HD Vec< S, 6 > turned( const Mat3d& m, const Vec< S, 6 >& x ) const
    {
        Vec< S, 6 > out;
        for ( int i = 0; i < 3; ++i )
        {
            out[i] = m( i, 0 ) * x[0] + m( i, 1 ) * x[1] + m( i, 2 ) * x[2];
            out[3 + i] = m( i, 0 ) * x[3] + m( i, 1 ) * x[4] + m( i, 2 ) * x[5];
        }
        return out;
    }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] LUNORBIT_HD Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& y ) const
    {
        const Mat3d back = q.transpose();
        auto xdot = ( *f )( t_ref, dt, turned( back, y ) );
        if ( !xdot )
        {
            return xdot;
        }
        return turned( q, *xdot );
    }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] LUNORBIT_HD Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& y, const Mode& /*mode*/ ) const
    {
        return ( *this )( t_ref, dt, y );
    }

    [[nodiscard]] LUNORBIT_HD bool has_contacts() const noexcept { return f->has_contacts(); }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] LUNORBIT_HD auto switching( const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& y ) const
    {
        const Mat3d back = q.transpose();
        return f->switching( t_ref, dt, turned( back, y ) );
    }

    // Spec 0028 (76): f's shadow factor at the state turned back.
    template< math::Real S, math::Real Dt >
        requires requires( const F& g, const Tdb& t, const Dt& d, const Vec< S, 6 >& v ) { g.shadow( t, d, v ); }
    [[nodiscard]] LUNORBIT_HD auto shadow( const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& y ) const
    {
        const Mat3d back = q.transpose();
        return f->shadow( t_ref, dt, turned( back, y ) );
    }

    [[nodiscard]] LUNORBIT_HD Mode next_mode( const Mode& m, std::size_t j, bool rising ) const noexcept
    {
        return f->next_mode( m, j, rising );
    }
};
// NOLINTEND(readability-redundant-member-init)

} // namespace lunorbit::dynamics
