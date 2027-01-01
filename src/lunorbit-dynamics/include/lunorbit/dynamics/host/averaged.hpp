// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The averaged dynamics propagated (spec 0028 increment 1), tier H: the costates as nodes in time, linearly
// interpolated between them and constant outside, the right-hand side for `integrate`,
// and the propagation from one epoch to another in pieces that end at the nodes (where the law has its kinks), so
// that the integrator's steps never straddle one.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit::dynamics
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0028 (8), (36): the costates as a function of time: values at increasing epochs, linear between them, the first
// before the first epoch and the last after the last. One node: constant. With `fractions` (one per epoch, empty: the
// model's), the thrust's fraction of each revolution the same way.
template< math::Real T >
struct AdjointNodes
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    std::vector< Tdb > epochs{};
    std::vector< Costates< T > > values{};
    std::vector< T > fractions{};

    // The fraction at t_ref + dt (spec 0028 (36)); `fractions` not empty.
    template< math::Real S, math::Real Dt >
    [[nodiscard]] S fraction_at( const Tdb& t_ref, const Dt& dt ) const
    {
        return view().template fraction_at< S >( t_ref, dt );
    }

    // The costates at t_ref + dt (dt seconds, of value zero or a small offset within a step).
    template< math::Real S, math::Real Dt >
    [[nodiscard]] Costates< S > at( const Tdb& t_ref, const Dt& dt ) const
    {
        return view().template at< S >( t_ref, dt );
    }

    // Spec 0031: the nodes as the tier-K law (one implementation of the interpolation).
    [[nodiscard]] LawView< T > view() const noexcept
    {
        return LawView< T >{ .epochs = epochs, .values = values, .fractions = fractions };
    }
};

// Spec 0028 (72): J2000.0, 2000-01-01T12:00:00 TDB (the bodies' epoch counts from it).
[[nodiscard]] inline time_frames::Epoch< time_frames::TimeScale::TDB > j2000() noexcept
{
    return time_frames::Epoch< time_frames::TimeScale::TDB >::from_offset( time_frames::Duration::from_hours( 12 ) );
}

// The right-hand side for `integrate`: f( t_ref, dt, x ) of the averaged state under the costates' law; at the time of
// the model's bodies (72), where it has any.
template< math::Real T >
struct AveragedDynamics
{
    const AveragedModel* model{ nullptr };
    const AdjointNodes< T >* adjoint{ nullptr };

    template< math::Real S, math::Real Dt >
    [[nodiscard]] AveragedState< S > operator()(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
        const AveragedState< S >& x ) const
    {
        const Costates< S > lambda = adjoint->template at< S >( t_ref, dt );
        const At< S > time{ detail::averaged_impl::timed( *model )
                                ? S{ ( t_ref - j2000() ).to_seconds() - model->bodies.epoch } + S{ dt }
                                : S{ 0.0 } };
        if ( adjoint->fractions.empty() )
        {
            return averaged_rates( x, lambda, *model, time );
        }
        return averaged_rates( x, lambda, *model, adjoint->template fraction_at< S >( t_ref, dt ), time );
    }
};

// An averaged propagation: its pieces, one per node interval it crosses.
template< math::Real T >
struct AveragedArc
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    std::vector< Solution< T, 6, time_frames::TimeScale::TDB > > pieces{};

    [[nodiscard]] std::expected< AveragedState< T >, Error > state( const Tdb& t ) const
    {
        for ( const auto& piece : pieces )
        {
            if ( !( piece.end.t < t ) )
            {
                return piece.state( t );
            }
        }
        return std::unexpected{ Error{ .component = "dynamics.averaged",
                                       .message = std::format( "{} after the arc", t ) } };
    }

    [[nodiscard]] AveragedState< T > end() const { return pieces.back().end.x; }
};
// NOLINTEND(readability-redundant-member-init)

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0028 (35): a design's switch in time, for the flight: at each epoch of a grid the averaged state, the
// threshold and the radius (31), (32); linear between the epochs, the first before them and the last after.
struct SwitchTable
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    using Entry = SwitchEntry;

    std::vector< Tdb > epochs{};
    std::vector< Entry > entries{};

    [[nodiscard]] Entry at( const Tdb& t_ref, double dt ) const
    {
        return SwitchView{ .epochs = epochs, .entries = entries }.at( t_ref, dt );
    }
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0028 increment 1: the averaged state x0 at t0 propagated to t1 under the law of `adjoint`, the pieces ending at
// the nodes between t0 and t1.
template< math::Real T >
[[nodiscard]] std::expected< AveragedArc< T >, Error > propagate_averaged(
    const AveragedModel& model, const AdjointNodes< T >& adjoint,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t0, const AveragedState< T >& x0,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const Options& options = {} )
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    if ( !( t0 < t1 ) || adjoint.values.empty() ||
         adjoint.values.size() != std::max< std::size_t >( adjoint.epochs.size(), 1 ) ||
         ( !adjoint.fractions.empty() && adjoint.fractions.size() != adjoint.values.size() ) ||
         !std::ranges::is_sorted( adjoint.epochs ) || !( model.mu > 0.0 ) || !( model.exhaust > 0.0 ) ||
         model.samples < 4 )
    {
        return std::unexpected{ Error{
            .component = "dynamics.averaged",
            .message = "an averaged propagation needs t0 before t1, a node value per epoch (epochs increasing), mu, "
                       "an exhaust velocity and at least 4 points" } };
    }
    std::vector< Tdb > ends;
    for ( const Tdb& e : adjoint.epochs )
    {
        if ( t0 < e && e < t1 )
        {
            ends.push_back( e );
        }
    }
    ends.push_back( t1 );
    const AveragedDynamics< T > f{ .model = &model, .adjoint = &adjoint };
    AveragedArc< T > out;
    Tdb from = t0;
    AveragedState< T > x = x0;
    for ( const Tdb& to : ends )
    {
        auto piece = integrate( f, from, x, to, options );
        if ( !piece )
        {
            return std::unexpected{ piece.error() };
        }
        x = piece->end.x;
        from = to;
        out.pieces.push_back( std::move( *piece ) );
    }
    return out;
}

} // namespace lunorbit::dynamics

namespace lunorbit::dynamics
{

// Spec 0028 (35): the switch of the averaged arc `arc` under `law` from t0 to t1, tabulated every `step` seconds and at
// the law's nodes (where the costates have their kinks); for eclipses (76) its states (the threshold 0 and the radius 1
// where the thrust is not switched).
[[nodiscard]] inline std::expected< SwitchTable, Error > switch_table(
    const AveragedModel& model, const AdjointNodes< double >& law, const AveragedArc< double >& arc,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, double step )
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    const bool switched = model.fraction < 1.0 || !law.fractions.empty();
    if ( !( t0 < t1 ) || !( step > 0.0 ) || ( !switched && !model.eclipses ) )
    {
        return std::unexpected{ Error{
            .component = "dynamics.averaged",
            .message = "a switch table needs t0 before t1, a step and a fraction below one or eclipses" } };
    }
    const double span = ( t1 - t0 ).to_seconds();
    std::vector< Tdb > epochs;
    const auto count = static_cast< std::int64_t >( std::ceil( span / step ) );
    for ( std::int64_t k = 0; k < count; ++k )
    {
        const auto offset =
            time_frames::Duration::nearest( span * static_cast< double >( k ) / static_cast< double >( count ) );
        if ( !offset )
        {
            return std::unexpected{ Error{ .component = "dynamics.averaged", .message = "a switch table's span" } };
        }
        epochs.push_back( t0 + *offset );
    }
    for ( const Tdb& e : law.epochs )
    {
        if ( t0 < e && e < t1 )
        {
            epochs.push_back( e );
        }
    }
    epochs.push_back( t1 );
    std::ranges::sort( epochs );
    const auto repeated = std::ranges::unique( epochs );
    epochs.erase( repeated.begin(), repeated.end() );
    SwitchTable out;
    for ( const Tdb& t : epochs )
    {
        const auto x = arc.state( t );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        ThrustSwitch< double > sw{ .threshold = 0.0, .radius = 1.0 };
        if ( switched )
        {
            const Costates< double > lambda = law.at< double >( t, 0.0 );
            const double fraction = law.fractions.empty() ? model.fraction : law.fraction_at< double >( t, 0.0 );
            // (78): with eclipses the switch of the time in the light, at the table's time.
            const At< double > time{ ( t - j2000() ).to_seconds() - model.bodies.epoch };
            sw = thrust_switch( *x, lambda, model, fraction, time );
        }
        out.epochs.push_back( t );
        out.entries.push_back( SwitchTable::Entry{ .state = *x, .threshold = sw.threshold, .radius = sw.radius } );
    }
    return out;
}

} // namespace lunorbit::dynamics
