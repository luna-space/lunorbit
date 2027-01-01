// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Test models for the integrator and event tests (specs 0003, 0004): the Kepler problem, the node event, a
// switched model whose f jumps on z = 0 (spec 0003 test 9), and the slice dynamics with a scale factor of the
// central point mass as a 7th state (spec 0004 test 13).
#include <array>
#include <cstddef>
#include <cstdint>

#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/epoch.hpp"

#include "slice_support.hpp"

namespace lunorbit::dynamics::test
{

// Kepler problem, x' = ( v, -mu r / |r|^3 ).
struct Kepler
{
    using Error = NoError;
    double mu{ 1.0 };

    template< math::Real T, math::Real Dt, time_frames::TimeScale S >
    Expected< Vec< T, 6 >, Error > operator()(
        const time_frames::Epoch< S >& /*t*/, const Dt& /*dt*/, const Vec< T, 6 >& x ) const noexcept
    {
        const T r2 = square( x[0] ) + square( x[1] ) + square( x[2] );
        const T k = -mu / ( r2 * sqrt( r2 ) );
        Vec< T, 6 > f;
        f.template head< 3 >() = x.template tail< 3 >();
        f.template tail< 3 >() = k * x.template head< 3 >();
        return f;
    }
};

// g = z: ascending node (rising) and descending node (falling), in the error domain E of the dynamics.
template< class E >
struct NodeEvent
{
    template< time_frames::TimeScale S, class Dt, class T, int N >
    Expected< T, E > operator()(
        const time_frames::Epoch< S >& /*t*/, const Dt& /*dt*/, const Vec< T, N >& x ) const noexcept
    {
        return x[2];
    }
};

// Kepler plus a constant acceleration while z > 0 (spec 0003 test 9): f jumps on the switching surface z = 0.
// The mode, not the sign of z, selects the branch (ADR-0005).
struct NorthKick
{
    using Error = NoError;
    enum class Mode : std::uint8_t
    {
        South,
        North
    };
    static constexpr std::size_t switch_count = 1;
    double mu{ 1.0 };
    Vec3d accel{ Vec3d::Zero() };

    template< math::Real T, math::Real Dt, time_frames::TimeScale S >
    Expected< Vec< T, 6 >, Error > operator()(
        const time_frames::Epoch< S >& t, const Dt& dt, const Vec< T, 6 >& x, Mode m ) const noexcept
    {
        auto f = Kepler{ .mu = mu }( t, dt, x );
        if ( m == Mode::North )
        {
            f.value().template tail< 3 >() += accel;
        }
        return f;
    }

    template< time_frames::TimeScale S, class Dt, class T >
    Expected< std::array< T, 1 >, Error > switching(
        const time_frames::Epoch< S >& /*t*/, const Dt& /*dt*/, const Vec< T, 6 >& x ) const noexcept
    {
        return std::array< T, 1 >{ x[2] };
    }

    [[nodiscard]] static Mode next_mode( Mode /*m*/, std::size_t /*j*/, bool rising ) noexcept
    {
        return rising ? Mode::North : Mode::South;
    }

    [[nodiscard]] static Mode mode_at( const Vec6d& x ) noexcept { return x[2] > 0.0 ? Mode::North : Mode::South; }
};

// The same force without event handling: the right-hand side branches on the sign of z (only for comparison;
// model code must not do this, ADR-0005).
struct BranchingKick
{
    using Error = NoError;
    NorthKick model{};

    template< math::Real T, math::Real Dt, time_frames::TimeScale S >
    Expected< Vec< T, 6 >, Error > operator()(
        const time_frames::Epoch< S >& t, const Dt& dt, const Vec< T, 6 >& x ) const noexcept
    {
        return model( t, dt, x, primal( x[2] ) > 0.0 ? NorthKick::Mode::North : NorthKick::Mode::South );
    }
};

// Slice dynamics with a scale factor p = x[6] of the central point mass (spec 0004 test 13):
// a = a_slice + ( p - 1 ) a_pm, p' = 0.
struct ScaledSlice
{
    using Error = time_frames::DafError;
    SliceDynamics slice{};

    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt >
    Expected< Vec< T, 7 >, Error > operator()( const Tdb& t, const Dt& dt, const Vec< T, 7 >& x ) const noexcept
    {
        const Vec< T, 6 > x6 = x.template head< 6 >();
        const auto f6 = slice( t, dt, x6 );
        if ( !f6 )
        {
            return Unexpected{ f6.error() };
        }
        const Vec3< T > r = x.template head< 3 >();
        const Vec3< T > pm = point_mass_acceleration( r, slice.earth.mu );
        const T dp = x[6] - 1.0;
        Vec< T, 7 > f;
        f.template head< 6 >() = *f6;
        f.template segment< 3 >( 3 ) += dp * pm;
        f[6] = 0.0;
        return f;
    }
};

// Slice dynamics with two model parameters as states (zero derivative): scale factors of the central point mass
// (x[6]) and of J2 (x[7]) (spec 0004 test 10). Their columns of the STM are Psi of spec 0004 (8).
struct ParametrizedSlice
{
    using Error = time_frames::DafError;
    SliceDynamics slice{};

    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt >
    Expected< Vec< T, 8 >, Error > operator()( const Tdb& t, const Dt& dt, const Vec< T, 8 >& x ) const noexcept
    {
        const auto f6 = slice( t, dt, Vec< T, 6 >{ x.template head< 6 >() } );
        if ( !f6 )
        {
            return Unexpected{ f6.error() };
        }
        const Vec3< T > r = x.template head< 3 >();
        Vec< T, 8 > f;
        f.template head< 6 >() = *f6;
        f.template segment< 3 >( 3 ) += ( x[6] - 1.0 ) * point_mass_acceleration( r, slice.earth.mu ) +
                                        ( x[7] - 1.0 ) * j2_acceleration( r, slice.earth );
        f.template tail< 2 >().setZero();
        return f;
    }
};

} // namespace lunorbit::dynamics::test
