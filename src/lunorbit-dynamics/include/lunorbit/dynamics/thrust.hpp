// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A thruster's thrust (spec 0027 (1), (2)), tier K: three components that are model parameters [kN], held in the
// orbital frame (RTN about the centre) or fixed in ICRF, and the mass flow they cost. Generic over the scalar type and
// branch-free on state values (ADR-0005); dual numbers run through.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

// The standard gravity of the specific impulse [km/s^2] (spec 0019 (4), spec 0027 (2)).
inline constexpr double standard_gravity_km_s2 = 9.80665e-3;

// The data of a thrust term: the parameter of each component [kN] (radial, along-track, cross-track; or x, y, z in
// ICRF), the frame, and the specific impulse of its thruster [s].
struct ThrustData
{
    std::array< std::int32_t, 3 > parameters{ -1, -1, -1 };
    double specific_impulse{ 0.0 };
    bool inertial{ false }; // true: the components are fixed in ICRF; false: held in RTN
};

// Spec 0027 (1) without the mass: the thrust R( r, v ) F [kN] in ICRF, R the RTN axes about the centre (spec 0014 (13))
// or the identity.
template< math::Real T, class Tp >
[[nodiscard]] LUNORBIT_HD Vec3< T > thrust_force(
    const Vec3< T >& r, const Vec3< T >& v, const ThrustData& data, std::span< const Tp > p ) noexcept
{
    Vec3< T > f = Vec3< T >::Zero();
    if ( data.inertial )
    {
        for ( std::size_t k = 0; k < 3; ++k )
        {
            if ( data.parameters[k] >= 0 )
            {
                f[static_cast< int >( k )] += p[static_cast< std::size_t >( data.parameters[k] )];
            }
        }
        return f;
    }
    const RtnAxes< T > rtn = rtn_axes( r, v );
    for ( std::size_t k = 0; k < 3; ++k )
    {
        if ( data.parameters[k] < 0 )
        {
            continue;
        }
        const Tp& component = p[static_cast< std::size_t >( data.parameters[k] )];
        for ( int i = 0; i < 3; ++i )
        {
            f[i] += component * rtn.axes[k][i];
        }
    }
    return f;
}

// Spec 0027 (2): the mass flow of one thrust term, -|F| / ( g0 Isp ) [kg/s] (F in kN, g0 in km/s^2), from its
// parameters. A thrust of zero
// flows nothing, with no derivative (|F| has none there: such components are not estimated, spec 0027).
template< class Tp >
[[nodiscard]] LUNORBIT_HD Tp thrust_flow( const ThrustData& data, std::span< const Tp > p ) noexcept
{
    Tp f2{ 0.0 };
    for ( std::size_t k = 0; k < 3; ++k )
    {
        if ( data.parameters[k] >= 0 )
        {
            const Tp& c = p[static_cast< std::size_t >( data.parameters[k] )];
            f2 += c * c;
        }
    }
    if ( !( math::primal( f2 ) > 0.0 ) )
    {
        return Tp{ 0.0 };
    }
    using std::sqrt;
    return -sqrt( f2 ) / ( standard_gravity_km_s2 * data.specific_impulse );
}

} // namespace lunorbit::dynamics
