// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Analytical two-body solution (elliptic orbits) by f and g functions with the eccentric anomaly difference
// (Montenbruck and Gill, Satellite Orbits, section 2.2): the oracle of spec 0003 tests 1 and 2.
#include <cmath>

#include "lunorbit/math/eigen.hpp"

namespace lunorbit::dynamics::test
{

// State at time t [s] after x0 = ( r0, v0 ) for gravitational parameter mu.
inline Vec6d kepler_state( const Vec6d& x0, double mu, double t )
{
    const Vec3d r0 = x0.head< 3 >();
    const Vec3d v0 = x0.tail< 3 >();
    const double r0n = r0.norm();
    const double a = 1.0 / ( 2.0 / r0n - v0.squaredNorm() / mu );
    const double n = std::sqrt( mu / ( a * a * a ) );
    const double es = r0.dot( v0 ) / std::sqrt( mu * a ); // e sin E0
    const double ec = 1.0 - r0n / a;                      // e cos E0

    // Kepler's equation for dE = E - E0: n t = dE - ec sin dE + es ( 1 - cos dE ).
    const double mean_motion_t = n * t;
    double de = mean_motion_t;
    for ( int k = 0; k < 100; ++k )
    {
        const double g = de - ec * std::sin( de ) + es * ( 1.0 - std::cos( de ) ) - mean_motion_t;
        const double dg = 1.0 - ec * std::cos( de ) + es * std::sin( de );
        const double step = g / dg;
        de -= step;
        if ( std::abs( step ) <= 1e-15 * ( 1.0 + std::abs( de ) ) )
        {
            break;
        }
    }
    const double c = std::cos( de );
    const double s = std::sin( de );
    const double r_norm = a * ( 1.0 - ec * c + es * s );
    const double f = 1.0 - a / r0n * ( 1.0 - c );
    const double g = t - ( de - s ) / n;
    const double fdot = -std::sqrt( mu * a ) * s / ( r_norm * r0n );
    const double gdot = 1.0 - a / r_norm * ( 1.0 - c );
    Vec6d x;
    x.head< 3 >() = f * r0 + g * v0;
    x.tail< 3 >() = fdot * r0 + gdot * v0;
    return x;
}

} // namespace lunorbit::dynamics::test
