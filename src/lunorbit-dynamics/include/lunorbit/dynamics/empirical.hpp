// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Empirical accelerations (spec 0014, increment 3), tier K: constant components in the radial, along-track and
// cross-track directions about the centre, eq. (13), and, since revision 8, components once per revolution, (13a): a
// cosine and a sine of the argument of latitude each. The components are model parameters; which of them are present is
// model structure. Generic over the scalar type and branch-free on data values (ADR-0005); dual numbers run through.
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit::dynamics
{

// The components of an empirical term, in the order radial, along-track, cross-track.
inline constexpr std::size_t empirical_components = 3;

// The data of an empirical term: the index of the parameter of each component; -1: no component. `parameters` are the
// constants of (13); `cosine` and `sine` the once-per-revolution amplitudes of (13a).
struct EmpiricalData
{
    std::array< std::int32_t, empirical_components > parameters{ -1, -1, -1 };
    std::array< std::int32_t, empirical_components > cosine{ -1, -1, -1 };
    std::array< std::int32_t, empirical_components > sine{ -1, -1, -1 };

    // Whether the term has a once-per-revolution component (model structure).
    [[nodiscard]] LUNORBIT_HD constexpr bool periodic() const noexcept
    {
        for ( std::size_t k = 0; k < empirical_components; ++k )
        {
            if ( cosine[k] >= 0 || sine[k] >= 0 )
            {
                return true;
            }
        }
        return false;
    }
};

// Spec 0014 (13): the radial, along-track and cross-track unit vectors at position r and velocity v (relative to the
// centre).
template< math::Real T >
struct RtnAxes
{
    std::array< Vec3< T >, empirical_components > axes{};
};

namespace detail::empirical_impl
{

// u / |u|, each element divided once.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > unit( const Vec3< T >& u ) noexcept
{
    const T n = norm( u );
    Vec3< T > out;
    for ( int i = 0; i < 3; ++i )
    {
        out[i] = u[i] / n;
    }
    return out;
}

} // namespace detail::empirical_impl

// R = r / |r|, N = ( r x v ) / |r x v|, T = N x R.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD RtnAxes< T > rtn_axes( const Vec3< T >& r, const Vec3< T >& v ) noexcept
{
    const Vec3< T > radial = detail::empirical_impl::unit( r );
    const Vec3< T > normal = detail::empirical_impl::unit( Vec3< T >{ cross( r, v ) } );
    return RtnAxes< T >{ .axes = { radial, Vec3< T >{ cross( normal, radial ) }, normal } };
}

// Spec 0014 (13a): the cosine and the sine of the argument of latitude u of the position's direction R in the orbit of
// normal N: the angle from the ascending node on the frame's equator, n = z x N. cos u = ( R . n ) / | n |,
// sin u = R_z / | n |, | n | = sin i (R is across N). Singular on an orbit in the frame's equator.
template< math::Real T >
struct LatitudeArgument
{
    T cosine{ 1.0 };
    T sine{ 0.0 };
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD LatitudeArgument< T > latitude_argument( const RtnAxes< T >& rtn ) noexcept
{
    const Vec3< T >& radial = rtn.axes[0];
    const Vec3< T >& normal = rtn.axes[2];
    const T node = sqrt( normal[0] * normal[0] + normal[1] * normal[1] );
    return LatitudeArgument< T >{ .cosine = ( radial[1] * normal[0] - radial[0] * normal[1] ) / node,
                                  .sine = radial[2] / node };
}

// Spec 0014 (13), (13a): a = sum over R, T, N of ( a_k + c_k cos u + s_k sin u ) e_k, the components from the
// parameters p.
template< math::Real T, class Tp >
[[nodiscard]] LUNORBIT_HD Vec3< T > empirical_acceleration(
    const Vec3< T >& r, const Vec3< T >& v, const EmpiricalData& e, std::span< const Tp > p ) noexcept
{
    const RtnAxes< T > rtn = rtn_axes( r, v );
    const bool periodic = e.periodic();
    const LatitudeArgument< T > u = periodic ? latitude_argument( rtn ) : LatitudeArgument< T >{};
    Vec3< T > a = Vec3< T >::Zero();
    for ( std::size_t k = 0; k < empirical_components; ++k )
    {
        if ( e.parameters[k] >= 0 )
        {
            const Tp& component = p[static_cast< std::size_t >( e.parameters[k] )];
            for ( int i = 0; i < 3; ++i )
            {
                a[i] += component * rtn.axes[k][i];
            }
        }
        if ( e.cosine[k] >= 0 )
        {
            const T component = p[static_cast< std::size_t >( e.cosine[k] )] * u.cosine;
            for ( int i = 0; i < 3; ++i )
            {
                a[i] += component * rtn.axes[k][i];
            }
        }
        if ( e.sine[k] >= 0 )
        {
            const T component = p[static_cast< std::size_t >( e.sine[k] )] * u.sine;
            for ( int i = 0; i < 3; ++i )
            {
                a[i] += component * rtn.axes[k][i];
            }
        }
    }
    return a;
}

} // namespace lunorbit::dynamics
