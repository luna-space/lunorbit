// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Automatic differentiation with lunorbit::ad and dual numbers: the program behind docs/guide/autodiff.md.
//
//   build/<preset>/examples/example_autodiff
#include <cmath>
#include <cstdio>
#include <exception>
#include <print>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/ad.hpp"
#include "lunorbit/math/host/format.hpp"
#include "lunorbit/math/jacobian.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace math = lunorbit::math;
using lunorbit::Mat3d;
using lunorbit::Vec3;
using lunorbit::Vec3d;

namespace
{

// [functions]
// Written once for any scalar type: double, or a dual number that carries derivatives along.
const auto f = []( const auto& x ) { return lunorbit::sin( x ) * lunorbit::exp( 0.5 * x ); };

// Potential and acceleration of a point mass, with the gravitational parameter as an input.
const auto potential = []( const auto& r, const auto& mu ) { return mu / lunorbit::norm( r ); };

const auto acceleration = []( const auto& r, const auto& mu )
{
    using T = lunorbit::ScalarOf< decltype( r ) >;
    const T r2 = lunorbit::squared_norm( r );
    const T k = -mu / ( r2 * lunorbit::sqrt( r2 ) );
    return Vec3< T >{ k * r };
};
// [functions]

int run()
{
    // [derivative]
    const auto [y, dy] = lunorbit::ad::derivative( f, 0.7 );
    std::println( "f(0.7) = {:.15f}, f'(0.7) = {:.15f}", y, dy );
    // [derivative]
    const double exact = ( std::cos( 0.7 ) + 0.5 * std::sin( 0.7 ) ) * std::exp( 0.35 );
    std::println( "  exact f'(0.7) = {:.15f}", exact );

    // [gradient]
    const double mu = 398600.4415;           // km^3/s^2
    const Vec3d r{ 7000.0, 1000.0, -500.0 }; // km
    const auto [u, du_dr] = lunorbit::ad::gradient( potential, r, lunorbit::ad::constant( mu ) );
    std::println( "grad U = {:.12e}", du_dr ); // equals the acceleration
    // [gradient]
    std::println( "a      = {:.12e}", acceleration( r, mu ) );

    // [jacobian]
    const auto [a, da_dr] = lunorbit::ad::jacobian( acceleration, r, lunorbit::ad::constant( mu ) );
    std::println( "da/dr row 0 = {:.6e}, trace = {:.1e}", da_dr.row( 0 ), da_dr.trace() );
    // [jacobian]

    // [parameter]
    const auto [a2, da_dr2, da_dmu] = lunorbit::ad::jacobian( acceleration, r, mu );
    std::println( "da/dmu = {:.6e}", da_dmu ); // a / mu
    // [parameter]
    std::println( "a / mu = {:.6e}", a / mu );

    // [dual]
    using D1 = math::Dual< double, math::Static< 1 > >; // value and one derivative column
    const D1 x = D1::variable( 0.7, 0 );                // x = 0.7 is variable 0: dx/dx = 1
    const D1 fx = f( x );
    std::println( "f(x) = {:.6f}: value {:.6f}, derivative {:.6f}", fx, fx.v, fx.d[0] );
    // [dual]

    // [seed]
    using D3 = math::Dual< double, math::Static< 3 > >;
    const Vec3< D3 > rd = math::seed< D3 >( r ); // r[0], r[1], r[2] are variables 0, 1, 2
    const Vec3< D3 > ad = acceleration( rd, mu );
    const Mat3d j = math::jacobian( ad );      // row i: derivatives of a[i]
    const Vec3d a_values = math::values( ad ); // bitwise equal to acceleration( r, mu )
    // [seed]
    std::println( "same Jacobian as lunorbit::ad: {}, same values as double: {}", j == da_dr, a_values == a );

    // [second-derivative]
    using Inner = math::Dual< double, math::Static< 1 > >;
    using Outer = math::Dual< Inner, math::Static< 1 > >;
    const Outer x2 = Outer::variable( Inner::variable( 0.7, 0 ), 0 );
    const Outer y2 = f( x2 );
    std::println( "f'(0.7) = {:.15f}, f''(0.7) = {:.15f}", y2.d[0].v, y2.d[0].d[0] );
    // [second-derivative]

    // [bounded]
    using DB = math::Dual< double, math::Bounded< 8 > >; // up to 8 columns, count chosen at run time
    const Vec3< DB > rb = math::seed< DB >( r, 0, 3 );   // 3 columns
    const auto jb = math::jacobian( acceleration( rb, mu ) );
    // [bounded]
    std::println( "Bounded<8>: {} x {} Jacobian, equal to Static<3>: {}", jb.rows(), jb.cols(), jb == j );
    return 0;
}

} // namespace

int main()
{
    try
    {
        return run();
    }
    catch ( const std::exception& e ) // output errors
    {
        std::fputs( e.what(), stderr );
        std::fputc( '\n', stderr );
        return 1;
    }
}
