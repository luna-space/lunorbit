// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The Lobatto IIIA tableau (spec 0009 revision 2, eq. (5)), tier H: computed in long double from the nodes and
// rounded once. Tests check the simplifying assumptions B( 2s - 2 ) and C( s ) and the textbook values for s = 3, 4.
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <numbers>

#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/host/error.hpp"

namespace lunorbit::dynamics
{

namespace detail::lobatto_tableau_impl
{

using Real = long double;
using Poly = std::array< Real, max_lobatto_nodes + 1 >; // coefficients of tau^0 .. tau^s

// Legendre P_n( x ) and P_{n-1}( x ) by the three-term recurrence.
inline std::array< Real, 2 > legendre( std::size_t n, Real x )
{
    Real previous = 1.0L;
    Real current = x;
    for ( std::size_t k = 1; k < n; ++k )
    {
        const auto kr = static_cast< Real >( k );
        const Real next = ( ( 2.0L * kr + 1.0L ) * x * current - kr * previous ) / ( kr + 1.0L );
        previous = current;
        current = next;
    }
    return { current, previous };
}

// The k-th root (ascending, 1 <= k < n) of P_n' on ( -1, 1 ): Newton from the Chebyshev-Gauss-Lobatto point, with
// P_n' = n ( x P_n - P_{n-1} ) / ( x^2 - 1 ) and ( 1 - x^2 ) P_n'' = 2 x P_n' - n ( n + 1 ) P_n.
inline Real interior_node( std::size_t n, std::size_t k )
{
    const auto nr = static_cast< Real >( n );
    Real x = -std::cos( std::numbers::pi_v< Real > * static_cast< Real >( k ) / nr );
    for ( int iteration = 0; iteration < 100; ++iteration )
    {
        const auto [pn, pm] = legendre( n, x );
        const Real d1 = nr * ( x * pn - pm ) / ( x * x - 1.0L );
        const Real d2 = ( 2.0L * x * d1 - nr * ( nr + 1.0L ) * pn ) / ( 1.0L - x * x );
        const Real dx = d1 / d2;
        x -= dx;
        if ( std::fabs( dx ) <= 1e-19L )
        {
            break;
        }
    }
    return x;
}

// The nodes c_0 = 0 < ... < c_{s-1} = 1, symmetric about 1/2: the upper half mirrors the lower, and the middle
// node of odd s is exactly 1/2.
inline std::array< Real, max_lobatto_nodes > nodes( std::size_t s )
{
    const std::size_t n = s - 1; // the interior nodes are the roots of P_n'
    std::array< Real, max_lobatto_nodes > c{};
    c[s - 1] = 1.0L;
    for ( std::size_t k = 1; k < n; ++k )
    {
        Real x = 0.0L;
        if ( 2 * k < n )
        {
            x = interior_node( n, k );
        }
        else if ( 2 * k > n )
        {
            x = -interior_node( n, n - k );
        }
        c[k] = ( 1.0L + x ) / 2.0L;
    }
    return c;
}

// L_j( tau ) = int_0^tau l_j = sum_q e_q tau^q, with l_j( tau ) = prod_{m != j} ( tau - c_m ) / ( c_j - c_m ).
inline Poly integrated_basis( const std::array< Real, max_lobatto_nodes >& c, std::size_t s, std::size_t j )
{
    Poly l{};
    l[0] = 1.0L;
    Real denominator = 1.0L;
    for ( std::size_t m = 0; m < s; ++m )
    {
        if ( m == j )
        {
            continue;
        }
        for ( std::size_t q = s; q-- > 0; )
        {
            l[q + 1] += l[q];
            l[q] *= -c[m];
        }
        denominator *= c[j] - c[m];
    }
    Poly e{};
    for ( std::size_t q = 1; q <= s; ++q )
    {
        e[q] = l[q - 1] / ( denominator * static_cast< Real >( q ) );
    }
    return e;
}

// The same polynomial in powers of tau - 1/2 (Taylor shift by repeated synthetic division).
inline Poly centred( Poly g, std::size_t s )
{
    for ( std::size_t k = 0; k <= s; ++k )
    {
        for ( std::size_t q = s; q > k; --q )
        {
            g[q - 1] += 0.5L * g[q];
        }
    }
    return g;
}

inline Real evaluate( const Poly& e, std::size_t s, Real tau )
{
    Real v = 0.0L;
    for ( std::size_t q = s; q > 0; --q )
    {
        v = ( v + e[q] ) * tau;
    }
    return v;
}

} // namespace detail::lobatto_tableau_impl

// The s-node tableau, 2 <= s <= max_lobatto_nodes: order 2s - 2 at the step ends, s + 1 for the dense output.
[[nodiscard]] inline std::expected< LobattoTableau, Error > lobatto_tableau( std::size_t nodes )
{
    using namespace detail::lobatto_tableau_impl;
    if ( nodes < 2 || nodes > max_lobatto_nodes )
    {
        return std::unexpected{ Error{ .component = "dynamics.lobatto",
                                       .message =
                                           std::format( "{} Lobatto nodes (2 to {})", nodes, max_lobatto_nodes ) } };
    }
    const std::size_t s = nodes;
    const auto c = detail::lobatto_tableau_impl::nodes( s );
    LobattoTableau t;
    t.nodes = s;
    for ( std::size_t j = 0; j < s; ++j )
    {
        t.c[j] = static_cast< double >( c[j] );
        const Poly e = integrated_basis( c, s, j );
        for ( std::size_t i = 0; i < s; ++i )
        {
            t.a[i][j] = static_cast< double >( evaluate( e, s, c[i] ) );
        }
        const Poly g = centred( e, s );
        for ( std::size_t q = 0; q <= s; ++q )
        {
            t.e[j][q] = static_cast< double >( g[q] );
        }
    }
    return t;
}

} // namespace lunorbit::dynamics
