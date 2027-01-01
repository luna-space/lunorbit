// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Chebyshev series evaluation by Clenshaw summation (spec 0002, eqs. (3)-(4)).
// Tier K (ADR-0025): header-only, no allocation, no exceptions, device-callable.

#include <array>
#include <cstddef>

#include "lunorbit/config.hpp"

namespace lunorbit::math
{

// Value and first derivative with respect to the normalised argument tau.
template< class T >
struct ChebyshevValueDerivative
{
    T value;
    T derivative;
};

// Sum_{k=0}^{n-1} c[k] T_k(tau).
// Preconditions: n >= 1, c points to n coefficients, tau in [-1, 1] (not
// checked: tier K hot path). T is a lunorbit scalar type (ADR-0005); the
// coefficients are double.
template< class T >
LUNORBIT_HD constexpr T chebyshev_sum( const double* c, std::size_t n, const T& tau ) noexcept
{
    const T two_tau = tau + tau;
    T b1{ 0.0 };
    T b2{ 0.0 };
    for ( std::size_t k = n - 1; k >= 1; --k )
    {
        const T b0 = two_tau * b1 - b2 + c[k];
        b2 = b1;
        b1 = b0;
    }
    return tau * b1 - b2 + c[0];
}

// Three series with the same tau and length at once (the components of a position): the same operations as three
// chebyshev_sum calls, so bitwise equal, but three independent recurrences in one loop, which the CPU overlaps
// (one recurrence is a chain of dependent multiply-adds). c[j] points to the n coefficients of series j.
template< class T >
LUNORBIT_HD constexpr std::array< T, 3 > chebyshev_sum3(
    const std::array< const double*, 3 >& c, std::size_t n, const T& tau ) noexcept
{
    const T two_tau = tau + tau;
    std::array< T, 3 > b1{ T{ 0.0 }, T{ 0.0 }, T{ 0.0 } };
    std::array< T, 3 > b2 = b1;
    for ( std::size_t k = n - 1; k >= 1; --k )
    {
        for ( std::size_t j = 0; j < 3; ++j )
        {
            const T b0 = two_tau * b1[j] - b2[j] + c[j][k];
            b2[j] = b1[j];
            b1[j] = b0;
        }
    }
    std::array< T, 3 > out{};
    for ( std::size_t j = 0; j < 3; ++j )
    {
        out[j] = tau * b1[j] - b2[j] + c[j][0];
    }
    return out;
}

// Value and d/dtau of Sum_{k=0}^{n-1} c[k] T_k(tau), in one Clenshaw pass.
// With b_k = 2 tau b_{k+1} - b_{k+2} + c_k, the derivative recurrence is
// b'_k = 2 b_{k+1} + 2 tau b'_{k+1} - b'_{k+2}; f = tau b_1 - b_2 + c_0 and
// f' = b_1 + tau b'_1 - b'_2. Same preconditions as chebyshev_sum.
template< class T >
LUNORBIT_HD constexpr ChebyshevValueDerivative< T > chebyshev_sum_and_derivative(
    const double* c, std::size_t n, const T& tau ) noexcept
{
    const T two_tau = tau + tau;
    T b1{ 0.0 };
    T b2{ 0.0 };
    T d1{ 0.0 };
    T d2{ 0.0 };
    for ( std::size_t k = n - 1; k >= 1; --k )
    {
        const T d0 = ( b1 + b1 ) + two_tau * d1 - d2;
        const T b0 = two_tau * b1 - b2 + c[k];
        b2 = b1;
        b1 = b0;
        d2 = d1;
        d1 = d0;
    }
    return { tau * b1 - b2 + c[0], b1 + tau * d1 - d2 };
}

} // namespace lunorbit::math
