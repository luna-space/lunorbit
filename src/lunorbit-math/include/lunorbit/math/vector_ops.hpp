// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Fixed-order vector reductions for model code (ADR-0006, item 4; ADR-0019).
// Tier K (ADR-0025): header-only, no allocation, device-callable.
//
// Eigen's reductions (dot, squaredNorm, norm) vectorise for double but not for AD scalars, so the
// summation order and the last bits of the value differ between scalar types. These functions sum
// strictly from index 0 upwards for every element type and container (std::array, Eigen fixed-size
// vectors), so value parts stay bitwise equal to the plain computation. Model code uses them instead
// of Eigen's reductions.

#include <cstddef>
#include <type_traits>
#include <utility>

#include "lunorbit/config.hpp"
#include "lunorbit/math/real.hpp"

namespace lunorbit::math
{

// Element type of a vector-like container with operator[] and size().
template< class V >
using ElementOf = std::remove_cvref_t< decltype( std::declval< const V& >()[0] ) >;

// a[0] b[0] + a[1] b[1] + ... (left to right). Precondition: equal sizes, at least 1.
template< class V >
LUNORBIT_HD constexpr ElementOf< V > dot( const V& a, const V& b ) noexcept
{
    using Index = decltype( a.size() ); // std::size_t for std::array, Eigen::Index for Eigen
    ElementOf< V > s{ a[0] * b[0] };
    for ( Index i{ 1 }; i < a.size(); ++i )
    {
        s = s + a[i] * b[i];
    }
    return s;
}

// square( a[0] ) + square( a[1] ) + ... (left to right); bitwise equal to dot( a, a ).
template< class V >
LUNORBIT_HD constexpr ElementOf< V > squared_norm( const V& a ) noexcept
{
    using Index = decltype( a.size() );
    ElementOf< V > s{ lunorbit::math::square( a[0] ) };
    for ( Index i{ 1 }; i < a.size(); ++i )
    {
        s = s + lunorbit::math::square( a[i] );
    }
    return s;
}

template< class V >
LUNORBIT_HD ElementOf< V > norm( const V& a ) noexcept
{
    return lunorbit::math::sqrt( squared_norm( a ) );
}

// a x b for 3-vectors.
template< class V >
LUNORBIT_HD constexpr V cross( const V& a, const V& b ) noexcept
{
    V r{ a };
    r[0] = a[1] * b[2] - a[2] * b[1];
    r[1] = a[2] * b[0] - a[0] * b[2];
    r[2] = a[0] * b[1] - a[1] * b[0];
    return r;
}

} // namespace lunorbit::math

namespace lunorbit
{

using math::cross;
using math::dot;
using math::norm;
using math::squared_norm;

} // namespace lunorbit
