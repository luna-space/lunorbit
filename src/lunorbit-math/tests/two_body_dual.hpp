// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Test model shared by the host and CUDA tests: two-body acceleration (spec 0001, eq. (1), central
// term) with its Jacobian by Dual< double, Static< 3 > >. Tier K.
#include <array>
#include <cstddef>

#include "lunorbit/config.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/real.hpp"

namespace lunorbit::math::test
{

template< Real T >
LUNORBIT_HD std::array< T, 3 > two_body( const std::array< T, 3 >& r, double mu ) noexcept
{
    const T rn2{ square( r[0] ) + square( r[1] ) + square( r[2] ) };
    const T k{ -mu / ( rn2 * sqrt( rn2 ) ) };
    return { k * r[0], k * r[1], k * r[2] };
}

// r0 = position[0..2]; writes accel[0..2] and the row-major 3x3 Jacobian da/dr.
LUNORBIT_HD inline void two_body_jacobian( const double* r0, double mu, double* accel, double* jacobian ) noexcept
{
    using D3 = Dual< double, lunorbit::math::Static< 3 > >;
    std::array< D3, 3 > r{};
    for ( std::size_t i{ 0 }; i < 3; ++i )
    {
        r[i] = D3::variable( r0[i], i );
    }
    const auto a = two_body( r, mu );
    for ( std::size_t i{ 0 }; i < 3; ++i )
    {
        accel[i] = a[i].v;
        for ( std::size_t j{ 0 }; j < 3; ++j )
        {
            jacobian[3 * i + j] = a[i].d[j];
        }
    }
}

} // namespace lunorbit::math::test
