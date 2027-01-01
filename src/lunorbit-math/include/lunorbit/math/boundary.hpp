// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Default derivative boundary (ADR-0006, item 1; spec 0004, eq. (7)).
// Tier K (ADR-0025): header-only, no allocation with Static/Bounded inputs, device-callable.
//
// through_boundary( f, u ) evaluates y = f( u ) for inputs u carrying any number of derivative columns
// (Static, Bounded or Dynamic storage) by
//   1. evaluating f with local duals Dual< T, Static< K > > seeded with the identity on the K inputs,
//      which gives the local derivative L = dy/du (M x K);
//   2. composing: y.d = L u.d (spec 0004, eq. (7)), each column summed over the inputs in index order.
// The cost of step 1 does not depend on the number of columns the inputs carry.

#include <array>
#include <cstddef>
#include <type_traits>
#include <utility>

#include "lunorbit/config.hpp"
#include "lunorbit/math/derivative_storage.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/real.hpp"

namespace lunorbit::math
{

// f: callable with std::array< Dual< T, Static< K > >, K > returning std::array< Dual< T, Static< K > >, M >,
// generic over the scalar type (model code). Returns std::array< Dual< T, G >, M >.
template< std::size_t K, class F, HasRealTraits T, DerivativePolicy G >
    requires( K >= 1 )
LUNORBIT_HD auto through_boundary( F&& f, const std::array< Dual< T, G >, K >& u )
{
    using Local = Dual< T, Static< K > >;
    std::array< Local, K > local{};
    for ( std::size_t i{ 0 }; i < K; ++i )
    {
        local[i] = Local::variable( u[i].v, i );
    }
    const auto y_local = std::forward< F >( f )( local );
    constexpr std::size_t m{ std::tuple_size_v< std::remove_cvref_t< decltype( y_local ) > > };

    std::size_t n{ 0 };
    for ( std::size_t i{ 0 }; i < K; ++i )
    {
        n = u[i].columns() < n ? n : u[i].columns();
    }

    std::array< Dual< T, G >, m > y{};
    for ( std::size_t j{ 0 }; j < m; ++j )
    {
        y[j].v = y_local[j].v;
        y[j].d.resize( n );
        for ( std::size_t c{ 0 }; c < n; ++c )
        {
            T s{ y_local[j].d[0] * u[0].d.get( c ) };
            for ( std::size_t i{ 1 }; i < K; ++i )
            {
                s = s + y_local[j].d[i] * u[i].d.get( c );
            }
            y[j].d[c] = s;
        }
    }
    return y;
}

} // namespace lunorbit::math
