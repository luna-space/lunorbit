// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// std::format support for lunorbit-math types (tier H): dual numbers (lunad's formatter, lunad/format.hpp, ADR-0031)
// and Eigen vectors and matrices.
//
//   std::println( "{:.6f}", x );   // Vec6d:        [7000.000000, 0.000000, ...]
//   std::println( "{:.3f}", m );   // Mat3d:        [[1.000, 0.000, 0.000], [0.000, ...], ...]
//   std::println( "{:.3f}", y );   // Dual:         0.914 [1.542]   (value, then the derivative columns)
//   std::println( "{}", x.head< 3 >() );            // any Eigen expression, also of duals
//
// The format spec applies to every element (value and derivative parts alike); any spec of the element type
// works ({:>12.3e}, ...).
#include <cstddef>
#include <format>

#include <Eigen/Core>

#include "lunorbit/math/dual.hpp"

#include "lunad/format.hpp"

namespace lunorbit::math::detail
{

// Any Eigen dense object: matrices, vectors, blocks and expressions (some, such as VectorBlock, derive from the
// DenseBase of another class).
template< class U >
void as_dense( const Eigen::DenseBase< U >& );

template< class D >
concept EigenDense = requires( const D& d ) { as_dense( d ); };

} // namespace lunorbit::math::detail

// Eigen vectors, matrices and expressions: vectors as [a, b, c], matrices row by row as [[a, b], [c, d]].
template< lunorbit::math::detail::EigenDense D >
// NOLINTNEXTLINE(bugprone-std-namespace-modification): allowed for program-defined types ([format.formatter.spec])
struct std::formatter< D, char >
{
    using Scalar = D::Scalar;
    std::formatter< Scalar, char > element;

    constexpr auto parse( std::format_parse_context& ctx ) { return element.parse( ctx ); }

    auto format( const D& m, std::format_context& ctx ) const
    {
        const auto row = [&]( auto out, Eigen::Index i, Eigen::Index count, bool along_row )
        {
            out = std::format_to( out, "[" );
            for ( Eigen::Index j = 0; j < count; ++j )
            {
                if ( j > 0 )
                {
                    out = std::format_to( out, ", " );
                }
                ctx.advance_to( out );
                out = element.format( along_row ? Scalar{ m( i, j ) } : Scalar{ m( j, i ) }, ctx );
            }
            return std::format_to( out, "]" );
        };
        if ( m.cols() == 1 )
        {
            return row( ctx.out(), 0, m.rows(), false ); // column vector
        }
        if ( m.rows() == 1 )
        {
            return row( ctx.out(), 0, m.cols(), true ); // row vector
        }
        auto out = std::format_to( ctx.out(), "[" );
        for ( Eigen::Index i = 0; i < m.rows(); ++i )
        {
            if ( i > 0 )
            {
                out = std::format_to( out, ", " );
            }
            out = row( out, i, m.cols(), true );
        }
        return std::format_to( out, "]" );
    }
};
