// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Named variables (tier H; the user interface's analysis, option B; ADR-0006 item 3): names for
// derivative columns, for derivatives that flow through longer code, such as a propagation.
//
//   lunorbit::ad::Variables vars;                                // Dynamic storage: any number of columns
//   const auto x0 = vars.add( "x0", x0_value );              // Vec< Dual, 6 >: columns 0 .. 5
//   const auto mu = vars.add( "mu", 398600.4415 );           // column 6
//   ...                                                      // compute x1 from x0 and mu
//   const Mat6d phi = vars.at( x1, "x0" ).value();           // d x1 / d x0
//   const Vec6d dmu = vars.at( x1, "mu" ).value();           // d x1 / d mu
//   const Eigen::MatrixXd both = vars.at( x1, { "x0", "mu" } ).value(); // side by side
//   const auto a = vars.add( "a", std::vector< double >( 16, 0.0 ) );  // a vector of any length: 16 columns
//
// Names are looked up only when adding and extracting, never inside the computation; the numbers do not know
// the names. A result that does not depend on a variable has zero columns for it.
#include <algorithm>
#include <cstddef>
#include <expected>
#include <format>
#include <initializer_list>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/derivative_storage.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/dynamic.hpp"

namespace lunorbit::ad
{

template< math::DerivativePolicy G = math::Dynamic >
class Variables
{
public:
    using Scalar = math::Dual< double, G >;

    // A scalar variable: one column. The result may be ignored for a variable that is used by name (a model
    // parameter, parameter_values in lunorbit/dynamics/host/model_boundary.hpp).
    Scalar add( std::string name, double value )
    {
        const std::size_t first = append( std::move( name ), std::span< const double >{ &value, 1 } );
        return variable( value, first );
    }

    // A vector variable: M consecutive columns.
    template< int M >
        requires( M > 0 )
    Vec< Scalar, M > add( std::string name, const Vec< double, M >& value )
    {
        const std::size_t first =
            append( std::move( name ), std::span< const double >{ value.data(), static_cast< std::size_t >( M ) } );
        Vec< Scalar, M > out;
        for ( int i = 0; i < M; ++i )
        {
            out[i] = variable( value[i], first + static_cast< std::size_t >( i ) );
        }
        return out;
    }

    // A vector variable of any length: one column per value. The result may be ignored for a
    // variable that is used by name (a parameter with a value per segment, segment_parameter_values in
    // lunorbit/dynamics/host/segments.hpp).
    std::vector< Scalar > add( std::string name, std::span< const double > values )
    {
        const std::size_t first = append( std::move( name ), values );
        std::vector< Scalar > out;
        out.reserve( values.size() );
        for ( std::size_t i = 0; i < values.size(); ++i )
        {
            out.push_back( variable( values[i], first + i ) );
        }
        return out;
    }

    // The number of columns so far.
    [[nodiscard]] std::size_t columns() const noexcept { return columns_; }

    // The scalar variable `name` again, as add() returned it (a model parameter matched by name).
    [[nodiscard]] std::expected< Scalar, Error > scalar( std::string_view name ) const
    {
        const auto e = entry( name );
        if ( !e )
        {
            return std::unexpected{ e.error() };
        }
        if ( ( *e )->values.size() != 1 )
        {
            return std::unexpected{ error(
                std::format( "variable '{}' has {} columns, not 1", name, ( *e )->values.size() ) ) };
        }
        return variable( ( *e )->values[0], ( *e )->first );
    }

    // The variable `name` again, one value per column, as add() returned it.
    [[nodiscard]] std::expected< std::vector< Scalar >, Error > elements( std::string_view name ) const
    {
        const auto e = entry( name );
        if ( !e )
        {
            return std::unexpected{ e.error() };
        }
        std::vector< Scalar > out;
        out.reserve( ( *e )->values.size() );
        for ( std::size_t i = 0; i < ( *e )->values.size(); ++i )
        {
            out.push_back( variable( ( *e )->values[i], ( *e )->first + i ) );
        }
        return out;
    }

    [[nodiscard]] bool contains( std::string_view name ) const noexcept
    {
        return std::ranges::any_of( entries_, [&]( const Entry& e ) { return e.name == name; } );
    }

    // d y / d name: one row, as many columns as the variable.
    [[nodiscard]] std::expected< Eigen::RowVectorXd, Error > at( const Scalar& y, std::string_view name ) const
    {
        Vec< Scalar, 1 > v;
        v[0] = y;
        auto m = at( v, { name } );
        if ( !m )
        {
            return std::unexpected{ m.error() };
        }
        return Eigen::RowVectorXd{ m->row( 0 ) };
    }

    // d y / d name: rows of y, columns of the variable.
    template< int M >
    [[nodiscard]] std::expected< Eigen::MatrixXd, Error > at( const Vec< Scalar, M >& y, std::string_view name ) const
    {
        return at( y, { name } );
    }

    // The blocks of several variables side by side, in the order given.
    template< int M >
    [[nodiscard]] std::expected< Eigen::MatrixXd, Error > at(
        const Vec< Scalar, M >& y, std::initializer_list< std::string_view > names ) const
    {
        if ( overflow_ )
        {
            return std::unexpected{ error( std::format( "{} columns added, more than the storage holds", columns_ ) ) };
        }
        std::vector< const Entry* > blocks;
        std::size_t width = 0;
        for ( const std::string_view name : names )
        {
            const auto e = entry( name );
            if ( !e )
            {
                return std::unexpected{ e.error() };
            }
            blocks.push_back( *e );
            width += ( *e )->values.size();
        }
        Eigen::MatrixXd out( M, static_cast< Eigen::Index >( width ) );
        Eigen::Index column = 0;
        for ( const Entry* b : blocks )
        {
            for ( std::size_t k = 0; k < b->values.size(); ++k, ++column )
            {
                const std::size_t c = b->first + k;
                for ( int i = 0; i < M; ++i )
                {
                    out( i, column ) = c < y[i].columns() ? y[i].d[c] : 0.0;
                }
            }
        }
        return out;
    }

private:
    // NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
    struct Entry
    {
        std::string name{};
        std::size_t first{ 0 };
        std::vector< double > values{}; // one per column (scalar(), elements())
    };
    // NOLINTEND(readability-redundant-member-init)

    [[nodiscard]] static Error error( std::string message )
    {
        return Error{ .component = "math.variables", .message = std::move( message ) };
    }

    std::size_t append( std::string&& name, std::span< const double > values )
    {
        const std::size_t first = columns_;
        columns_ += values.size();
        if constexpr ( G::is_static || requires { G::capacity; } )
        {
            overflow_ = overflow_ || columns_ > G::capacity;
        }
        entries_.push_back(
            Entry{ .name = std::move( name ), .first = first, .values = { values.begin(), values.end() } } );
        return first;
    }

    [[nodiscard]] Scalar variable( double value, std::size_t column ) const
    {
        if constexpr ( G::is_static )
        {
            return column < G::capacity ? Scalar::variable( value, column ) : Scalar{ value };
        }
        else if constexpr ( requires { G::capacity; } )
        {
            return column < G::capacity ? Scalar::variable( value, column, column + 1 ) : Scalar{ value };
        }
        else
        {
            return Scalar::variable( value, column, column + 1 );
        }
    }

    [[nodiscard]] std::expected< const Entry*, Error > entry( std::string_view name ) const
    {
        const Entry* found = nullptr;
        for ( const Entry& e : entries_ )
        {
            if ( e.name != name )
            {
                continue;
            }
            if ( found != nullptr )
            {
                return std::unexpected{ error( std::format( "variable '{}' was added more than once", name ) ) };
            }
            found = &e;
        }
        if ( found == nullptr )
        {
            return std::unexpected{ error( std::format( "unknown variable '{}'", name ) ) };
        }
        return found;
    }

    std::vector< Entry > entries_;
    std::size_t columns_ = 0;
    bool overflow_ = false;
};

} // namespace lunorbit::ad
