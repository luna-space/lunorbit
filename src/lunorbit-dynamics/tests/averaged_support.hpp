// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The costates' law against a reference file's rows (spec 0028 test 3): what test_averaged.cpp reads from
// oracle/independent/data/averaged_reference.json (mpmath: oracle/independent/gen_averaged_reference.py) and its
// check of the law's rates at a point and of their average, declared here for the tests that make it on another
// file of the same form.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"

#include "json_reader.hpp"

namespace lunorbit::dynamics::test
{

// A reference file's data and what each case needs.
struct LawReference
{
    Json data;
    double mu{ 0.0 };
    double thrust{ 0.0 };
    double exhaust{ 0.0 };
    double radius{ 0.0 };

    explicit LawReference( const char* path )
        : data{ load_json( path ) }
        , mu{ data["mu"].num() }
        , thrust{ data["thrust"].num() }
        , exhaust{ data["exhaust"].num() }
        , radius{ data["radius"].num() }
    {
    }

    [[nodiscard]] static std::vector< double > vector_of( const Json& j, std::size_t n )
    {
        std::vector< double > out;
        out.reserve( n );
        for ( std::size_t i = 0; i < n; ++i )
        {
            out.push_back( j[i].num() );
        }
        return out;
    }

    [[nodiscard]] static std::pair< AveragedState< double >, Costates< double > > state_and_law( const Json& item )
    {
        const auto equi = vector_of( item["equi"], 5 );
        const auto adjoint = vector_of( item["adjoint"], 5 );
        AveragedState< double > x;
        x << equi[0], equi[1], equi[2], equi[3], equi[4], item["mass"].num();
        Costates< double > lambda;
        lambda << adjoint[0], adjoint[1], adjoint[2], adjoint[3], adjoint[4];
        return { x, lambda };
    }

    // The error in units of the rates' own scale: ( T / m ) sqrt( p / mu ) for f, g, h, k, twice p times it for p,
    // and the mass's rate; `theirs` in the file's order (p, f, g, h, k, L, m).
    [[nodiscard]] double error(
        const AveragedState< double >& x, const AveragedState< double >& ours,
        const std::vector< double >& theirs ) const
    {
        const double scale = thrust / x[5] * std::sqrt( x[0] / mu );
        double e = std::fabs( ours[0] - theirs[0] ) / ( 2.0 * x[0] * scale );
        for ( int j = 1; j < 5; ++j )
        {
            e = std::max( e, std::fabs( ours[j] - theirs[static_cast< std::size_t >( j )] ) / scale );
        }
        return std::max( e, std::fabs( ours[5] - theirs[6] ) / ( thrust / exhaust ) );
    }

    [[nodiscard]] AveragedModel model( double j2, int samples ) const
    {
        return { .mu = mu, .j2 = j2, .radius = radius, .thrust = thrust, .exhaust = exhaust, .samples = samples };
    }

    // The law's instantaneous rates at one point against the file's (the six elements with L, and the mass).
    [[nodiscard]] double instant_error( const Json& item ) const
    {
        const auto equi = vector_of( item["equi"], 6 );
        const auto reference = vector_of( item["rates"], 7 );
        const auto [x, lambda] = state_and_law( item );
        const Equinoctial< double > el{
            .p = equi[0], .f = equi[1], .g = equi[2], .h = equi[3], .k = equi[4], .L = equi[5]
        };
        const auto gauss = gauss_equations( el, mu );
        const auto law = steering( gauss, lambda, el.p );
        const double acceleration = thrust / x[5];
        const double scale = acceleration * std::sqrt( equi[0] / mu );
        double worst = std::fabs( -thrust / exhaust - reference[6] ) / ( thrust / exhaust );
        for ( std::size_t j = 0; j < 5; ++j )
        {
            const double unit = j == 0 ? 2.0 * equi[0] * scale : scale;
            worst =
                std::max( worst, std::fabs( acceleration * gauss.b[j].dot( law.direction ) - reference[j] ) / unit );
        }
        const double l_rate = gauss.l_rate + acceleration * gauss.b[5].dot( law.direction );
        return std::max( worst, std::fabs( l_rate - reference[5] ) / gauss.l_rate );
    }
};

// The law's rates at the file's `instant` points and the average at 1024 points against the file's
// `time_averages`, each within its limit in units of the rates' own scale.
void check_law_rates( const LawReference& reference, double instant_limit, double average_limit );

} // namespace lunorbit::dynamics::test
