// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Propagator boundary (spec 0004 (8), test 10): an arc propagated once with local columns for its inputs (x0 with
// two model parameters, and the initial epoch), mapped to 20 global columns, against direct co-propagation of all
// 20 columns.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/propagator_boundary.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/math/jacobian.hpp"
#include "lunorbit/time_frames/duration.hpp"

#include "json_reader.hpp"
#include "slice_support.hpp"
#include "test_models.hpp"

namespace lunorbit_unity_id
{

namespace
{

using lunorbit::Mat;
using lunorbit::Vec;
using lunorbit::dynamics::Dop853Settings;
using lunorbit::dynamics::test::Json;
using lunorbit::dynamics::test::ParametrizedSlice;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using lunorbit::dynamics::test::vec6;
using lunorbit::time_frames::Duration;

constexpr int columns = 20;
using Global = lunorbit::math::Dual< double, lunorbit::math::Static< columns > >;
using Vec8 = Vec< double, 8 >;
constexpr Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };

// A dual with the given value and derivative row.
template< class D, class Row >
D with_columns( double value, const Row& row )
{
    D x{ value };
    x.d.resize( static_cast< std::size_t >( row.size() ) );
    for ( Eigen::Index c = 0; c < row.size(); ++c )
    {
        x.d[static_cast< std::size_t >( c )] = row[c];
    }
    return x;
}

double seconds_since( std::chrono::steady_clock::time_point start )
{
    return std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
}

} // namespace

TEST_CASE( "Propagator boundary equals direct co-propagation of all columns (spec 0004 test 10)", "[stm][boundary]" )
{
    const auto& data = slice_data();
    const ParametrizedSlice f{ .slice = data.dynamics( "J2ThirdBody" ) };
    std::mt19937_64 rng{ 2026 };
    std::uniform_real_distribution< double > uniform{ -1.0, 1.0 };

    for ( std::size_t k = 0; k < data.reference["scenarios"].size(); ++k )
    {
        const Json& sc = data.reference["scenarios"][k];
        Vec8 x0;
        x0 << vec6( sc["x0_km_kms"] ), 1.0, 1.0;
        const Tdb t0 = data.t0;
        const Tdb t_end = t0 + Duration::from_seconds( static_cast< std::int64_t >( sc["duration_s"].num() ) );

        // Global derivatives of the inputs x0 (8 rows) and t0 (1 row): a dense random block.
        Mat< double, 9, columns > u;
        for ( Eigen::Index i = 0; i < 9; ++i )
        {
            for ( Eigen::Index c = 0; c < columns; ++c )
            {
                u( i, c ) = uniform( rng );
            }
        }
        Vec< Global, 8 > x0_global;
        for ( Eigen::Index i = 0; i < 8; ++i )
        {
            x0_global[i] = with_columns< Global >( x0[i], u.row( i ) );
        }
        const auto t0_offset = with_columns< Global >( 0.0, u.row( 8 ) );

        // Direct: all 20 columns through the integrator (the stage offsets carry the epoch columns).
        auto start = std::chrono::steady_clock::now();
        const auto direct = lunorbit::dynamics::propagate( f, settings, t0, x0_global, t_end, t0_offset );
        const double t_direct = seconds_since( start );
        REQUIRE( direct );

        // Boundary: 9 local columns, mapped to the global ones at the outputs.
        start = std::chrono::steady_clock::now();
        const auto arc = lunorbit::dynamics::propagate_boundary( f, settings, t0, t0_offset, x0_global, t_end );
        const double t_boundary = seconds_since( start );
        REQUIRE( arc );
        CHECK( arc->local.end.accepted == direct->end.accepted ); // same steps (rule 1)

        double worst = 0.0;
        double worst_terms = 0.0;
        double cancellation = 0.0;
        bool values_equal = true;
        const Json& offsets = sc["offsets_s"];
        for ( std::size_t i = 0; i < offsets.size(); ++i )
        {
            const Tdb t = t0 + Duration::from_seconds( static_cast< std::int64_t >( offsets[i].num() ) );
            const auto moving = direct->state( t );
            REQUIRE( moving );
            const auto expected = lunorbit::dynamics::at_exact_epoch( f, t, t0_offset, *moving );
            const auto actual = arc->state( f, t );
            REQUIRE( expected );
            REQUIRE( actual );
            const auto j_expected = lunorbit::math::jacobian( *expected );
            const auto j_actual = lunorbit::math::jacobian( *actual );
            worst =
                std::max( worst, ( j_actual - j_expected ).cwiseAbs().maxCoeff() / j_expected.cwiseAbs().maxCoeff() );
            // Scale of the terms of the product [ Phi | chi ] U: rounding is relative to it.
            const auto local = arc->local.state( t );
            REQUIRE( local );
            const auto local_fixed = lunorbit::dynamics::at_exact_epoch( f, t, arc->local.end.delta0, *local );
            REQUIRE( local_fixed );
            const Mat< double, 8, 9 > phi_chi = lunorbit::math::jacobian( *local_fixed );
            const double terms = ( phi_chi.cwiseAbs() * u.cwiseAbs() ).maxCoeff();
            worst_terms = std::max( worst_terms, ( j_actual - j_expected ).cwiseAbs().maxCoeff() / terms );
            cancellation = std::max( cancellation, terms / j_expected.cwiseAbs().maxCoeff() );
            values_equal = values_equal && lunorbit::math::values( *actual ) == lunorbit::math::values( *expected );
        }
        INFO(
            sc["name"].str() << ": max relative difference " << worst << ", relative to the terms " << worst_terms
                             << ", cancellation " << cancellation << "; direct (20 columns) " << t_direct * 1e3
                             << " ms, boundary (9 columns) " << t_boundary * 1e3 << " ms" );
        // Both are the derivative of the same discrete map; they differ by rounding only, which the dynamics amplify
        // like any perturbation. On GTO and the lunar HEO, perigee passages amplify it to 1e-12 .. 1e-10 (the HEO's
        // differences stay at 1e-15 until its close passage on day 6.5).
        const std::string name = sc["name"].str();
        CHECK( worst <= ( name == "leo" || name == "geo" ? 1e-12 : 1e-10 ) );
        CHECK( values_equal );
    }
}

TEST_CASE( "Propagator boundary: global columns in any storage", "[stm][boundary]" )
{
    using Dyn = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
    const auto& data = slice_data();
    const ParametrizedSlice f{ .slice = data.dynamics( "J2ThirdBody" ) };
    Vec8 x0;
    x0 << vec6( data.reference["scenarios"][0]["x0_km_kms"] ), 1.0, 1.0;
    const Tdb t0 = data.t0;
    const Tdb t1 = t0 + Duration::from_hours( 6 );

    // 3 global columns: x0[0], the J2 scale and t0, in Static and in Dynamic storage.
    Mat< double, 9, 3 > u = Mat< double, 9, 3 >::Zero();
    u( 0, 0 ) = 1.0;
    u( 7, 1 ) = 1.0;
    u( 8, 2 ) = 1.0;
    using S3 = lunorbit::math::Dual< double, lunorbit::math::Static< 3 > >;
    Vec< S3, 8 > xs;
    Vec< Dyn, 8 > xd;
    for ( Eigen::Index i = 0; i < 8; ++i )
    {
        xs[i] = with_columns< S3 >( x0[i], u.row( i ) );
        xd[i] = with_columns< Dyn >( x0[i], u.row( i ) );
    }
    const auto a =
        lunorbit::dynamics::propagate_boundary( f, settings, t0, with_columns< S3 >( 0.0, u.row( 8 ) ), xs, t1 );
    const auto b =
        lunorbit::dynamics::propagate_boundary( f, settings, t0, with_columns< Dyn >( 0.0, u.row( 8 ) ), xd, t1 );
    REQUIRE( a );
    REQUIRE( b );
    const auto ya = a->state( f, t1 );
    const auto yb = b->state( f, t1 );
    REQUIRE( ya );
    REQUIRE( yb );
    const auto ja = lunorbit::math::jacobian( *ya );
    const auto jb = lunorbit::math::jacobian( *yb );
    REQUIRE( jb.cols() == 3 );
    CHECK( ( ja - jb ).cwiseAbs().maxCoeff() <= 1e-14 * ja.cwiseAbs().maxCoeff() );
    // Column 1 is d x / d (J2 scale): the Psi column of (8).
    CHECK( ja.col( 1 ).head< 6 >() == lunorbit::math::jacobian( *a->local.state( t1 ) ).col( 7 ).head< 6 >() );
}

TEST_CASE( "Propagator boundary without epoch partials: double stage offsets", "[stm][boundary]" )
{
    const auto& data = slice_data();
    const ParametrizedSlice f{ .slice = data.dynamics( "J2ThirdBody" ) };
    std::mt19937_64 rng{ 7 };
    std::uniform_real_distribution< double > uniform{ -1.0, 1.0 };
    const Json& sc = data.reference["scenarios"][0];
    Vec8 x0;
    x0 << vec6( sc["x0_km_kms"] ), 1.0, 1.0;
    const Tdb t0 = data.t0;
    const Tdb t_end = t0 + Duration::from_seconds( static_cast< std::int64_t >( sc["duration_s"].num() ) );
    Vec< Global, 8 > x0_global;
    for ( Eigen::Index i = 0; i < 8; ++i )
    {
        Vec< double, columns > row;
        for ( Eigen::Index c = 0; c < columns; ++c )
        {
            row[c] = uniform( rng );
        }
        x0_global[i] = with_columns< Global >( x0[i], row );
    }
    auto start = std::chrono::steady_clock::now();
    const auto direct = lunorbit::dynamics::propagate( f, settings, t0, x0_global, t_end );
    const double t_direct = seconds_since( start );
    start = std::chrono::steady_clock::now();
    const auto arc = lunorbit::dynamics::propagate_boundary( f, settings, t0, x0_global, t_end );
    const double t_boundary = seconds_since( start );
    REQUIRE( direct );
    REQUIRE( arc );
    const auto actual = arc->state( f, t_end );
    REQUIRE( actual );
    const auto j_expected = lunorbit::math::jacobian( direct->end.x );
    const auto j_actual = lunorbit::math::jacobian( *actual );
    const double worst = ( j_actual - j_expected ).cwiseAbs().maxCoeff() / j_expected.cwiseAbs().maxCoeff();
    INFO(
        "leo: max relative difference " << worst << "; direct (20 columns) " << t_direct * 1e3
                                        << " ms, boundary (8 columns, double offsets) " << t_boundary * 1e3 << " ms" );
    CHECK( worst <= 1e-12 );
    CHECK( lunorbit::math::values( *actual ) == lunorbit::math::values( direct->end.x ) );
}

} // namespace lunorbit_unity_id
