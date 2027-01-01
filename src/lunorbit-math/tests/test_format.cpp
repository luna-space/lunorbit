// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// std::format support (lunorbit/math/host/format.hpp, lunorbit/host/error.hpp).
#include <format>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/format.hpp"

namespace lunorbit_unity_id
{

namespace
{

using D2 = lunorbit::math::Dual< double, lunorbit::math::Static< 2 > >;

} // namespace

TEST_CASE( "std::format: dual numbers", "[format]" )
{
    const D2 x = D2::variable( 1.5, 0 );
    CHECK( std::format( "{}", x ) == "1.5 [1, 0]" );
    CHECK( std::format( "{:.2f}", x ) == "1.50 [1.00, 0.00]" );
    CHECK( std::format( "{:>6.1f}", x ) == "   1.5 [   1.0,    0.0]" );

    using Inner = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    using Outer = lunorbit::math::Dual< Inner, lunorbit::math::Static< 1 > >;
    const Outer y = Outer::variable( Inner::variable( 0.5, 0 ), 0 );
    CHECK( std::format( "{}", y ) == "0.5 [1] [1 [0]]" );

    using DB = lunorbit::math::Dual< double, lunorbit::math::Bounded< 4 > >;
    CHECK( std::format( "{}", DB::variable( 2.0, 1, 3 ) ) == "2 [0, 1, 0]" );
    CHECK( std::format( "{}", DB{ 2.0 } ) == "2 []" );
}

TEST_CASE( "std::format: Eigen vectors, matrices and expressions", "[format]" )
{
    const lunorbit::Vec3d v{ 1.0, 2.5, -3.0 };
    CHECK( std::format( "{}", v ) == "[1, 2.5, -3]" );
    CHECK( std::format( "{:.1f}", v ) == "[1.0, 2.5, -3.0]" );
    CHECK( std::format( "{:>5.1f}", v.head< 2 >() ) == "[  1.0,   2.5]" );
    CHECK( std::format( "{}", Eigen::RowVector2d{ 1.0, 2.0 } ) == "[1, 2]" );

    lunorbit::Mat< double, 2, 3 > m;
    m << 1.0, 2.0, 3.0, 4.0, 5.0, 6.0;
    CHECK( std::format( "{}", m ) == "[[1, 2, 3], [4, 5, 6]]" );
    CHECK( std::format( "{}", m.transpose() ) == "[[1, 4], [2, 5], [3, 6]]" );

    lunorbit::Vec< D2, 2 > xd;
    xd[0] = D2::variable( 1.5, 0 );
    xd[1] = D2::variable( 2.0, 1 );
    CHECK( std::format( "{}", xd ) == "[1.5 [1, 0], 2 [0, 1]]" );
}

TEST_CASE( "std::format: host errors", "[format]" )
{
    const lunorbit::Error e{ .component = "time_frames.spk", .message = "no segment covers the epoch" };
    CHECK( std::format( "{}", e ) == "time_frames.spk: no segment covers the epoch" );
    CHECK( std::format( "{:>8}", lunorbit::Error{ .component = "a", .message = "b" } ) == "    a: b" );
}

} // namespace lunorbit_unity_id
