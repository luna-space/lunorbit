// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Named variables (lunorbit::ad::Variables; spec 0007 test 15, the generic part): blocks against the one-call
// Jacobian, order, zero blocks, storage policies and errors.
#include <cmath>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/math/derivative_storage.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/ad.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/math/vector_ops.hpp"

namespace lunorbit_unity_id
{

namespace
{

// Two-body acceleration, generic over the scalar type.
template< class R, class M >
lunorbit::Vec3< R > accel( const lunorbit::Vec3< R >& r, const M& mu )
{
    const R r2 = lunorbit::squared_norm( r );
    return ( -mu / ( r2 * lunorbit::sqrt( r2 ) ) ) * r;
}

constexpr double mu0 = 398600.4415;

} // namespace

TEST_CASE( "Variables: blocks equal the one-call Jacobian", "[variables]" )
{
    const lunorbit::Vec3d r0{ 7000.0, -1200.0, 300.0 };
    lunorbit::ad::Variables vars;
    const auto r = vars.add( "r", r0 );
    const auto mu = vars.add( "mu", mu0 );
    CHECK( vars.columns() == 4 );
    const auto a = accel( r, mu );

    const auto [value, da_dr, da_dmu] =
        lunorbit::ad::jacobian( []( const auto& x, const auto& m ) { return accel( x, m ); }, r0, mu0 );
    CHECK( vars.at( a, "r" ).value() == da_dr );
    CHECK( vars.at( a, "mu" ).value() == da_dmu );
    const Eigen::MatrixXd both = vars.at( a, { "mu", "r" } ).value(); // in the order asked
    CHECK( both.col( 0 ) == da_dmu );
    CHECK( both.rightCols( 3 ) == da_dr );

    // A scalar result: one row.
    const auto e = lunorbit::squared_norm( a );
    CHECK( vars.at( e, "mu" ).value().size() == 1 );

    // A variable the result does not depend on: zero columns, also when added later.
    const auto unused = vars.add( "unused", 2.0 );
    CHECK( vars.at( a, "unused" ).value().isZero() );
    CHECK( vars.at( unused * 3.0, "unused" ).value()( 0 ) == 3.0 );
    CHECK( vars.scalar( "mu" ).value().v == mu0 );
}

TEST_CASE( "Variables: errors and storage policies", "[variables]" )
{
    const lunorbit::Vec3d r0{ 7000.0, -1200.0, 300.0 };
    lunorbit::ad::Variables vars;
    const auto r = vars.add( "r", r0 );
    vars.add( "r", 1.0 );
    CHECK( vars.at( r, "r" ).error().message == "variable 'r' was added more than once" );
    CHECK( vars.at( r, "s" ).error().message == "unknown variable 's'" );
    CHECK( vars.scalar( "s" ).error().message == "unknown variable 's'" );

    lunorbit::ad::Variables w;
    w.add( "v", r0 );
    CHECK( w.scalar( "v" ).error().message == "variable 'v' has 3 columns, not 1" );

    // Static and Bounded storage: the same blocks; more columns than the storage holds is an error.
    lunorbit::ad::Variables< lunorbit::math::Static< 4 > > s;
    const auto rs = s.add( "r", r0 );
    const auto ms = s.add( "mu", mu0 );
    lunorbit::ad::Variables< lunorbit::math::Bounded< 8 > > b;
    const auto rb = b.add( "r", r0 );
    const auto mb = b.add( "mu", mu0 );
    CHECK( s.at( accel( rs, ms ), { "r", "mu" } ).value() == b.at( accel( rb, mb ), { "r", "mu" } ).value() );
    s.add( "extra", 1.0 );
    CHECK( s.at( accel( rs, ms ), "r" ).error().message == "5 columns added, more than the storage holds" );
}

} // namespace lunorbit_unity_id
