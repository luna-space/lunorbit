// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Slice dynamics (spec 0001): Jacobian by AD against complex step and finite differences (test 3), and
// identical value parts for every scalar type (test 4).
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/spk.hpp"

#include "complex_step.hpp"
#include "slice_support.hpp"

namespace lunorbit_unity_id
{

namespace
{

using lunorbit::Mat3d;
using lunorbit::Vec;
using lunorbit::Vec3;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using lunorbit::dynamics::max_third_bodies;
using lunorbit::dynamics::SliceDynamics;
using lunorbit::dynamics::test::CStep;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using D3 = lunorbit::math::Dual< double, lunorbit::math::Static< 3 > >;
using D7 = lunorbit::math::Dual< double, lunorbit::math::Static< 7 > >;
using namespace lunorbit::time_frames::literals;

// Moon and Sun positions w.r.t. Earth at t (double).
std::array< Vec3d, max_third_bodies > bodies_at( const SliceDynamics& dyn, const Tdb& t )
{
    std::array< Vec3d, max_third_bodies > s{};
    for ( std::size_t b = 0; b < dyn.body_count; ++b )
    {
        const auto sb =
            lunorbit::time_frames::spk_state( dyn.images, dyn.segments, dyn.bodies[b].naif_id, dyn.center, t, 0.0 );
        REQUIRE( sb );
        s[b] = Vec3d{ ( *sb )[0], ( *sb )[1], ( *sb )[2] };
    }
    return s;
}

template< class T >
std::array< Vec3< T >, max_third_bodies > cast_bodies( const std::array< Vec3d, max_third_bodies >& s )
{
    std::array< Vec3< T >, max_third_bodies > r{};
    for ( std::size_t b = 0; b < max_third_bodies; ++b )
    {
        for ( Eigen::Index i = 0; i < 3; ++i )
        {
            r[b][i] = T{ s[b][i] };
        }
    }
    return r;
}

// Positions of the four reference scenarios' initial states and two further points (km).
std::array< Vec3d, 6 > test_positions()
{
    const auto& sc = slice_data().reference["scenarios"];
    std::array< Vec3d, 6 > r{};
    for ( std::size_t k = 0; k < 4; ++k )
    {
        for ( std::size_t i = 0; i < 3; ++i )
        {
            r[k][static_cast< Eigen::Index >( i )] = sc[k]["x0_km_kms"][i].num();
        }
    }
    r[4] = Vec3d{ 1000.0, -2000.0, 6800.0 };      // high latitude, J2 terms large
    r[5] = Vec3d{ -150000.0, 220000.0, 90000.0 }; // towards the Moon's distance
    return r;
}

double max_abs( const Mat3d& m )
{
    return m.cwiseAbs().maxCoeff();
}

} // namespace

TEST_CASE( "Slice acceleration Jacobian: AD equals complex step and finite differences (spec 0001 test 3)", "[slice]" )
{
    const SliceDynamics dyn = slice_data().dynamics( "J2ThirdBody" );
    const Tdb t = slice_data().t0 + 3600_s;
    const auto s = bodies_at( dyn, t );

    for ( const Vec3d& r0 : test_positions() )
    {
        // AD
        Vec3< D3 > r_ad;
        for ( Eigen::Index i = 0; i < 3; ++i )
        {
            r_ad[i] = D3::variable( r0[i], static_cast< std::size_t >( i ) );
        }
        const Vec3< D3 > a_ad = dyn.acceleration( r_ad, cast_bodies< D3 >( s ) );
        Mat3d j_ad;
        for ( Eigen::Index i = 0; i < 3; ++i )
        {
            for ( Eigen::Index j = 0; j < 3; ++j )
            {
                j_ad( i, j ) = a_ad[i].d[static_cast< std::size_t >( j )];
            }
        }

        // Complex step and central differences
        constexpr double h_cs = 1e-200;
        const double h_fd = 1e-3 * r0.norm() / 7000.0;
        Mat3d j_cs;
        Mat3d j_fd;
        for ( Eigen::Index j = 0; j < 3; ++j )
        {
            Vec3< CStep > rc;
            for ( Eigen::Index i = 0; i < 3; ++i )
            {
                rc[i] = CStep{ r0[i] };
            }
            rc[j] = CStep{ std::complex< double >{ r0[j], h_cs } };
            const Vec3< CStep > ac = dyn.acceleration( rc, cast_bodies< CStep >( s ) );

            Vec3d rp = r0;
            Vec3d rm = r0;
            rp[j] += h_fd;
            rm[j] -= h_fd;
            const Vec3d ap = dyn.acceleration( rp, s );
            const Vec3d am = dyn.acceleration( rm, s );
            for ( Eigen::Index i = 0; i < 3; ++i )
            {
                j_cs( i, j ) = ac[i].z.imag() / h_cs;
                j_fd( i, j ) = ( ap[i] - am[i] ) / ( 2.0 * h_fd );
            }
        }
        const double scale = max_abs( j_cs );
        CHECK( max_abs( j_ad - j_cs ) <= 1e-13 * scale );
        CHECK( max_abs( j_ad - j_fd ) <= 1e-7 * scale );
    }
}

TEST_CASE( "Slice right-hand side: value parts bitwise equal for double and Dual (spec 0001 test 4)", "[slice]" )
{
    const SliceDynamics dyn = slice_data().dynamics( "J2ThirdBody" );
    const auto& sc = slice_data().reference["scenarios"];
    for ( std::size_t k = 0; k < sc.size(); ++k )
    {
        const Vec6d x = lunorbit::dynamics::test::vec6( sc[k]["x0_km_kms"] );
        Vec< D7, 6 > xd;
        for ( Eigen::Index i = 0; i < 6; ++i )
        {
            xd[i] = D7::variable( x[i], static_cast< std::size_t >( i ) );
        }
        // dt carries the epoch column (spec 0004 (8b)), so the ephemeris is evaluated in Dual arithmetic too.
        const double dt = 1234.5678;
        const D7 dtd = D7::variable( dt, 6 );
        const auto f = dyn( slice_data().t0, dt, x );
        const auto fd = dyn( slice_data().t0, dtd, xd );
        REQUIRE( f );
        REQUIRE( fd );
        for ( Eigen::Index i = 0; i < 6; ++i )
        {
            CHECK( ( *fd )[i].v == ( *f )[i] );
        }
    }
}

TEST_CASE( "Slice right-hand side: time derivative through the ephemeris matches finite differences", "[slice]" )
{
    const SliceDynamics dyn = slice_data().dynamics( "J2ThirdBody" );
    const Vec6d x = lunorbit::dynamics::test::vec6( slice_data().reference["scenarios"][3]["x0_km_kms"] );
    using D1 = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    Vec< D1, 6 > xd;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        xd[i] = D1{ x[i] };
    }
    // The time derivative is the tidal part only (about 1e-14 km/s^3); differences of the full acceleration
    // (8e-3 km/s^2) carry round-off of 1.7e-18 km/s^2, hence h = 100 s and a 1e-4 bound.
    const double dt = 5000.0;
    const double h = 100.0;
    const auto fd = dyn( slice_data().t0, D1::variable( dt, 0 ), xd );
    const auto fp = dyn( slice_data().t0, dt + h, x );
    const auto fm = dyn( slice_data().t0, dt - h, x );
    REQUIRE( fd );
    REQUIRE( fp );
    REQUIRE( fm );
    for ( Eigen::Index i = 3; i < 6; ++i )
    {
        const double fdiff = ( ( *fp )[i] - ( *fm )[i] ) / ( 2.0 * h );
        CHECK( std::abs( ( *fd )[i].d[0] - fdiff ) <= 1e-4 * std::abs( fdiff ) );
    }
}

} // namespace lunorbit_unity_id
