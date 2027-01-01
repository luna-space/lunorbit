// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Slice propagation with DOP853 and co-propagated STMs against the reference data (spec 0005):
//   spec 0001 tests 1 (conservation) and 2 (reference states);
//   spec 0003 test 3 (reference scenarios);
//   spec 0004 tests 2 (bitwise value parts), 3 (STM vs reference), 4 (symplecticity), 5 (composition),
//   6 (finite differences).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"

#include "slice_support.hpp"

namespace lunorbit_unity_id
{

namespace
{

using lunorbit::Vec;
using lunorbit::dynamics::Dop853Settings;
using lunorbit::dynamics::SliceDynamics;
using lunorbit::dynamics::test::Json;
using lunorbit::dynamics::test::mat6;
using lunorbit::dynamics::test::slice_data;
using lunorbit::dynamics::test::Tdb;
using lunorbit::dynamics::test::vec6;
using lunorbit::time_frames::Duration;
using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
using lunorbit::Mat6d;
using lunorbit::Vec6d;

// The reference's own tolerance (spec 0005).
constexpr Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };

Vec< D6, 6 > seeded( const Vec6d& x )
{
    Vec< D6, 6 > xd;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        xd[i] = D6::variable( x[i], static_cast< std::size_t >( i ) );
    }
    return xd;
}

Vec6d values( const Vec< D6, 6 >& x )
{
    Vec6d v;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        v[i] = x[i].v;
    }
    return v;
}

Mat6d stm( const Vec< D6, 6 >& x )
{
    Mat6d m;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        for ( Eigen::Index j = 0; j < 6; ++j )
        {
            m( i, j ) = x[i].d[static_cast< std::size_t >( j )];
        }
    }
    return m;
}

double max_abs( const Mat6d& m )
{
    return m.cwiseAbs().maxCoeff();
}

// Spec 0004 test 4: max |Phi^T J Phi - J| / max( 1, max |Phi|^2 ).
double symplectic_defect( const Mat6d& phi )
{
    Mat6d j = Mat6d::Zero();
    j.topRightCorner< 3, 3 >().setIdentity();
    j.bottomLeftCorner< 3, 3 >() = -Eigen::Matrix3d::Identity();
    const double scale = std::max( 1.0, std::pow( max_abs( phi ), 2.0 ) );
    return max_abs( phi.transpose() * j * phi - j ) / scale;
}

// Spec 0001 test 1: energy with the J2 potential, and h_z.
double energy( const Vec6d& x, const lunorbit::dynamics::EarthField& e )
{
    const double r = x.head< 3 >().norm();
    const double u = x[2] / r;
    const double p2 = 0.5 * ( 3.0 * u * u - 1.0 );
    const double potential = e.mu / r * ( 1.0 - e.j2 * std::pow( e.radius / r, 2.0 ) * p2 );
    return 0.5 * x.tail< 3 >().squaredNorm() - potential;
}

double hz( const Vec6d& x )
{
    return x[0] * x[4] - x[1] * x[3];
}

bool bitwise_equal_values( const Vec6d& a, const Vec< D6, 6 >& b )
{
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        if ( std::bit_cast< std::uint64_t >( a[i] ) != std::bit_cast< std::uint64_t >( b[i].v ) )
        {
            return false;
        }
    }
    return true;
}

// The slice's runs against a reference file's (slice_support.hpp's check_slice_propagation).
void propagation_against( const Json& reference )
{
    const auto& data = slice_data();
    const Json& scenarios = reference["scenarios"];
    for ( std::size_t k = 0; k < scenarios.size(); ++k )
    {
        const Json& sc = scenarios[k];
        const Json& offsets = sc["offsets_s"];
        const Vec6d x0 = vec6( sc["x0_km_kms"] );
        const Tdb t_end = data.t0 + Duration::from_seconds( static_cast< std::int64_t >( sc["duration_s"].num() ) );
        for ( std::size_t run = 0; run < sc["runs"].size(); ++run )
        {
            const Json& ref = sc["runs"][run];
            const std::string name = ref["dynamics"].str();
            const SliceDynamics f = data.dynamics( name );
            const auto traj = lunorbit::dynamics::propagate( f, settings, data.t0, x0, t_end );
            const auto traj_d = lunorbit::dynamics::propagate( f, settings, data.t0, seeded( x0 ), t_end );
            REQUIRE( traj );
            REQUIRE( traj_d );

            const double eps_ref = ref["oracle_error_estimate"]["position_km_max"].num();
            const double pos_limit = std::max( 3.0 * eps_ref, 1e-5 );
            double dr_max = 0.0;
            double dv_max = 0.0;
            double stm_max = 0.0;
            double sympl_max = 0.0;
            double energy_max = 0.0;
            double hz_max = 0.0;
            bool bitwise = true;
            const double e0 = energy( x0, data.earth );
            for ( std::size_t i = 0; i < offsets.size(); ++i )
            {
                const Tdb t = data.t0 + Duration::from_seconds( static_cast< std::int64_t >( offsets[i].num() ) );
                const auto x = traj->state( t );
                const auto xd = traj_d->state( t );
                REQUIRE( x );
                REQUIRE( xd );
                bitwise = bitwise && bitwise_equal_values( *x, *xd );
                const Vec6d x_ref = vec6( ref["states_km_kms"][i] );
                dr_max = std::max( dr_max, ( x->head< 3 >() - x_ref.head< 3 >() ).norm() );
                dv_max = std::max( dv_max, ( x->tail< 3 >() - x_ref.tail< 3 >() ).norm() );
                const Mat6d phi = stm( *xd );
                const Mat6d phi_ref = mat6( ref["stm"][i] );
                stm_max = std::max( stm_max, max_abs( phi - phi_ref ) / max_abs( phi_ref ) );
                sympl_max = std::max( sympl_max, symplectic_defect( phi ) );
                energy_max = std::max( energy_max, std::abs( ( energy( *x, data.earth ) - e0 ) / e0 ) );
                hz_max = std::max( hz_max, std::abs( ( hz( *x ) - hz( x0 ) ) / hz( x0 ) ) );
            }
            INFO(
                sc["name"].str() << " " << name << ": " << traj->end.accepted << " steps (" << traj->end.rejected
                                 << " rejected); |dr| " << dr_max << " km (limit " << pos_limit << "), |dv| " << dv_max
                                 << " km/s, STM " << stm_max << ", symplecticity " << sympl_max << ", energy "
                                 << energy_max << ", h_z " << hz_max );
            CHECK( bitwise );
            CHECK( dr_max <= pos_limit );
            CHECK( dv_max <= pos_limit / 1000.0 );
            CHECK( stm_max <= 1e-6 );
            CHECK( sympl_max <= 1e-14 );
            if ( name == "TwoBodyJ2" )
            {
                // Spec 0001 test 1's limit: DOP853 reaches 1.7e-12 on the eccentric orbits (spec 0005).
                CHECK( energy_max <= 3e-12 );
                CHECK( hz_max <= 3e-12 );
            }
            // The Dual run takes exactly the same steps (rule 1).
            CHECK( traj_d->end.accepted == traj->end.accepted );
            CHECK( traj_d->end.rejected == traj->end.rejected );
        }
    }
}

} // namespace

TEST_CASE(
    "Slice propagation and STMs against the reference (spec 0005; spec 0004 tests 2-4; spec 0001 tests 1-2)",
    "[slice][reference]" )
{
    propagation_against( slice_data().reference );
}

TEST_CASE( "STM composition and finite differences (spec 0004 tests 5 and 6)", "[slice][stm]" )
{
    const auto& data = slice_data();
    const SliceDynamics f = data.dynamics( "J2ThirdBody" );
    for ( const std::size_t k : { std::size_t{ 0 }, std::size_t{ 3 } } ) // LEO, lunar HEO
    {
        const Json& sc = data.reference["scenarios"][k];
        const Vec6d x0 = vec6( sc["x0_km_kms"] );
        const auto span = static_cast< std::int64_t >( sc["duration_s"].num() );
        const Tdb t1 = data.t0 + Duration::from_seconds( span / 2 );
        const Tdb t2 = data.t0 + Duration::from_seconds( span );

        // Test 5: Phi( t2, t0 ) = Phi( t2, t1 ) Phi( t1, t0 ).
        const auto a = lunorbit::dynamics::propagate( f, settings, data.t0, seeded( x0 ), t2 );
        REQUIRE( a );
        const auto x1 = a->state( t1 );
        REQUIRE( x1 );
        const auto b = lunorbit::dynamics::propagate( f, settings, t1, seeded( values( *x1 ) ), t2 );
        REQUIRE( b );
        const Mat6d phi20 = stm( a->end.x );
        const Mat6d composed = stm( b->end.x ) * stm( *x1 );
        const double composition = max_abs( phi20 - composed ) / max_abs( phi20 );

        // Test 6: central differences of the double propagation, steps 1e-3 km and 1e-6 km/s.
        Mat6d phi_fd;
        for ( Eigen::Index j = 0; j < 6; ++j )
        {
            const double h = j < 3 ? 1e-3 : 1e-6;
            Vec6d xp = x0;
            Vec6d xm = x0;
            xp[j] += h;
            xm[j] -= h;
            const auto p = lunorbit::dynamics::propagate( f, settings, data.t0, xp, t2 );
            const auto m = lunorbit::dynamics::propagate( f, settings, data.t0, xm, t2 );
            REQUIRE( p );
            REQUIRE( m );
            phi_fd.col( j ) = ( p->end.x - m->end.x ) / ( 2.0 * h );
        }
        const double fd = max_abs( phi20 - phi_fd ) / max_abs( phi20 );
        INFO( sc["name"].str() << ": composition " << composition << ", finite differences " << fd );
        CHECK( composition <= 1e-9 );
        CHECK( fd <= 1e-6 );
    }
}

} // namespace lunorbit_unity_id

void lunorbit::dynamics::test::check_slice_propagation( const Json& reference )
{
    lunorbit_unity_id::propagation_against( reference );
}
