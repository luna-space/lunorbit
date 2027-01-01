// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Drag in NRLMSISE-00's atmosphere in the model layer (spec 0016 tests 11 and 12): the derivative boundary against
// central differences, the integrators with the STM and the Cd column, model files and the build's errors. Space
// weather from tests/data/sw_2026.csv (CelesTrak's SW-All.csv, 2025-12-15 to 2026-03-31, the storm of 2026-01-19 to 21
// included); Earth orientation from the 2026 EOP excerpt.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <numbers>
#include <span>
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/stormer_cowell.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Vec;
using lunorbit::Vec3;
using lunorbit::Vec3d;
using lunorbit::Vec6d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using D7 = lunorbit::math::Dual< double, lunorbit::math::Static< 7 > >;
using D8 = lunorbit::math::Dual< double, lunorbit::math::Static< 8 > >;
using namespace tf::literals;

Tdb tdb( const char* text )
{
    return tf::parse_epoch< tf::TimeScale::TDB >( text ).value();
}

dyn::Drag msis_drag( double cd = 1.0, std::string scale = "Cd" )
{
    return dyn::Drag{ .body = "Earth",
                      .scale = std::move( scale ),
                      .area = 1e-6,
                      .mass = 100.0,
                      .cd = cd,
                      .atmosphere = dyn::Nrlmsise00Atmosphere{ .space_weather = LUNORBIT_SPACE_WEATHER_2026_PATH } };
}

// The Earth's point mass (unless drag_only) and drag in NRLMSISE-00 (cd as the parameter Cd), 2026-01-18 to 01-23.
dyn::ModelDescription description( bool drag_only = false )
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    dyn::ModelDescription d;
    d.bodies = { { .name = "Earth",
                   .naif_id = 399,
                   .gm = 398600.4415,
                   .radius = 6378.13646,
                   .shape = dyn::ShapeDescription{ .equatorial_radius = 6378.137, .flattening = 1.0 / 298.257223563 } },
                 { .name = "Moon", .naif_id = 301, .gm = 4902.800066 } };
    d.parameters = { { .name = "Cd", .value = 2.2 } };
    d.earth_orientation =
        dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                   tables + "/tab5.2d.txt" },
                                          .eop = LUNORBIT_EOP_2026_PATH };
    d.dynamics = { .name = "LEO in NRLMSISE-00",
                   .center = "Earth",
                   .span = dyn::SpanDescription{ .start = tdb( "2026-01-18T00:00:00 TDB" ),
                                                 .end = tdb( "2026-01-23T00:00:00 TDB" ) },
                   .forces = { dyn::PointMass{ .body = "Earth" }, msis_drag() } };
    if ( drag_only )
    {
        d.dynamics.forces.erase( d.dynamics.forces.begin() );
    }
    return d;
}

const dyn::Model& model( bool drag_only = false )
{
    static const dyn::Model m = dyn::build( description() ).value();
    static const dyn::Model drag = dyn::build( description( true ) ).value();
    return drag_only ? drag : m;
}

// Circular at 400 km, inclination 87.4 deg (Swarm's).
Vec6d leo400()
{
    const double r = 6378.137 + 400.0;
    const double v = std::sqrt( 398600.4415 / r );
    const double inc = 87.4 * std::numbers::pi / 180.0;
    Vec6d x;
    x << r, 0.0, 0.0, 0.0, v * std::cos( inc ), v * std::sin( inc );
    return x;
}

double relative( const Eigen::MatrixXd& a, const Eigen::MatrixXd& b )
{
    return ( a - b ).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

// leo400's orbit turned by angle along it, circular at the height.
Vec6d circular( double height, double angle )
{
    const Vec6d x00 = leo400();
    const Vec3d u0 = x00.head< 3 >().normalized();
    const Vec3d w0 = x00.tail< 3 >().normalized();
    const Vec3d u = std::cos( angle ) * u0 + std::sin( angle ) * w0;
    const Vec3d w = -std::sin( angle ) * u0 + std::cos( angle ) * w0;
    const double r = 6378.137 + height;
    Vec6d x;
    x << r * u, std::sqrt( 398600.4415 / r ) * w;
    return x;
}

struct DragDifferences
{
    double state{ 0.0 }; // relative to the largest position or velocity column
    double epoch{ 0.0 }; // relative to the Earth rotation's part of the epoch column
    double cd{ 0.0 };
    bool bitwise{ true }; // the dual evaluation's values equal the double evaluation's
};

// The drag's dual columns (r, v, the time offset, Cd) at x0, 12.5 s after t_ref, against central differences of the
// double evaluation; steps 10 m, 1 mm/s, 0.05 s (Cd: linear).
DragDifferences drag_differences( const dyn::ModelView& view, const Tdb& t_ref, const Vec6d& x0 )
{
    const auto plain = [&]( const Vec6d& x, double dt, double cd )
    {
        const std::array< double, 1 > p{ cd };
        return dyn::acceleration(
                   view, t_ref, dt, Vec3< double >{ x.head< 3 >() }, Vec3< double >{ x.tail< 3 >() },
                   std::span< const double >{ p } )
            .value();
    };
    const double dt = 12.5;
    Vec3< D8 > rd;
    Vec3< D8 > vd;
    for ( int i = 0; i < 3; ++i )
    {
        rd[i] = D8::variable( x0[i], static_cast< std::size_t >( i ) );
        vd[i] = D8::variable( x0[i + 3], static_cast< std::size_t >( i ) + 3 );
    }
    const std::array< D8, 1 > pd{ D8::variable( 2.2, 7 ) };
    const auto a = dyn::acceleration( view, t_ref, D8::variable( dt, 6 ), rd, vd, std::span< const D8 >{ pd } ).value();
    const Vec3d a0 = plain( x0, dt, 2.2 );
    DragDifferences out;
    std::array< Vec3d, 8 > column{};
    for ( int i = 0; i < 3; ++i )
    {
        out.bitwise =
            out.bitwise && std::bit_cast< std::uint64_t >( a[i].v ) == std::bit_cast< std::uint64_t >( a0[i] );
        for ( std::size_t k = 0; k < 8; ++k )
        {
            column[k][i] = a[i].d[k];
        }
    }
    std::array< Vec3d, 8 > fd{};
    for ( int k = 0; k < 6; ++k )
    {
        Vec6d h = Vec6d::Zero();
        h[k] = k < 3 ? 0.01 : 1e-6;
        fd[static_cast< std::size_t >( k )] = ( plain( x0 + h, dt, 2.2 ) - plain( x0 - h, dt, 2.2 ) ) / ( 2.0 * h[k] );
    }
    fd[6] = ( plain( x0, dt + 0.05, 2.2 ) - plain( x0, dt - 0.05, 2.2 ) ) / 0.1;
    fd[7] = plain( x0, dt, 1.0 );
    double scale_r = 0.0;
    double scale_v = 0.0;
    for ( std::size_t k = 0; k < 3; ++k )
    {
        scale_r = std::max( scale_r, fd[k].cwiseAbs().maxCoeff() );
        scale_v = std::max( scale_v, fd[k + 3].cwiseAbs().maxCoeff() );
    }
    for ( std::size_t k = 0; k < 6; ++k )
    {
        out.state = std::max( out.state, ( column[k] - fd[k] ).cwiseAbs().maxCoeff() / ( k < 3 ? scale_r : scale_v ) );
    }
    // At a fixed inertial position the epoch column is the small difference of the Earth's rotation under it and the
    // advance of the local time (they cancel to 0.3 %): relative to the rotation's part.
    const double rotation = scale_r * 7.292115e-5 * x0.head< 3 >().norm();
    out.epoch = ( column[6] - fd[6] ).cwiseAbs().maxCoeff() / rotation;
    out.cd = relative( column[7], fd[7] );
    return out;
}

} // namespace

TEST_CASE(
    "NRLMSISE-00 drag: the derivative boundary against central differences (spec 0016 test 11)", "[nrlmsise00][model]" )
{
    const dyn::ModelView view = model( true ).view();
    REQUIRE( view.atmosphere_term == 0 );
    REQUIRE( view.space_weather.count == 11 ); // 2026-01-14 to 01-24
    // During the storm, between the 3-hour slots' boundaries; positions at 250 to 600 km away from the branches.
    const Tdb t_ref = tdb( "2026-01-20T04:17:00 TDB" );
    DragDifferences e;
    for ( const double height : { 270.0, 400.0, 520.0 } )
    {
        for ( const double angle : { 0.3, 1.9, 4.1 } )
        {
            const DragDifferences d = drag_differences( view, t_ref, circular( height, angle ) );
            e.state = std::max( e.state, d.state );
            e.epoch = std::max( e.epoch, d.epoch );
            e.cd = std::max( e.cd, d.cd );
            e.bitwise = e.bitwise && d.bitwise;
        }
    }
    UNSCOPED_INFO( "state columns " << e.state << ", epoch column " << e.epoch << ", Cd column " << e.cd );
    CHECK( e.bitwise );
    CHECK( e.state <= 1e-7 );
    CHECK( e.epoch <= 1e-7 );
    CHECK( e.cd <= 1e-14 );
}

TEST_CASE(
    "NRLMSISE-00 drag: DOP853, Stormer-Cowell and the two-pass STM with the Cd column (spec 0016 test 11)",
    "[nrlmsise00][model]" )
{
    // Within one slot of the piecewise constant inputs: UT1 00:00 to 03:00 on 2026-01-20 (UT1 - TDB is -69 s). Steps
    // across the slots' boundaries cost DOP853 at 1e-13 about 0.1 m per day (spec 0016, "Results").
    const dyn::Model& m = model();
    const Tdb t0 = tdb( "2026-01-20T00:02:00 TDB" );
    const Tdb t1 = t0 + 2_h + 58_min;
    const Vec6d x0 = leo400();
    const auto f = m.dynamics();
    const auto at = []( const auto& traj, const Tdb& t ) { return Vec6d{ traj.state( t ).value() }; };
    const auto reference = dyn::propagate( f, dyn::Dop853Settings{ .rtol = 1e-15, .atol = 1e-15 }, t0, x0, t1 ).value();
    const auto dop = dyn::propagate( f, dyn::Dop853Settings{ .rtol = 1e-13, .atol = 1e-13 }, t0, x0, t1 ).value();
    const double step = dyn::stormer_cowell_step( m, x0 ).value();
    const auto sc = dyn::propagate_stormer_cowell( f, dyn::StormerCowellSettings{ .step = step }, t0, x0, t1 ).value();
    double e_dop = 0.0;
    double e_sc = 0.0;
    for ( int minute = 0; minute <= 178; minute += 2 )
    {
        const Tdb t = t0 + tf::Duration::from_minutes( minute );
        const Vec6d x = at( reference, t );
        e_dop = std::max( e_dop, ( at( dop, t ) - x ).head< 3 >().norm() );
        e_sc = std::max( e_sc, ( at( sc, t ) - x ).head< 3 >().norm() );
    }
    const double drop = ( x0.head< 3 >().norm() - at( reference, t1 ).head< 3 >().norm() ) * 1e3;
    UNSCOPED_INFO(
        "DOP853 at 1e-13: " << e_dop * 1e3 << " m; Stormer-Cowell at " << step << " s: " << e_sc * 1e3
                            << " m; radius change " << drop << " m" );
    CHECK( e_dop <= 1e-6 ); // measured 0.11 mm
    CHECK( e_sc <= 1e-6 );  // measured 0.08 mm

    const std::array< D7, 1 > pd{ D7::variable( 2.2, 6 ) };
    const auto fd = m.dynamics( std::span< const D7 >{ pd } ).value();
    Vec< D7, 6 > xd;
    for ( int i = 0; i < 6; ++i )
    {
        xd[i] = D7::variable( x0[i], static_cast< std::size_t >( i ) );
    }
    const auto co = dyn::propagate( fd, dyn::Dop853Settings{ .rtol = 1e-14, .atol = 1e-14 }, t0, xd, t1 ).value();
    Eigen::Matrix< double, 6, 7 > l_co;
    for ( int i = 0; i < 6; ++i )
    {
        for ( int j = 0; j < 7; ++j )
        {
            l_co( i, j ) = co.end.x[i].d[static_cast< std::size_t >( j )];
        }
    }
    // The Cd column against central differences of propagations with Cd +- 1 %.
    const auto end_with = [&]( double cd )
    {
        const std::array< double, 1 > p{ cd };
        const auto g = m.dynamics( std::span< const double >{ p } ).value();
        return Vec6d{
            dyn::propagate( g, dyn::Dop853Settings{ .rtol = 1e-14, .atol = 1e-14 }, t0, x0, t1 ).value().end.x
        };
    };
    const Vec6d cd_fd = ( end_with( 2.2 * 1.01 ) - end_with( 2.2 * 0.99 ) ) / ( 2.0 * 0.022 );
    const double e_cd_fd = relative( l_co.rightCols< 1 >(), cd_fd );
    const std::array< double, 1 > p{ 2.2 };
    const dyn::TwoPassOptions options{ .state = { .rtol = 1e-13, .atol = 1e-13 }, .threads = 1 };
    const auto two = dyn::propagate_two_pass( m, t0, x0, p, t1, options ).value();
    const auto lt = two.local( t1 ).value();
    const double e_phi = relative( lt.phi, l_co.leftCols< 6 >() );
    const double e_cd = relative( lt.psi, l_co.rightCols< 1 >() );
    UNSCOPED_INFO(
        "two-pass against co-propagation: STM " << e_phi << ", Cd column " << e_cd
                                                << "; the Cd column against differences " << e_cd_fd );
    // Measured 1.3e-8 and 4.3e-7 (1e-8 and below with the exponential density, spec 0014 test 5): the density varies
    // by a factor of 2 to 3 around the orbit and has a kink at the equator (GLOBE7's |latitude|), which the collocation
    // of pass 2 resolves less well than co-propagation's steps.
    CHECK( e_phi <= 1e-7 );
    CHECK( e_cd <= 2e-6 );
    CHECK( e_cd_fd <= 1e-4 );
}

TEST_CASE( "NRLMSISE-00 drag in model files and the build's errors (spec 0016 test 11)", "[nrlmsise00][model_config]" )
{
    const dyn::ModelDescription d = description();
    const auto text = dyn::write_model( d );
    CHECK( text.contains( "type: nrlmsise00" ) );
    CHECK( text.contains( "space_weather: " ) );
    const auto back = dyn::read_model( text, "msis.yaml" );
    REQUIRE( back );
    const auto& drag = std::get< dyn::Drag >( back->dynamics.forces[1] );
    CHECK(
        std::get< dyn::Nrlmsise00Atmosphere >( drag.atmosphere ).space_weather ==
        std::filesystem::path{ LUNORBIT_SPACE_WEATHER_2026_PATH } );
    // The daily Ap in place of the Ap array (spec 0016 revision 4): left out of the file by default, written and read
    // when set, and carried into the drag term's data.
    CHECK( !text.contains( "daily_ap" ) );
    CHECK( !std::get< dyn::Nrlmsise00Atmosphere >( drag.atmosphere ).daily_ap );
    {
        auto x = d;
        std::get< dyn::Nrlmsise00Atmosphere >( std::get< dyn::Drag >( x.dynamics.forces[1] ).atmosphere ).daily_ap =
            true;
        const auto daily = dyn::write_model( x );
        CHECK( daily.contains( "daily_ap: true" ) );
        const auto read = dyn::read_model( daily, "msis.yaml" );
        REQUIRE( read );
        CHECK(
            std::get< dyn::Nrlmsise00Atmosphere >( std::get< dyn::Drag >( read->dynamics.forces[1] ).atmosphere )
                .daily_ap );
        const auto built = dyn::build( *read );
        REQUIRE( built );
        CHECK( built->view().terms[1].drag.daily_ap );
        const auto as_before = dyn::build( d );
        REQUIRE( as_before );
        CHECK( !as_before->view().terms[1].drag.daily_ap );
    }

    const auto error = []( dyn::ModelDescription x )
    {
        const auto e = dyn::build( std::move( x ) ).error();
        return e.path + ": " + e.message;
    };
    {
        auto x = d;
        x.dynamics.span = dyn::SpanDescription{ .start = tdb( "2026-01-18T00:00:00 TDB" ),
                                                .end = tdb( "2026-03-31T00:00:00 TDB" ) }; // the file ends on 03-31
        CHECK( error( x ).starts_with( "dynamics.forces[1].atmosphere.space_weather: " ) );
        CHECK( error( x ).ends_with(
            "needs the days 2026-01-14 to 2026-04-01; its daily rows are 2025-12-15 to "
            "2026-03-31" ) );
        x.dynamics.span = dyn::SpanDescription{ .start = tdb( "2025-12-18T00:00:00 TDB" ),
                                                .end = tdb( "2025-12-19T00:00:00 TDB" ) }; // rows from four days before
        CHECK( error( x ).contains( "needs the days 2025-12-14 to 2025-12-20" ) );
    }
    {
        auto x = d;
        x.dynamics.forces.emplace_back( msis_drag( 2.2, "" ) );
        CHECK( error( x ) == "dynamics.forces[2].atmosphere: one nrlmsise00 atmosphere per model" );
    }
    {
        auto x = d;
        std::get< dyn::Nrlmsise00Atmosphere >( std::get< dyn::Drag >( x.dynamics.forces[1] ).atmosphere )
            .space_weather = "";
        CHECK( error( x ) == "dynamics.forces[1].atmosphere.space_weather: nrlmsise00 needs a space_weather file" );
        std::get< dyn::Nrlmsise00Atmosphere >( std::get< dyn::Drag >( x.dynamics.forces[1] ).atmosphere )
            .space_weather = "no/such/SW-All.csv";
        CHECK( error( x ) == "dynamics.forces[1].atmosphere.space_weather: cannot open 'no/such/SW-All.csv'" );
    }
}

} // namespace lunorbit_unity_id
