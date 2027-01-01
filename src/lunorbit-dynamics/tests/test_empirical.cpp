// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Empirical accelerations and segmented arcs (spec 0014, increment 3, tests 17 to 23): the RTN term against an
// independent formula and Gauss's equation; segmented arcs against plain arcs, against central differences of arcs
// chained by hand (plain DOP853 propagations in double), and with Stormer-Cowell; model files and errors.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <catch2/catch_test_macros.hpp>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/segments.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/variables.hpp"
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
using D9 = lunorbit::math::Dual< double, lunorbit::math::Static< 9 > >;
using Global = lunorbit::math::Dual< double, lunorbit::math::Dynamic >;
using Variables = lunorbit::ad::Variables<>;

constexpr double mu = 398600.4415;
constexpr double earth_radius = 6378.137;

Tdb tdb( std::string_view text )
{
    return tf::parse_epoch< tf::TimeScale::TDB >( text ).value();
}

bool same_bits( double a, double b )
{
    return std::bit_cast< std::uint64_t >( a ) == std::bit_cast< std::uint64_t >( b );
}

// Values and every derivative column bitwise equal.
bool same( const Vec< Global, 6 >& a, const Vec< Global, 6 >& b )
{
    for ( int i = 0; i < 6; ++i )
    {
        if ( !same_bits( a[i].v, b[i].v ) || a[i].columns() != b[i].columns() )
        {
            return false;
        }
        for ( std::size_t c = 0; c < a[i].columns(); ++c )
        {
            if ( !same_bits( a[i].d[c], b[i].d[c] ) )
            {
                return false;
            }
        }
    }
    return true;
}

Vec6d values( const Vec< Global, 6 >& x )
{
    Vec6d out;
    for ( int i = 0; i < 6; ++i )
    {
        out[i] = x[i].v;
    }
    return out;
}

// Spec 0014 test 17: the RTN axes by another formula, in long double: T from the velocity's component normal to R,
// N = R x T.
Vec3d reference_acceleration( const Vec3d& r, const Vec3d& v, const std::array< double, 3 >& p )
{
    using L = long double;
    std::array< L, 3 > rr{};
    std::array< L, 3 > w{};
    L rn = 0.0L;
    for ( int i = 0; i < 3; ++i )
    {
        rn += static_cast< L >( r[i] ) * static_cast< L >( r[i] );
    }
    rn = std::sqrt( rn );
    L vr = 0.0L;
    for ( std::size_t i = 0; i < 3; ++i )
    {
        rr[i] = static_cast< L >( r[static_cast< int >( i )] ) / rn;
        vr += static_cast< L >( v[static_cast< int >( i )] ) * rr[i];
    }
    L wn = 0.0L;
    for ( std::size_t i = 0; i < 3; ++i )
    {
        w[i] = static_cast< L >( v[static_cast< int >( i )] ) - vr * rr[i];
        wn += w[i] * w[i];
    }
    wn = std::sqrt( wn );
    std::array< L, 3 > t{};
    for ( std::size_t i = 0; i < 3; ++i )
    {
        t[i] = w[i] / wn;
    }
    const std::array< L, 3 > n{ rr[1] * t[2] - rr[2] * t[1], rr[2] * t[0] - rr[0] * t[2], rr[0] * t[1] - rr[1] * t[0] };
    Vec3d a;
    for ( std::size_t i = 0; i < 3; ++i )
    {
        a[static_cast< int >( i )] = static_cast< double >(
            static_cast< L >( p[0] ) * rr[i] + static_cast< L >( p[1] ) * t[i] + static_cast< L >( p[2] ) * n[i] );
    }
    return a;
}

// Position and velocity from perigee radius, eccentricity and inclination (node and perigee on the x-axis).
std::pair< Vec3d, Vec3d > orbit_state( double rp, double e, double inc_deg )
{
    const double inc = inc_deg * std::numbers::pi / 180.0;
    const double v = std::sqrt( mu * ( 1.0 + e ) / rp );
    return { Vec3d{ rp, 0.0, 0.0 }, Vec3d{ 0.0, v * std::cos( inc ), v * std::sin( inc ) } };
}

// Circular at 400 km, inclination 51.6 deg.
Vec6d leo400()
{
    const auto [r, v] = orbit_state( earth_radius + 400.0, 0.0, 51.6 );
    Vec6d x;
    x << r, v;
    return x;
}

dyn::BodyDescription earth()
{
    return { .name = "Earth",
             .naif_id = 399,
             .gm = mu,
             .radius = 6378.1363,
             .j2 = 1.0826359e-3,
             .shape = dyn::ShapeDescription{ .equatorial_radius = earth_radius, .flattening = 1.0 / 298.257223563 } };
}

dyn::SpanDescription week()
{
    return { .start = tdb( "2026-01-01T00:00:00 TDB" ), .end = tdb( "2026-01-08T00:00:00 TDB" ) };
}

dyn::EarthOrientationDescription orientation()
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    return dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                      tables + "/tab5.2d.txt" },
                                             .eop = LUNORBIT_EOP_2026_PATH };
}

dyn::Empirical all_components()
{
    return dyn::Empirical{ .body = "Earth", .radial = "aR", .along_track = "aT", .cross_track = "aN" };
}

// The parameters in another order than the components: aN, Cd, aR, aT.
std::vector< dyn::ParameterDescription > parameters()
{
    return { { .name = "aN", .value = 2e-9 },
             { .name = "Cd", .value = 2.2 },
             { .name = "aR", .value = -1e-9 },
             { .name = "aT", .value = 3e-9 } };
}

// LEO: J2, drag with the parameter Cd, and the three empirical components.
const dyn::Model& leo_model()
{
    static const dyn::Model m = []
    {
        dyn::ModelDescription d;
        d.bodies = { earth() };
        d.parameters = parameters();
        d.earth_orientation = orientation();
        d.dynamics = { .name = "LEO empirical",
                       .center = "Earth",
                       .span = week(),
                       .forces = { dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" },
                                   dyn::Drag{ .body = "Earth",
                                              .scale = "Cd",
                                              .area = 1e-6,
                                              .mass = 100.0,
                                              .cd = 1.0,
                                              .atmosphere = dyn::ExponentialAtmosphere{ .reference_height = 400.0,
                                                                                        .reference_density = 3.725e-3,
                                                                                        .scale_height = 58.515 } },
                                   all_components() } };
        return dyn::build( std::move( d ) ).value();
    }();
    return m;
}

// One day in segments of 90 minutes: 15 interior boundaries.
constexpr int day_segments = 16;

// A day after the span's start, so that the initial epoch may move both ways.
Tdb day_start()
{
    return tdb( "2026-01-02T00:00:00 TDB" );
}

// The interior boundaries of `segments` segments of 90 minutes from day_start().
std::vector< Tdb > boundaries( int segments = day_segments )
{
    std::vector< Tdb > b;
    for ( int k = 1; k < segments; ++k )
    {
        b.push_back( day_start() + tf::Duration::from_minutes( 90 ) * k );
    }
    return b;
}

// Per-segment values of the three components, different in every segment.
struct SegmentValues
{
    std::vector< double > radial;
    std::vector< double > along_track;
    std::vector< double > cross_track;
};

SegmentValues varying( int segments = day_segments )
{
    SegmentValues s;
    for ( int i = 0; i < segments; ++i )
    {
        s.radial.push_back( -1e-9 + 1e-10 * i );
        s.along_track.push_back( 3e-9 - 2e-10 * i );
        s.cross_track.push_back( ( i % 2 == 0 ? 2e-9 : -1.5e-9 ) );
    }
    return s;
}

SegmentValues equal()
{
    return { .radial = std::vector< double >( day_segments, -1e-9 ),
             .along_track = std::vector< double >( day_segments, 3e-9 ),
             .cross_track = std::vector< double >( day_segments, 2e-9 ) };
}

// The inputs of a segmented arc as variables: x0, t0, Cd (one value) and the components (one per segment).
struct Inputs
{
    Variables vars;
    Vec< Global, 6 > x0;
    Global t0;
    std::vector< std::vector< Global > > p;
};

Inputs inputs( const dyn::Model& model, const Vec6d& x0, const SegmentValues& s, double cd = 2.2 )
{
    Inputs in;
    in.x0 = in.vars.add( "x0", x0 );
    in.t0 = in.vars.add( "t0", 0.0 );
    in.vars.add( "Cd", cd );
    in.vars.add( "aR", s.radial );
    in.vars.add( "aT", s.along_track );
    in.vars.add( "aN", s.cross_track );
    in.p = dyn::segment_parameter_values( model, in.vars, s.radial.size() ).value();
    return in;
}

// The model's parameter values (aN, Cd, aR, aT) of each segment, in double.
std::vector< std::vector< double > > plain_values( const SegmentValues& s, double cd = 2.2 )
{
    std::vector< std::vector< double > > p;
    p.reserve( s.radial.size() );
    for ( std::size_t i = 0; i < s.radial.size(); ++i )
    {
        p.push_back( { s.cross_track[i], cd, s.radial[i], s.along_track[i] } );
    }
    return p;
}

// The values of a component by its parameter's name.
std::vector< double >& component( SegmentValues& s, std::string_view name )
{
    if ( name == "aR" )
    {
        return s.radial;
    }
    if ( name == "aT" )
    {
        return s.along_track;
    }
    return s.cross_track;
}

// The values with component `name` of segment j changed by h, as the model's parameter values per segment.
std::vector< std::vector< double > > with_component(
    const SegmentValues& values, std::string_view name, std::size_t j, double h )
{
    SegmentValues bumped = values;
    component( bumped, name )[j] += h;
    return plain_values( bumped );
}

// The states at the epochs `at` of an arc in segments, chained by hand: plain DOP853 propagations in double, one per
// segment, each from the previous one's end state. `ends`: the segments' end epochs (the boundaries, then t1). The
// steps are fixed, 60 s (no step is rejected at these tolerances), so that the runs of a central difference take the
// same steps: with adaptive steps, a step changed by the perturbation adds 1e-8 km to the difference.
std::vector< Vec6d > chained(
    const dyn::Model& model, const Tdb& t0, const Vec6d& x0, const std::vector< std::vector< double > >& p,
    const std::vector< Tdb >& ends, const std::vector< Tdb >& at )
{
    const dyn::Dop853Settings settings{ .rtol = 1.0, .atol = 1.0, .h_max = 60.0, .h_initial = 60.0 };
    const bool forward = !( ends.back() < t0 );
    std::vector< Vec6d > out( at.size() );
    Vec6d x = x0;
    Tdb start = t0;
    for ( std::size_t i = 0; i < ends.size(); ++i )
    {
        const auto f = model.dynamics( std::span< const double >{ p[i] } ).value();
        const auto path = dyn::propagate( f, settings, start, x, ends[i] ).value();
        for ( std::size_t k = 0; k < at.size(); ++k )
        {
            const bool inside =
                forward ? !( at[k] < start ) && !( ends[i] < at[k] ) : !( start < at[k] ) && !( at[k] < ends[i] );
            if ( inside )
            {
                out[k] = path.state( at[k] ).value();
            }
        }
        x = path.end.x;
        start = ends[i];
    }
    return out;
}

// Largest error of the columns of j against those of reference, each relative to the reference column's norm.
double column_error( const Eigen::MatrixXd& j, const Eigen::MatrixXd& reference )
{
    double e = 0.0;
    for ( Eigen::Index c = 0; c < reference.cols(); ++c )
    {
        e = std::max( e, ( j.col( c ) - reference.col( c ) ).norm() / reference.col( c ).norm() );
    }
    return e;
}

// Test 21's arc: half a day in 8 segments, the values of varying(), DOP853 at 1e-13, from leo400().
constexpr int chained_segments = 8;

struct ChainedArc
{
    Tdb t0;
    Tdb t1;
    std::vector< Tdb > boundaries;
    std::vector< Tdb > ends; // the boundaries, then t1
    SegmentValues values;
    Inputs in;
    dyn::SegmentedArc< lunorbit::math::Dynamic, true > arc;
};

ChainedArc chained_arc()
{
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_hours( 12 );
    auto b = boundaries( chained_segments );
    std::vector< Tdb > ends = b;
    ends.push_back( t1 );
    SegmentValues s = varying( chained_segments );
    Inputs in = inputs( model, leo400(), s );
    auto arc =
        dyn::propagate_segments( model, t0, in.t0, in.x0, in.p, b, t1, dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } )
            .value();
    return { .t0 = t0,
             .t1 = t1,
             .boundaries = std::move( b ),
             .ends = std::move( ends ),
             .values = std::move( s ),
             .in = std::move( in ),
             .arc = std::move( arc ) };
}

// The derivative columns of a variable at each of the states.
std::vector< Eigen::MatrixXd > columns(
    const Variables& vars, const std::vector< Vec< Global, 6 > >& states, std::string_view name )
{
    std::vector< Eigen::MatrixXd > out;
    out.reserve( states.size() );
    for ( const auto& state : states )
    {
        out.push_back( vars.at( state, name ).value() );
    }
    return out;
}

// Column c of each of the blocks.
std::vector< Eigen::VectorXd > column( const std::vector< Eigen::MatrixXd >& blocks, Eigen::Index c )
{
    std::vector< Eigen::VectorXd > out;
    out.reserve( blocks.size() );
    for ( const auto& block : blocks )
    {
        out.emplace_back( block.col( c ) );
    }
    return out;
}

// The central differences of run( h ) at the reference's epochs, for an input whose columns there are `cols`, with
// the step that moves the state by about 0.5 km (at most h_max): the truncation error is then ( 0.5 / 7000 )^2 of the
// column, and the rounding of the two runs (1e-8 km, grown along-track) 1e-8 of it.
template< class Run >
std::vector< Vec6d > central( const std::vector< Eigen::VectorXd >& cols, const Run& run, double h_max = 1e30 )
{
    double norm = 0.0;
    for ( const auto& c : cols )
    {
        norm = std::max( norm, c.norm() );
    }
    const double h = std::min( 0.5 / norm, h_max );
    const std::vector< Vec6d > plus = run( h );
    const std::vector< Vec6d > minus = run( -h );
    std::vector< Vec6d > out;
    out.reserve( plus.size() );
    for ( std::size_t k = 0; k < plus.size(); ++k )
    {
        out.emplace_back( ( plus[k] - minus[k] ) / ( 2.0 * h ) );
    }
    return out;
}

// A component's step moves the orbit by at most about 1 km within a segment, ( 1/2 ) h ( 5400 s )^2: a cross-track push
// is mostly undone an orbit later, so its column at t can be small against what the push did on the way.
constexpr double component_step = 1e-7;

// Each column against the largest of its block (x0's positions, x0's velocities, a parameter's segments): a small
// column (a cross-track push mostly undone, the STM's columns of y0 and z0 here, 1 against 150) carries the
// integration's and the differences' errors of the block's scale.
double block_error( const Eigen::VectorXd& col, const Vec6d& fd, const Eigen::MatrixXd& block )
{
    return ( col - fd ).norm() / block.colwise().norm().maxCoeff();
}

Eigen::MatrixXd x0_block( const Eigen::MatrixXd& d, Eigen::Index c )
{
    return c < 3 ? Eigen::MatrixXd{ d.leftCols( 3 ) } : Eigen::MatrixXd{ d.rightCols( 3 ) };
}

// The largest error of the STM's columns at each state against central differences of reference( x0 ).
template< class Reference >
std::vector< double > stm_errors(
    const Variables& vars, const std::vector< Vec< Global, 6 > >& states, const Vec6d& x0, const Reference& reference )
{
    const auto d = columns( vars, states, "x0" );
    std::vector< double > e( states.size(), 0.0 );
    for ( Eigen::Index c = 0; c < 6; ++c )
    {
        const auto fd = central(
            column( d, c ),
            [&]( double h )
            {
                Vec6d y = x0;
                y[c] += h;
                return reference( y );
            } );
        for ( std::size_t k = 0; k < states.size(); ++k )
        {
            e[k] = std::max( e[k], block_error( d[k].col( c ), fd[k], x0_block( d[k], c ) ) );
        }
    }
    return e;
}

} // namespace

TEST_CASE( "Empirical term against an independent formula (spec 0014 test 17)", "[empirical]" )
{
    const dyn::EmpiricalData data{ .parameters = { 0, 1, 2 } };
    const std::array< double, 3 > p{ 3e-9, -2e-9, 5e-10 };
    const std::array< std::pair< Vec3d, Vec3d >, 4 > states{
        orbit_state( earth_radius + 400.0, 0.001, 51.6 ), // LEO
        orbit_state( earth_radius + 500.0, 0.3, 28.5 ),   // eccentric
        orbit_state( earth_radius + 800.0, 0.01, 90.0 ),  // polar
        orbit_state( earth_radius + 700.0, 0.002, 98.2 )
    }; // retrograde (sun-synchronous)
    double e_value = 0.0;
    double e_jacobian = 0.0;
    for ( const auto& [r, v] : states )
    {
        const Vec3d a = dyn::empirical_acceleration( r, v, data, std::span< const double >{ p } );
        const Vec3d ref = reference_acceleration( r, v, p );
        e_value = std::max( e_value, ( a - ref ).norm() / ref.norm() );

        // Through duals with respect to r, v and the components; the value parts bitwise those of double.
        Vec3< D9 > rd;
        Vec3< D9 > vd;
        std::array< D9, 3 > pd{};
        for ( int i = 0; i < 3; ++i )
        {
            const auto k = static_cast< std::size_t >( i );
            rd[i] = D9::variable( r[i], k );
            vd[i] = D9::variable( v[i], 3 + k );
            pd[k] = D9::variable( p[k], 6 + k );
        }
        const Vec3< D9 > ad = dyn::empirical_acceleration( rd, vd, data, std::span< const D9 >{ pd } );
        Eigen::Matrix< double, 3, 9 > jacobian;
        for ( int i = 0; i < 3; ++i )
        {
            CHECK( same_bits( ad[i].v, a[i] ) );
            for ( int c = 0; c < 9; ++c )
            {
                jacobian( i, c ) = ad[i].d[static_cast< std::size_t >( c )];
            }
        }
        // Central differences: the error is ( h / |r| )^2 and ( h / |v| )^2 of truncation, the components enter
        // linearly.
        Eigen::Matrix< double, 3, 9 > fd;
        for ( int c = 0; c < 9; ++c )
        {
            Vec3d rp = r;
            Vec3d rm = r;
            Vec3d vp = v;
            Vec3d vm = v;
            std::array< double, 3 > pp = p;
            std::array< double, 3 > pm = p;
            double h = 0.0;
            if ( c < 3 )
            {
                h = 1e-2;
                rp[c] += h;
                rm[c] -= h;
            }
            else if ( c < 6 )
            {
                h = 1e-5;
                vp[c - 3] += h;
                vm[c - 3] -= h;
            }
            else
            {
                h = 1e-10;
                pp[static_cast< std::size_t >( c - 6 )] += h;
                pm[static_cast< std::size_t >( c - 6 )] -= h;
            }
            fd.col( c ) = ( dyn::empirical_acceleration( rp, vp, data, std::span< const double >{ pp } ) -
                            dyn::empirical_acceleration( rm, vm, data, std::span< const double >{ pm } ) ) /
                          ( 2.0 * h );
        }
        // Each block (r, v, the components) against its norm: some columns are zero (moving r along itself changes
        // no axis).
        for ( Eigen::Index block = 0; block < 3; ++block )
        {
            const auto j = jacobian.middleCols< 3 >( 3 * block );
            const auto f = fd.middleCols< 3 >( 3 * block );
            e_jacobian = std::max( e_jacobian, ( j - f ).norm() / f.norm() );
        }
    }
    UNSCOPED_INFO( "value " << e_value << ", Jacobian " << e_jacobian );
    CHECK( e_value <= 4e-16 );
    CHECK( e_jacobian <= 1e-8 );

    // Through the model: the term alone, its parameters in another order than its components.
    dyn::ModelDescription d;
    d.bodies = { earth() };
    d.parameters = parameters();
    d.dynamics = { .name = "empirical", .center = "Earth", .span = week(), .forces = { all_components() } };
    const auto model = dyn::build( std::move( d ) ).value();
    const auto f = model.dynamics();
    const auto& [r, v] = states[0];
    Vec6d x;
    x << r, v;
    const auto xdot = f( tdb( "2026-01-02T00:00:00 TDB" ), 0.0, x ).value();
    const std::array< double, 3 > nominal{ -1e-9, 3e-9, 2e-9 }; // aR, aT, aN
    const Vec3d a = dyn::empirical_acceleration( r, v, data, std::span< const double >{ nominal } );
    for ( int i = 0; i < 3; ++i )
    {
        CHECK( same_bits( xdot[3 + i], a[i] ) );
    }
}

TEST_CASE(
    "Empirical accelerations once per revolution against the elements' formula (spec 0014 test 26)", "[empirical]" )
{
    // (13a): each component a constant, a cosine and a sine of the argument of latitude u. The reference takes u from
    // the classical elements: the node from the orbit's normal, u = atan2( z / sin i, x cos Omega + y sin Omega ).
    const dyn::EmpiricalData data{ .parameters = { 0, 1, 2 }, .cosine = { 3, 4, 5 }, .sine = { 6, 7, 8 } };
    const std::array< double, 9 > p{ 3e-9, -2e-9, 5e-10, 1e-9, 4e-9, -3e-10, -2e-9, 6e-10, 7e-10 };
    const std::array< std::pair< Vec3d, Vec3d >, 4 > states{ orbit_state( earth_radius + 400.0, 0.001, 51.6 ),
                                                             orbit_state( earth_radius + 500.0, 0.3, 28.5 ),
                                                             orbit_state( earth_radius + 800.0, 0.01, 90.0 ),
                                                             orbit_state( earth_radius + 700.0, 0.002, 98.2 ) };
    double e_value = 0.0;
    double e_jacobian = 0.0;
    for ( const auto& [r, v] : states )
    {
        const Vec3d a = dyn::empirical_acceleration( r, v, data, std::span< const double >{ p } );
        const Vec3d h{ r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0] };
        const double inclination = std::acos( h[2] / h.norm() );
        const double node = std::atan2( h[0], -h[1] );
        const double u =
            std::atan2( r[2] / std::sin( inclination ), r[0] * std::cos( node ) + r[1] * std::sin( node ) );
        std::array< double, 3 > q{};
        for ( std::size_t k = 0; k < 3; ++k )
        {
            q[k] = p[k] + p[3 + k] * std::cos( u ) + p[6 + k] * std::sin( u );
        }
        const Vec3d ref = reference_acceleration( r, v, q );
        e_value = std::max( e_value, ( a - ref ).norm() / ref.norm() );

        // Through duals with respect to r, v: against central differences (the amplitudes enter linearly: their
        // partials are the axes times cos u and sin u, checked by the value at other amplitudes).
        using D6 = lunorbit::math::Dual< double, lunorbit::math::Static< 6 > >;
        Vec3< D6 > rd;
        Vec3< D6 > vd;
        for ( int i = 0; i < 3; ++i )
        {
            rd[i] = D6::variable( r[i], static_cast< std::size_t >( i ) );
            vd[i] = D6::variable( v[i], 3 + static_cast< std::size_t >( i ) );
        }
        const Vec3< D6 > ad = dyn::empirical_acceleration( rd, vd, data, std::span< const double >{ p } );
        for ( int c = 0; c < 6; ++c )
        {
            Vec3d rp = r;
            Vec3d rm = r;
            Vec3d vp = v;
            Vec3d vm = v;
            const double step = c < 3 ? 1e-2 : 1e-5;
            ( c < 3 ? rp : vp )[c % 3] += step;
            ( c < 3 ? rm : vm )[c % 3] -= step;
            const Vec3d fd = ( dyn::empirical_acceleration( rp, vp, data, std::span< const double >{ p } ) -
                               dyn::empirical_acceleration( rm, vm, data, std::span< const double >{ p } ) ) /
                             ( 2.0 * step );
            const double scale = a.norm() / ( c < 3 ? r.norm() : v.norm() );
            for ( int i = 0; i < 3; ++i )
            {
                CHECK( same_bits( ad[i].v, a[i] ) );
                e_jacobian =
                    std::max( e_jacobian, std::abs( ad[i].d[static_cast< std::size_t >( c )] - fd[i] ) / scale );
            }
        }
    }
    UNSCOPED_INFO( "value " << e_value << ", partials " << e_jacobian << " of | a | over | r | or | v |" );
    CHECK( e_value < 1e-13 );
    CHECK( e_jacobian < 1e-8 );
    // Without a periodic component the term is (13)'s, bit for bit.
    const dyn::EmpiricalData constant{ .parameters = { 0, 1, 2 } };
    CHECK( !constant.periodic() );
    CHECK( data.periodic() );
}

TEST_CASE( "Along-track acceleration against Gauss's equation (spec 0014 test 18)", "[empirical]" )
{
    const auto model = []( double a_t )
    {
        dyn::ModelDescription d;
        d.bodies = { earth() };
        d.parameters = { { .name = "aT", .value = a_t } };
        d.dynamics = { .name = "along-track",
                       .center = "Earth",
                       .span = week(),
                       .forces = { dyn::PointMass{ .body = "Earth" },
                                   dyn::Empirical{ .body = "Earth", .along_track = "aT" } } };
        return dyn::build( std::move( d ) ).value();
    };
    const dyn::Dop853Settings settings{ .rtol = 1e-13, .atol = 1e-13 };
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_days( 1 );
    const Vec6d x0 = leo400();
    const double a0 = earth_radius + 400.0;
    const auto semi_major_axis = []( const Vec6d& x )
    { return 1.0 / ( 2.0 / x.head< 3 >().norm() - x.tail< 3 >().squaredNorm() / mu ); };

    // The averaged solution of a' = 2 a_T / n on a circular orbit: a( t ) = ( a0^-1/2 - a_T t / sqrt( mu ) )^-2.
    const double a_t = 1e-9;
    const double t = 86400.0;
    const double expected = 1.0 / std::pow( 1.0 / std::sqrt( a0 ) - a_t * t / std::sqrt( mu ), 2 );
    const auto with = dyn::propagate( model( a_t ).dynamics(), settings, t0, x0, t1 ).value();
    const double change = expected - a0;
    const double error = semi_major_axis( with.end.x ) - expected;
    UNSCOPED_INFO( "change " << change << " km, error " << error << " km" );
    CHECK( change > 0.15 );
    CHECK( std::abs( error ) <= 1e-6 * change );

    const auto without = dyn::propagate( model( 0.0 ).dynamics(), settings, t0, x0, t1 ).value();
    CHECK( std::abs( semi_major_axis( without.end.x ) - a0 ) <= 1e-9 );
}

TEST_CASE( "Segments without an interior boundary (spec 0014 test 19)", "[empirical][segments]" )
{
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_hours( 6 );
    const Tdb mid = t0 + tf::Duration::from_minutes( 137 );
    Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    const auto t0v = vars.add( "t0", 0.0 );
    vars.add( "aT", 3e-9 );
    const auto p = dyn::parameter_values( model, vars ).value();
    const std::vector< std::vector< Global > > one{ p };
    const std::vector< Tdb > none;
    const auto check = [&]( const auto& plain, const auto& segmented )
    {
        REQUIRE( plain );
        REQUIRE( segmented );
        CHECK( segmented->segments() == 1 );
        CHECK( segmented->evaluations() == plain->evaluations() );
        for ( const Tdb& t : { t0, mid, t1 } )
        {
            CHECK( same( segmented->state( t ).value(), plain->state( t ).value() ) );
        }
    };
    const dyn::Options dop853{ .rtol = 1e-13, .atol = 1e-13 };
    const dyn::StormerCowellSettings multistep{};
    check(
        dyn::propagate_boundary( model, t0, x0, p, t1, dop853 ),
        dyn::propagate_segments( model, t0, x0, one, none, t1, dop853 ) );
    check(
        dyn::propagate_boundary( model, t0, t0v, x0, p, t1, dop853 ),
        dyn::propagate_segments( model, t0, t0v, x0, one, none, t1, dop853 ) );
    check(
        dyn::propagate_boundary( model, t0, x0, p, t1, multistep ),
        dyn::propagate_segments( model, t0, x0, one, none, t1, multistep ) );
    check(
        dyn::propagate_boundary( model, t0, t0v, x0, p, t1, multistep ),
        dyn::propagate_segments( model, t0, t0v, x0, one, none, t1, multistep ) );
}

TEST_CASE( "Segments: a piece shorter than the step quantum (spec 0014 test 25)", "[empirical][segments]" )
{
    // A manoeuvre at a boundary, to the 93 ns by which a boundary spaced in TDB and a GPS epoch differed on
    // 2026-10-05 (spec 0019 test 11), left a piece of that length. The piece after it took its first step from that
    // piece, below the step quantum, and DOP853 stopped. It now starts with the step the short piece started with.
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_hours( 3 );
    const Tdb b = t0 + tf::Duration::from_hours( 1 );
    Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    vars.add( "aT", 3e-9 );
    const auto p = dyn::parameter_values( model, vars ).value();
    const dyn::Options dop853{ .rtol = 1e-11, .atol = 1e-11 };
    const std::vector< std::vector< Global > > two{ p, p };
    const std::vector< std::vector< Global > > three{ p, p, p };
    const auto plain = dyn::propagate_segments( model, t0, x0, two, std::vector< Tdb >{ b }, t1, dop853 );
    REQUIRE( plain );
    for ( const std::int64_t ns : { 93LL, 1LL, 2000LL, 400'000LL } )
    {
        const std::vector< Tdb > boundaries{ b, b + tf::Duration::from_nanoseconds( ns ) };
        const auto sliver = dyn::propagate_segments( model, t0, x0, three, boundaries, t1, dop853 );
        INFO( ns << " ns: " << ( sliver ? "" : sliver.error().message ) );
        REQUIRE( sliver );
        const Vec6d difference = values( sliver->state( t1 ).value() ) - values( plain->state( t1 ).value() );
        CHECK( difference.head< 3 >().norm() < 1e-9 ); // a micrometre
        // The short piece costs a few evaluations, not a restart from tiny steps.
        CHECK( sliver->evaluations() < plain->evaluations() + 60 );
    }
}

TEST_CASE( "Segments with equal values (spec 0014 test 20)", "[empirical][segments]" )
{
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_days( 1 );
    const auto boundaries = lunorbit_unity_id::boundaries();
    const dyn::Options options{ .rtol = 1e-13, .atol = 1e-13 };
    const Inputs in = inputs( model, leo400(), equal() );
    const auto arc = dyn::propagate_segments( model, t0, in.x0, in.p, boundaries, t1, options ).value();
    CHECK( arc.segments() == static_cast< std::size_t >( day_segments ) );

    Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    vars.add( "Cd", 2.2 );
    vars.add( "aR", -1e-9 );
    vars.add( "aT", 3e-9 );
    vars.add( "aN", 2e-9 );
    const auto plain =
        dyn::propagate_boundary( model, t0, x0, dyn::parameter_values( model, vars ).value(), t1, options ).value();
    UNSCOPED_INFO(
        "evaluations: " << arc.evaluations() << " in " << day_segments << " segments, " << plain.evaluations()
                        << " in one" );

    double e_state = 0.0;
    double e_columns = 0.0;
    for ( const Tdb& t : { t0 + tf::Duration::from_minutes( 500 ), t1 } )
    {
        const auto xs = arc.state( t ).value();
        const auto xp = plain.state( t ).value();
        e_state = std::max( e_state, ( values( xs ) - values( xp ) ).head< 3 >().norm() );
        for ( const char* name : { "x0", "Cd" } )
        {
            e_columns =
                std::max( e_columns, column_error( in.vars.at( xs, name ).value(), vars.at( xp, name ).value() ) );
        }
        // A parameter's columns over all segments add up to its column in the plain arc.
        for ( const char* name : { "aR", "aT", "aN" } )
        {
            const Eigen::MatrixXd sum = in.vars.at( xs, name ).value().rowwise().sum();
            e_columns = std::max( e_columns, column_error( sum, vars.at( xp, name ).value() ) );
        }
    }
    UNSCOPED_INFO( "state " << e_state << " km, columns " << e_columns );
    CHECK( e_state <= 1e-7 );
    CHECK( e_columns <= 1e-7 );
}

TEST_CASE( "Chained partials against central differences (spec 0014 test 21)", "[empirical][segments]" )
{
    const auto& model = leo_model();
    const ChainedArc c = chained_arc();
    const Vec6d x0 = leo400();

    // In segment 3 and at the end; the reference gives both from one run.
    const std::vector< Tdb > at{ c.t0 + tf::Duration::from_minutes( 300 ), c.t1 };
    std::vector< Vec< Global, 6 > > x;
    std::vector< std::size_t > segment;
    for ( const Tdb& t : at )
    {
        x.push_back( c.arc.state( t ).value() );
        segment.push_back( c.arc.segment( t ).value() );
    }
    CHECK( segment == std::vector< std::size_t >{ 3, 7 } );
    const auto values_p = plain_values( c.values );
    const auto reference = [&]( const Tdb& start, const Vec6d& state, const std::vector< std::vector< double > >& p )
    { return chained( model, start, state, p, c.ends, at ); };
    const auto nominal = reference( c.t0, x0, values_p );
    double e_reference = 0.0;
    for ( std::size_t k = 0; k < at.size(); ++k )
    {
        e_reference = std::max( e_reference, ( nominal[k] - values( x[k] ) ).head< 3 >().norm() );
    }

    // x0: the STM.
    const auto e_x0 = stm_errors( c.in.vars, x, x0, [&]( const Vec6d& y ) { return reference( c.t0, y, values_p ); } );
    // Cd, one value for the arc.
    const auto d_cd = columns( c.in.vars, x, "Cd" );
    const auto fd_cd = central(
        column( d_cd, 0 ), [&]( double h ) { return reference( c.t0, x0, plain_values( c.values, 2.2 + h ) ); } );
    // t0 moves by 0.25 s; x0 and the boundaries stay.
    const auto h_t0 = tf::Duration::from_milliseconds( 250 );
    const auto plus = reference( c.t0 + h_t0, x0, values_p );
    const auto minus = reference( c.t0 - h_t0, x0, values_p );
    // The components of the first, the middle and the last segment, and of the segment of the first epoch. A segment
    // after an epoch changes nothing there: its columns and differences are zero.
    std::vector< double > e_components( at.size(), 0.0 );
    for ( const std::string_view name : { "aR", "aT", "aN" } )
    {
        const auto d = columns( c.in.vars, x, name );
        for ( const std::size_t j : { std::size_t{ 0 }, std::size_t{ 3 }, std::size_t{ 5 }, std::size_t{ 7 } } )
        {
            const auto fd = central(
                column( d, static_cast< Eigen::Index >( j ) ), [&]( double h )
                { return reference( c.t0, x0, with_component( c.values, name, j, h ) ); }, component_step );
            for ( std::size_t k = 0; k < at.size(); ++k )
            {
                if ( j > segment[k] )
                {
                    CHECK( fd[k].isZero( 0.0 ) );
                    continue;
                }
                const Eigen::MatrixXd own = d[k].leftCols( static_cast< Eigen::Index >( segment[k] ) + 1 );
                e_components[k] = std::max(
                    e_components[k], block_error( d[k].col( static_cast< Eigen::Index >( j ) ), fd[k], own ) );
            }
        }
        for ( std::size_t k = 0; k < at.size(); ++k )
        {
            CHECK( d[k].rightCols( chained_segments - static_cast< Eigen::Index >( segment[k] ) - 1 ).isZero( 0.0 ) );
        }
    }
    double e_cd = 0.0;
    double e_t0 = 0.0;
    for ( std::size_t k = 0; k < at.size(); ++k )
    {
        e_cd = std::max( e_cd, column_error( d_cd[k], fd_cd[k] ) );
        e_t0 =
            std::max( e_t0, column_error( c.in.vars.at( x[k], "t0" ).value(), Vec6d{ ( plus[k] - minus[k] ) / 0.5 } ) );
    }
    UNSCOPED_INFO(
        "x0 " << std::ranges::max( e_x0 ) << ", Cd " << e_cd << ", components " << std::ranges::max( e_components )
              << ", t0 " << e_t0 << "; the reference " << e_reference << " km from the segmented arc" );
    CHECK( e_reference <= 1e-7 );
    CHECK( std::ranges::max( e_x0 ) <= 1e-6 );
    CHECK( e_cd <= 1e-6 );
    CHECK( std::ranges::max( e_components ) <= 1e-6 );
    CHECK( e_t0 <= 1e-6 );
}

TEST_CASE( "Chained partials backwards against central differences (spec 0014 test 21)", "[empirical][segments]" )
{
    // From the end state of test 21's arc back to its start, the segments in reverse order: x0 and the components of
    // segment 3.
    const auto& model = leo_model();
    const ChainedArc c = chained_arc();
    const Vec6d x0 = leo400();
    const Vec6d x1 = values( c.arc.state( c.t1 ).value() );
    const std::vector< Tdb > back_boundaries( c.boundaries.rbegin(), c.boundaries.rend() );
    std::vector< Tdb > back_ends = back_boundaries;
    back_ends.push_back( c.t0 );
    SegmentValues back = c.values;
    std::ranges::reverse( back.radial );
    std::ranges::reverse( back.along_track );
    std::ranges::reverse( back.cross_track );
    const Inputs in = inputs( model, x1, back );
    const auto arc = dyn::propagate_segments(
                         model, c.t1, in.x0, in.p, back_boundaries, c.t0, dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } )
                         .value();
    const std::vector< Vec< Global, 6 > > xb{ arc.state( c.t0 ).value() };
    CHECK( ( values( xb[0] ) - x0 ).head< 3 >().norm() <= 1e-7 );
    const auto values_b = plain_values( back );
    const std::vector< Tdb > at{ c.t0 };
    const auto reference = [&]( const Vec6d& state, const std::vector< std::vector< double > >& p )
    { return chained( model, c.t1, state, p, back_ends, at ); };
    const double e_x0 = stm_errors( in.vars, xb, x1, [&]( const Vec6d& y ) { return reference( y, values_b ); } )[0];
    double e_components = 0.0;
    for ( const std::string_view name : { "aR", "aT", "aN" } )
    {
        const auto d = columns( in.vars, xb, name );
        const auto fd = central(
            column( d, 3 ), [&]( double h ) { return reference( x1, with_component( back, name, 3, h ) ); },
            component_step );
        e_components = std::max( e_components, block_error( d[0].col( 3 ), fd[0], d[0] ) );
    }
    UNSCOPED_INFO( "backwards: x0 " << e_x0 << ", components of segment 3 " << e_components );
    CHECK( e_x0 <= 1e-6 );
    CHECK( e_components <= 1e-6 );
}

TEST_CASE( "Stormer-Cowell with segments (spec 0014 test 22)", "[empirical][segments][stormer_cowell]" )
{
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_days( 1 );
    const auto boundaries = lunorbit_unity_id::boundaries();
    const Inputs in = inputs( model, leo400(), varying() );
    const auto multistep =
        dyn::propagate_segments( model, t0, in.x0, in.p, boundaries, t1, dyn::StormerCowellSettings{} ).value();
    const auto dop853 =
        dyn::propagate_segments( model, t0, in.x0, in.p, boundaries, t1, dyn::Options{ .rtol = 1e-13, .atol = 1e-13 } )
            .value();
    CHECK( multistep.first.stormer_cowell() );
    CHECK( multistep.rest.size() == static_cast< std::size_t >( day_segments - 1 ) );
    CHECK( std::ranges::all_of( multistep.rest, []( const auto& piece ) { return piece.stormer_cowell(); } ) );
    // The cost of the restarts: the same arc in one piece, with the first segment's values.
    const std::vector< std::vector< Global > > first{ in.p[0] };
    const auto one =
        dyn::propagate_segments( model, t0, in.x0, first, std::vector< Tdb >{}, t1, dyn::StormerCowellSettings{} )
            .value();
    UNSCOPED_INFO(
        "evaluations: Stormer-Cowell " << multistep.evaluations() << " (" << one.evaluations()
                                       << " in one piece), DOP853 " << dop853.evaluations() );

    double e_state = 0.0;
    double e_columns = 0.0;
    for ( const Tdb& t : { t0 + tf::Duration::from_minutes( 500 ), t1 } )
    {
        const auto xs = multistep.state( t ).value();
        const auto xd = dop853.state( t ).value();
        e_state = std::max( e_state, ( values( xs ) - values( xd ) ).head< 3 >().norm() );
        const std::size_t segment = dop853.segment( t ).value();
        for ( const char* name : { "x0", "Cd" } )
        {
            e_columns =
                std::max( e_columns, column_error( in.vars.at( xs, name ).value(), in.vars.at( xd, name ).value() ) );
        }
        for ( const char* name : { "aR", "aT", "aN" } )
        {
            const auto n = static_cast< Eigen::Index >( segment + 1 ); // the later columns are zero
            e_columns = std::max(
                e_columns,
                column_error(
                    in.vars.at( xs, name ).value().leftCols( n ), in.vars.at( xd, name ).value().leftCols( n ) ) );
        }
    }
    UNSCOPED_INFO( "state " << e_state << " km, columns " << e_columns );
    CHECK( e_state <= 1e-6 );
    CHECK( e_columns <= 1e-8 );
}

TEST_CASE( "Empirical accelerations in files, and errors (spec 0014 test 23)", "[empirical][segments][model_config]" )
{
    const std::string yaml = R"(schema_version: 1
bodies:
  - name: Earth
    naif_id: 399
    gm: 398600.4415 km^3/s^2
parameters:
  - name: aT
    value: 0
  - name: aN
    value: 0
dynamics:
  center: Earth
  forces:
    - type: point_mass
      body: Earth
    - type: empirical
      body: Earth
      along_track: aT
      cross_track: aN
)";
    const auto d = dyn::read_model( yaml, "empirical.yaml" );
    REQUIRE( d );
    const auto& e = std::get< dyn::Empirical >( d->dynamics.forces[1] );
    CHECK( e.body == "Earth" );
    CHECK( e.radial.empty() );
    CHECK( e.along_track == "aT" );
    CHECK( e.cross_track == "aN" );
    const auto again = dyn::read_model( dyn::write_model( *d ) );
    REQUIRE( again );
    CHECK( dyn::write_model( *again ) == dyn::write_model( *d ) );
    CHECK( lunorbit::config::same( *again, *d ) );

    // Build errors name their path.
    const auto error = []( const dyn::ModelDescription& m ) { return dyn::build( m ).error(); };
    dyn::ModelDescription base;
    base.bodies = { earth(), { .name = "Moon", .naif_id = 301, .gm = 4902.800066 } };
    base.parameters = parameters();
    base.dynamics = { .center = "Earth", .span = week(), .forces = { all_components() } };
    REQUIRE( dyn::build( base ) );
    {
        auto m = base;
        std::get< dyn::Empirical >( m.dynamics.forces[0] ).body = "Moon";
        const auto err = error( m );
        CHECK( err.path == "dynamics.forces[0].body" );
        CHECK( err.message == "empirical body 'Moon' is not the centre 'Earth'" );
    }
    {
        auto m = base;
        m.dynamics.forces[0] = dyn::Empirical{ .body = "Earth" };
        const auto err = error( m );
        CHECK( err.path == "dynamics.forces[0]" );
        CHECK(
            err.message ==
            "empirical needs at least one of radial, along_track and cross_track, or of their _cos and _sin" );
    }
    {
        auto m = base;
        std::get< dyn::Empirical >( m.dynamics.forces[0] ).along_track = "aX";
        const auto err = error( m );
        CHECK( err.path == "dynamics.forces[0].along_track" );
        CHECK( err.message == "unknown parameter 'aX'" );
    }

    // Segments.
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_hours( 3 );
    const Tdb b1 = t0 + tf::Duration::from_hours( 1 );
    const Tdb b2 = t0 + tf::Duration::from_hours( 2 );
    Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    vars.add( "aT", std::vector< double >{ 1e-9, 2e-9, 3e-9 } );
    const auto p = dyn::segment_parameter_values( model, vars, 3 ).value();
    CHECK( p.size() == 3 );
    CHECK( p[1][3].v == 2e-9 ); // aT is parameter 3
    CHECK( p[2][1].v == 2.2 );  // Cd at its nominal value
    const auto segments_error = [&]( std::vector< Tdb > boundaries, std::size_t count, const Tdb& end )
    {
        const std::vector< std::vector< Global > > values(
            p.begin(), p.begin() + static_cast< std::ptrdiff_t >( count ) );
        const auto arc = dyn::propagate_segments( model, t0, x0, values, boundaries, end );
        REQUIRE( !arc );
        CHECK( arc.error().component == "dynamics.segments" );
        return arc.error().message;
    };
    CHECK( segments_error( { b1, b2 }, 2, t1 ) == "2 parameter value vectors for 3 segments" );
    CHECK(
        segments_error( { b2, b1 }, 3, t1 ) == "boundary 1 at 2026-01-02T01:00:00.000000000 TDB is not after "
                                               "2026-01-02T02:00:00.000000000 TDB in the direction of propagation" );
    CHECK(
        segments_error( { t0, b2 }, 3, t1 ) == "boundary 0 at 2026-01-02T00:00:00.000000000 TDB is not after "
                                               "2026-01-02T00:00:00.000000000 TDB in the direction of propagation" );
    CHECK(
        segments_error( { b1, t1 }, 3, t1 ) == "the last boundary 2026-01-02T03:00:00.000000000 TDB is not before the "
                                               "arc end 2026-01-02T03:00:00.000000000 TDB" );
    CHECK(
        segments_error( { b1, b2 }, 3, t0 - tf::Duration::from_hours( 1 ) ) ==
        "boundary 0 at 2026-01-02T01:00:00.000000000 TDB is not after 2026-01-02T00:00:00.000000000 TDB in the "
        "direction of propagation" );
    const auto wrong = dyn::segment_parameter_values( model, vars, 4 );
    REQUIRE( !wrong );
    CHECK( wrong.error().message == "variable 'aT' has 3 columns: 1, or one per segment (4)" );
    CHECK( !dyn::segment_parameter_values( model, vars, 0 ) );
    // An arc that leaves the model's span names its segment.
    const Tdb end = week().end;
    const auto outside = dyn::propagate_segments(
        model, end - tf::Duration::from_hours( 3 ), x0, p,
        std::vector< Tdb >{ end - tf::Duration::from_hours( 2 ), end - tf::Duration::from_hours( 1 ) },
        end + tf::Duration::from_hours( 1 ) );
    REQUIRE( !outside );
    CHECK( outside.error().message.starts_with( "segment 2: " ) );
}

// --- Impulsive manoeuvres (spec 0019, increment 1) -------------------------------------------------------------------

namespace
{

// chained() with an impulse dv at boundary `jump` (the end of segment `jump`): in the RTN axes of the state before
// it, or in ICRF.
std::vector< Vec6d > chained_with_impulse(
    const dyn::Model& model, const Tdb& t0, const Vec6d& x0, const std::vector< std::vector< double > >& p,
    const std::vector< Tdb >& ends, const std::vector< Tdb >& at, std::size_t jump, const Vec3d& dv, bool rtn )
{
    const dyn::Dop853Settings settings{ .rtol = 1.0, .atol = 1.0, .h_max = 60.0, .h_initial = 60.0 };
    std::vector< Vec6d > out( at.size() );
    Vec6d x = x0;
    Tdb start = t0;
    for ( std::size_t i = 0; i < ends.size(); ++i )
    {
        const auto f = model.dynamics( std::span< const double >{ p[i] } ).value();
        const auto path = dyn::propagate( f, settings, start, x, ends[i] ).value();
        for ( std::size_t k = 0; k < at.size(); ++k )
        {
            // A boundary epoch belongs to the segment that ends there (the state before a jump), as in the arc.
            const bool inside = ( i == 0 ? !( at[k] < start ) : start < at[k] ) && !( ends[i] < at[k] );
            if ( inside )
            {
                out[k] = path.state( at[k] ).value();
            }
        }
        x = path.end.x;
        if ( i == jump )
        {
            Vec3d d = dv;
            if ( rtn )
            {
                const auto axes = dyn::rtn_axes( Vec3d{ x.head< 3 >() }, Vec3d{ x.tail< 3 >() } ).axes;
                d = axes[0] * dv[0] + axes[1] * dv[1] + axes[2] * dv[2];
            }
            x.tail< 3 >() += d;
        }
        start = ends[i];
    }
    return out;
}

// The same fixed 60 s steps as chained_with_impulse, for the arcs of the impulse tests.
dyn::Options fixed_steps()
{
    return { .rtol = 1.0, .atol = 1.0, .h_max = 60.0, .h_initial = 60.0 };
}

} // namespace

TEST_CASE( "Impulsive manoeuvre: the jump's value against two arcs by hand (spec 0019 test 1)", "[empirical][impulse]" )
{
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_hours( 6 );
    const auto b = boundaries( 4 ); // 3 boundaries, segments of 90 minutes
    std::vector< Tdb > ends = b;
    ends.push_back( t1 );
    const SegmentValues s = varying( 4 );
    const Vec3d dv{ 2e-5, -5e-5, 1e-5 }; // km/s
    const std::vector< Tdb > at{ t0 + tf::Duration::from_hours( 1 ), b[1], t0 + tf::Duration::from_hours( 5 ), t1 };
    for ( const bool rtn : { true, false } )
    {
        Inputs in = inputs( model, leo400(), s );
        const auto dvv = in.vars.add( "dv", dv );
        const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > impulses{
            { .boundary = 1, .delta_v = dvv, .rtn = rtn }
        };
        const auto arc = dyn::propagate_segments( model, t0, in.x0, in.p, b, t1, fixed_steps(), impulses ).value();
        const auto by_hand = chained_with_impulse( model, t0, leo400(), plain_values( s ), ends, at, 1, dv, rtn );
        for ( std::size_t k = 0; k < at.size(); ++k )
        {
            const Vec6d x = values( arc.state( at[k] ).value() );
            CHECK( ( x - by_hand[k] ).cwiseAbs().maxCoeff() < 1e-12 * ( 1.0 + by_hand[k].cwiseAbs().maxCoeff() ) );
        }
        // At the boundary itself the arc gives the state before the jump (the segment that ends there).
        const Vec6d before = values( arc.state( b[1] ).value() );
        const Vec6d after = values( arc.rest[1].state( b[1] ).value() );
        CHECK( ( after.tail< 3 >() - before.tail< 3 >() ).norm() > 0.9 * dv.norm() );
        CHECK( ( after.head< 3 >() - before.head< 3 >() ).norm() == 0.0 );
    }
    // Stormer-Cowell: the same jump, the end state within a micrometre of DOP853 at 1e-13.
    {
        Inputs in = inputs( model, leo400(), s );
        const auto dvv = in.vars.add( "dv", dv );
        const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > impulses{ { .boundary = 1, .delta_v = dvv } };
        const auto fine = dyn::propagate_segments(
                              model, t0, in.x0, in.p, b, t1, dyn::Options{ .rtol = 1e-13, .atol = 1e-13 }, impulses )
                              .value();
        const auto sc = dyn::propagate_segments(
                            model, t0, in.x0, in.p, b, t1, dyn::StormerCowellSettings{ .step = 30.0 }, impulses )
                            .value();
        CHECK( ( values( fine.state( t1 ).value() ) - values( sc.state( t1 ).value() ) ).head< 3 >().norm() < 1e-8 );
    }
    // Two impulses.
    {
        Inputs in = inputs( model, leo400(), s );
        const auto first = in.vars.add( "dv0", dv );
        const auto second = in.vars.add( "dv2", Vec3d{ 0.0, 1e-5, 0.0 } );
        const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > impulses{ { .boundary = 0, .delta_v = first },
                                                                               { .boundary = 2, .delta_v = second } };
        const auto arc = dyn::propagate_segments( model, t0, in.x0, in.p, b, t1, fixed_steps(), impulses ).value();
        // By hand, impulse by impulse.
        std::vector< Vec6d > x =
            chained_with_impulse( model, t0, leo400(), plain_values( s ), ends, { b[1] }, 0, dv, true );
        const auto all = plain_values( s );
        const std::vector< std::vector< double > > rest( all.begin() + 1, all.end() );
        const std::vector< Tdb > rest_ends( ends.begin() + 1, ends.end() );
        const auto end = chained_with_impulse(
            model, b[0], values( arc.rest[0].state( b[0] ).value() ), rest, rest_ends, { t1 }, 1,
            Vec3d{ 0.0, 1e-5, 0.0 }, true );
        CHECK( ( values( arc.state( t1 ).value() ) - end[0] ).cwiseAbs().maxCoeff() < 1e-12 * 7000.0 );
        CHECK( ( values( arc.state( b[1] ).value() ) - x[0] ).cwiseAbs().maxCoeff() < 1e-12 * 7000.0 );
    }
}

TEST_CASE( "Impulsive manoeuvre: the partials against central differences (spec 0019 test 2)", "[empirical][impulse]" )
{
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_hours( 6 );
    const auto b = boundaries( 4 );
    std::vector< Tdb > ends = b;
    ends.push_back( t1 );
    const SegmentValues s = varying( 4 );
    const Vec3d dv{ 2e-5, -5e-5, 1e-5 };
    Inputs in = inputs( model, leo400(), s );
    const auto dvv = in.vars.add( "dv", dv );
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > impulses{ { .boundary = 1, .delta_v = dvv } };
    const auto arc = dyn::propagate_segments( model, t0, in.x0, in.p, b, t1, fixed_steps(), impulses ).value();
    const std::vector< Tdb > at{ t0 + tf::Duration::from_hours( 1 ), t0 + tf::Duration::from_hours( 4 ), t1 };
    std::vector< Vec< Global, 6 > > states;
    states.reserve( at.size() );
    for ( const Tdb& t : at )
    {
        states.push_back( arc.state( t ).value() );
    }
    // dv: zero before the impulse; after it, against central differences with h = 2e-5 km/s (the response is linear
    // in dv; a smaller step is round-off limited, 7e-6 relative at 1e-7).
    const auto j_dv = columns( in.vars, states, "dv" );
    CHECK( j_dv[0].norm() == 0.0 );
    for ( int c = 0; c < 3; ++c )
    {
        const double h = 2e-5;
        Vec3d plus = dv;
        Vec3d minus = dv;
        plus[c] += h;
        minus[c] -= h;
        const auto a = chained_with_impulse( model, t0, leo400(), plain_values( s ), ends, at, 1, plus, true );
        const auto m = chained_with_impulse( model, t0, leo400(), plain_values( s ), ends, at, 1, minus, true );
        for ( std::size_t k = 1; k < at.size(); ++k )
        {
            const Eigen::VectorXd difference = ( a[k] - m[k] ) / ( 2.0 * h );
            CHECK( ( j_dv[k].col( c ) - difference ).norm() < 1e-7 * difference.norm() );
        }
    }
    // x0 and Cd through the jump (the RTN axes depend on the state).
    const auto j_x0 = columns( in.vars, states, "x0" );
    for ( int c = 0; c < 6; ++c )
    {
        const double h = c < 3 ? 1e-3 : 1e-6;
        Vec6d plus = leo400();
        Vec6d minus = leo400();
        plus[c] += h;
        minus[c] -= h;
        const auto a = chained_with_impulse( model, t0, plus, plain_values( s ), ends, at, 1, dv, true );
        const auto m = chained_with_impulse( model, t0, minus, plain_values( s ), ends, at, 1, dv, true );
        const Eigen::VectorXd difference = ( a[2] - m[2] ) / ( 2.0 * h );
        CHECK( ( j_x0[2].col( c ) - difference ).norm() < 1e-6 * difference.norm() );
    }
    const auto j_cd = columns( in.vars, states, "Cd" );
    const auto a = chained_with_impulse( model, t0, leo400(), plain_values( s, 2.2 + 1e-3 ), ends, at, 1, dv, true );
    const auto m = chained_with_impulse( model, t0, leo400(), plain_values( s, 2.2 - 1e-3 ), ends, at, 1, dv, true );
    const Eigen::VectorXd difference = ( a[2] - m[2] ) / 2e-3;
    CHECK( ( j_cd[2].col( 0 ) - difference ).norm() < 1e-6 * difference.norm() );
}

TEST_CASE( "Impulsive manoeuvre: errors (spec 0019 test 3)", "[empirical][impulse]" )
{
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_hours( 6 );
    const auto b = boundaries( 4 );
    Inputs in = inputs( model, leo400(), varying( 4 ) );
    const auto dvv = in.vars.add( "dv", Vec3d{ 1e-5, 0.0, 0.0 } );
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > past{ { .boundary = 3, .delta_v = dvv } };
    CHECK_FALSE( dyn::propagate_segments( model, t0, in.x0, in.p, b, t1, fixed_steps(), past ) );
    const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > twice{ { .boundary = 1, .delta_v = dvv },
                                                                        { .boundary = 1, .delta_v = dvv } };
    CHECK_FALSE( dyn::propagate_segments( model, t0, in.x0, in.p, b, t1, fixed_steps(), twice ) );
}

TEST_CASE( "A parameter's own steps in the segments (spec 0015 test 16)", "[empirical][segments][steps]" )
{
    const auto& model = leo_model();
    const Tdb t0 = day_start();
    const Tdb t1 = t0 + tf::Duration::from_hours( 6 );
    std::vector< Tdb > half_hours;
    for ( int k = 1; k < 12; ++k )
    {
        half_hours.push_back( t0 + tf::Duration::from_minutes( 30 * k ) );
    }
    // Two-hour steps: three values of four segments each.
    const auto two_hours = dyn::steps_of_segments( t0, half_hours, t1, 7200.0 );
    CHECK( two_hours == std::vector< std::size_t >{ 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2 } );
    // 100 minutes, not a multiple of the segments: a step begins at a segment boundary, the one whose segment's
    // middle is the first inside it.
    CHECK(
        dyn::steps_of_segments( t0, half_hours, t1, 6000.0 ) ==
        std::vector< std::size_t >{ 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 3, 3 } );
    // A step no longer than the segments: a value per segment.
    CHECK( dyn::steps_of_segments( t0, half_hours, t1, 600.0 ).back() == 11 );
    // Steps that hold no segment's middle are left out: segments of 1, 4 and 1 hours with a one-hour step.
    const std::vector< Tdb > uneven{ t0 + tf::Duration::from_hours( 1 ), t0 + tf::Duration::from_hours( 5 ) };
    CHECK( dyn::steps_of_segments( t0, uneven, t1, 3600.0 ) == std::vector< std::size_t >{ 0, 1, 2 } );

    // The values in the segments, and the arc against the same values written per segment.
    Variables vars;
    const auto x0 = vars.add( "x0", leo400() );
    vars.add( "Cd", std::vector< double >{ 2.0, 2.4, 2.8 } );
    const std::vector< dyn::ParameterSteps > steps{ { .name = "Cd", .of_segment = two_hours } };
    const auto p = dyn::segment_parameter_values( model, vars, 12, steps ).value();
    CHECK( p[3][1].v == 2.0 ); // Cd is parameter 1
    CHECK( p[4][1].v == 2.4 );
    CHECK( p[11][1].v == 2.8 );
    const auto arc = dyn::propagate_segments( model, t0, x0, p, half_hours, t1, fixed_steps() ).value();
    Variables plain;
    const auto x0_plain = plain.add( "x0", leo400() );
    std::vector< double > per_segment;
    per_segment.reserve( two_hours.size() );
    for ( const std::size_t step : two_hours )
    {
        per_segment.push_back( 2.0 + 0.4 * static_cast< double >( step ) );
    }
    plain.add( "Cd", per_segment );
    const auto p_plain = dyn::segment_parameter_values( model, plain, 12 ).value();
    const auto arc_plain =
        dyn::propagate_segments( model, t0, x0_plain, p_plain, half_hours, t1, fixed_steps() ).value();
    const auto end = arc.state( t1 ).value();
    const auto end_plain = arc_plain.state( t1 ).value();
    CHECK( lunorbit::math::values( end ) == lunorbit::math::values( end_plain ) ); // bit for bit
    // A step's column is the sum of its segments' columns.
    const Eigen::MatrixXd by_step = vars.at( end, "Cd" ).value();
    const Eigen::MatrixXd by_segment = plain.at( end_plain, "Cd" ).value();
    REQUIRE( by_step.cols() == 3 );
    REQUIRE( by_segment.cols() == 12 );
    for ( Eigen::Index j = 0; j < 3; ++j )
    {
        const Eigen::VectorXd sum = by_segment.middleCols( 4 * j, 4 ).rowwise().sum();
        CHECK( ( by_step.col( j ) - sum ).norm() <= 1e-12 * sum.norm() );
    }

    // A variable with another number of columns than its steps name.
    Variables wrong;
    wrong.add( "x0", leo400() );
    wrong.add( "Cd", std::vector< double >{ 2.0, 2.4 } );
    const auto refused = dyn::segment_parameter_values( model, wrong, 12, steps );
    REQUIRE( !refused );
    CHECK(
        refused.error().message == "variable 'Cd' has 2 columns and its steps name 3 values for 12 segments (of 12)" );
}

} // namespace lunorbit_unity_id
