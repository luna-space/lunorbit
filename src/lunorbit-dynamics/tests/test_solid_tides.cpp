// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Solid Earth tides (spec 0016, tests 1 to 5): the coefficient changes of Steps 1-3 and the pole tide, and the
// acceleration, against the independent oracle (oracle/independent/gen_tides_reference.py); IERS's worked example for
// K1; the derivative boundary against central differences; the model layer.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <map>
#include <numbers>
#include <span>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <unistd.h>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/dynamics/solid_tides.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit_unity_id
{

namespace
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;
using lunorbit::Vec3;
using lunorbit::Vec3d;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using D4 = lunorbit::math::Dual< double, lunorbit::math::Static< 4 > >;

Tdb tdb( const char* text )
{
    return tf::parse_epoch< tf::TimeScale::TDB >( text ).value();
}

// A TDB epoch from dyadic seconds since 2000-01-01T00:00:00 TDB (exact).
Tdb at( double seconds )
{
    return tdb( "2000-01-01T00:00:00 TDB" ) + tf::Duration::nearest( seconds ).value();
}

dyn::ModelDescription description( const std::string& tag )
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    const bool y2016 = tag == "2016";
    dyn::ModelDescription d;
    d.ephemerides = { LUNORBIT_DE432S_PATH };
    d.bodies = { { .name = "Earth", .naif_id = 399, .gm = 398600.4415, .radius = 6378.1363 },
                 { .name = "Moon", .naif_id = 301, .gm = 4902.800066 },
                 { .name = "Sun", .naif_id = 10, .gm = 132712440041.93938 } };
    d.earth_orientation =
        dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                   tables + "/tab5.2d.txt" },
                                          .eop = y2016 ? LUNORBIT_EOP_2016_PATH : LUNORBIT_EOP_2026_PATH };
    d.dynamics = {
        .name = "tides",
        .center = "Earth",
        .span = dyn::SpanDescription{ .start = tdb( y2016 ? "2016-11-12T00:00:00 TDB" : "2025-10-10T00:00:00 TDB" ),
                                      .end = tdb( y2016 ? "2017-02-12T00:00:00 TDB" : "2026-04-25T00:00:00 TDB" ) },
        .forces = { dyn::SolidTides{ .body = "Earth", .bodies = { "Moon", "Sun" } } }
    };
    return d;
}

// The solid tides alone (the Earth without a field: its gm and radius, tide-free), over an EOP excerpt.
const dyn::Model& model( const std::string& tag )
{
    static const dyn::Model m2016 = dyn::build( description( "2016" ) ).value();
    static const dyn::Model m2026 = dyn::build( description( "2026" ) ).value();
    return tag == "2016" ? m2016 : m2026;
}

struct Reference
{
    double perm{ 0.0 };
    // ( tag, seconds, part ) -> ( n, m ) -> { C, S }
    std::map<
        std::tuple< std::string, double, std::string >, std::map< std::pair< int, int >, std::array< double, 2 > > >
        coef;
    struct Acc
    {
        std::string tag;
        double seconds{ 0.0 };
        Vec3d r{ Vec3d::Zero() };
        Vec3d a{ Vec3d::Zero() };
    };
    std::vector< Acc > acc;
};

const Reference& reference()
{
    static const Reference ref = []
    {
        Reference out;
        std::ifstream in( LUNORBIT_TIDES_REFERENCE_PATH );
        std::string line;
        while ( std::getline( in, line ) )
        {
            std::istringstream f( line );
            std::string kind;
            f >> kind;
            if ( kind == "perm" )
            {
                f >> out.perm;
            }
            else if ( kind == "coef" )
            {
                std::string tag;
                std::string part;
                double seconds = 0.0;
                int n = 0;
                int m = 0;
                double c = 0.0;
                double s = 0.0;
                f >> tag >> seconds >> part >> n >> m >> c >> s;
                out.coef[{ tag, seconds, part }][{ n, m }] = { c, s };
            }
            else if ( kind == "acc" )
            {
                Reference::Acc a;
                f >> a.tag >> a.seconds >> a.r[0] >> a.r[1] >> a.r[2] >> a.a[0] >> a.a[1] >> a.a[2];
                out.acc.push_back( a );
            }
        }
        return out;
    }();
    return ref;
}

// The coefficient changes from the model's inputs at t (the tide-raising bodies through the model's pairs and
// rotation, the sidereal values from its table) with the term's data changed by `change`.
template< class Change >
dyn::TideCoefficients< double > coefficients( const dyn::ModelView& view, const Tdb& t, Change change )
{
    const auto s = dyn::detail::model_impl::pair_positions< double >( view, t, 0.0 ).value();
    const auto rot = tf::itrf_to_icrf( view.earth_orientation, t ).value();
    dyn::TideData d = view.terms[0].tides;
    change( d );
    std::array< Vec3d, dyn::max_tide_bodies > bodies{};
    for ( std::size_t j = 0; j < 2; ++j )
    {
        bodies[j] = rot.r.transpose() * s[static_cast< std::size_t >( d.pairs[j] )];
    }
    const auto earth = tf::sidereal_values( view.earth_orientation, t, 0.0 ).value();
    return dyn::tide_coefficients< double >( d, bodies, earth );
}

} // namespace

TEST_CASE( "Solid tides: coefficient changes against the oracle (spec 0016 tests 1 and 2)", "[tides]" )
{
    const Reference& ref = reference();
    REQUIRE( ref.coef.size() == 36 ); // 12 epochs, 3 parts
    std::map< std::string, double > error;
    std::size_t compared = 0;
    for ( const auto& [key, expected] : ref.coef )
    {
        const auto& [tag, seconds, part] = key;
        const dyn::ModelView view = model( tag ).view();
        const Tdb t = at( seconds );
        const auto step1 = coefficients(
            view, t,
            []( dyn::TideData& d )
            {
                d.frequency_dependence = false;
                d.pole_tide = false;
            } );
        const auto with = coefficients(
            view, t,
            [&]( dyn::TideData& d )
            {
                d.frequency_dependence = part == "step2";
                d.pole_tide = part == "pole";
            } );
        for ( const auto& [nm, cs] : expected )
        {
            const std::size_t i =
                dyn::triangle_index( static_cast< std::size_t >( nm.first ), static_cast< std::size_t >( nm.second ) );
            const double c = part == "step1" ? step1.c[i] : with.c[i] - step1.c[i];
            const double s = part == "step1" ? step1.s[i] : with.s[i] - step1.s[i];
            error[part] = std::max( { error[part], std::abs( c - cs[0] ), std::abs( s - cs[1] ) } );
            ++compared;
        }
    }
    UNSCOPED_INFO(
        compared << " coefficients; absolute errors: Step 1 " << error["step1"] << ", Step 2 " << error["step2"]
                 << ", pole tide " << error["pole"] );
    // The changes are below 1e-7; the inputs (lunorbit's rotation, ephemeris and sidereal time against ERFA and SPICE)
    // agree to about 1e-11 relative.
    CHECK( error["step1"] <= 1e-18 );
    CHECK( error["step2"] <= 1e-18 );
    CHECK( error["pole"] <= 1e-18 );

    // Step 3: the permanent part, exactly.
    const auto& [first, unused] = *ref.coef.begin();
    const dyn::ModelView view = model( std::get< 0 >( first ) ).view();
    const Tdb t = at( std::get< 1 >( first ) );
    const auto tide_free = coefficients( view, t, []( dyn::TideData& ) {} );
    const auto zero_tide = coefficients( view, t, []( dyn::TideData& d ) { d.zero_tide = true; } );
    CHECK( tide_free.c[3] - zero_tide.c[3] == ref.perm );

    // Test 2: IERS's example for K1, (Delta C21)_K1 = 470.9e-12 sin( theta_g + pi ) - 30.2e-12 cos( theta_g + pi ).
    const auto& k1 = dyn::detail::solid_tides_impl::diurnal[23];
    CHECK( k1.n == std::array< std::int8_t, 5 >{ 0, 0, 0, 0, 0 } );
    for ( const double theta_g : { 0.0, 1.0, 2.5, 4.0, 6.0 } )
    {
        const double a = theta_g + std::numbers::pi;
        const auto d = dyn::detail::solid_tides_impl::step2_term( k1, 1, a );
        CHECK( std::abs( d.re - ( 470.9 * std::sin( a ) - 30.2 * std::cos( a ) ) ) <= 1e-12 );
        CHECK( std::abs( d.im - ( 470.9 * std::cos( a ) + 30.2 * std::sin( a ) ) ) <= 1e-12 );
    }
}

TEST_CASE( "Solid tides: the acceleration against the oracle (spec 0016 test 3)", "[tides]" )
{
    const Reference& ref = reference();
    REQUIRE( ref.acc.size() == 60 );
    double e = 0.0;
    double largest = 0.0;
    for ( const auto& a : ref.acc )
    {
        const dyn::ModelView view = model( a.tag ).view();
        const auto got = dyn::acceleration(
            view, at( a.seconds ), 0.0, Vec3< double >{ a.r }, Vec3< double >{ Vec3d::Zero() },
            std::span< const double >{} );
        REQUIRE( got );
        e = std::max( e, ( *got - a.a ).norm() / a.a.norm() );
        largest = std::max( largest, a.a.norm() );
    }
    UNSCOPED_INFO( "relative error " << e << " (largest acceleration " << largest << " km/s^2)" );
    // lunorbit's ITRF -> ICRF agrees with ERFA's to 1.05e-11 rad (spec 0011 test 6); it orients the bulge and rotates
    // the acceleration back.
    CHECK( e <= 5e-11 );
}

TEST_CASE( "Solid tides: derivatives against central differences (spec 0016 test 4)", "[tides]" )
{
    const dyn::ModelView view = model( "2026" ).view();
    const Tdb t_ref = tdb( "2026-01-03T05:17:00 TDB" );
    const Vec3d r0{ 3140.427, 4934.945, 3411.061 };
    const auto plain = [&]( const Vec3d& r, double dt )
    {
        return dyn::acceleration(
                   view, t_ref, dt, Vec3< double >{ r }, Vec3< double >{ Vec3d::Zero() }, std::span< const double >{} )
            .value();
    };
    double e_state = 0.0;
    double e_epoch = 0.0;
    bool bitwise = true;
    for ( const double dt : { 0.0, 0.375, 1234.5 } )
    {
        Vec3< D4 > r;
        for ( int i = 0; i < 3; ++i )
        {
            r[i] = D4::variable( r0[i], static_cast< std::size_t >( i ) );
        }
        const D4 dtd = D4::variable( dt, 3 );
        const Vec3< D4 > v{ D4{ 0.0 }, D4{ 0.0 }, D4{ 0.0 } };
        const auto a = dyn::acceleration( view, t_ref, dtd, r, v, std::span< const double >{} ).value();
        const Vec3d a0 = plain( r0, dt );
        for ( int i = 0; i < 3; ++i )
        {
            bitwise = bitwise && std::bit_cast< std::uint64_t >( a[i].v ) == std::bit_cast< std::uint64_t >( a0[i] );
        }
        // Central differences: 0.25 km in position (the truncation of 1 km is 1e-7 for degree 4), 1 s in time.
        double scale = 0.0;
        std::array< Vec3d, 4 > fd{};
        for ( int k = 0; k < 3; ++k )
        {
            Vec3d h = Vec3d::Zero();
            h[k] = 0.25;
            fd[static_cast< std::size_t >( k )] = ( plain( r0 + h, dt ) - plain( r0 - h, dt ) ) / 0.5;
            scale = std::max( scale, fd[static_cast< std::size_t >( k )].cwiseAbs().maxCoeff() );
        }
        fd[3] = ( plain( r0, dt + 1.0 ) - plain( r0, dt - 1.0 ) ) / 2.0;
        for ( int i = 0; i < 3; ++i )
        {
            for ( std::size_t k = 0; k < 3; ++k )
            {
                e_state = std::max( e_state, std::abs( a[i].d[k] - fd[k][i] ) / scale );
            }
            e_epoch = std::max( e_epoch, std::abs( a[i].d[3] - fd[3][i] ) / fd[3].cwiseAbs().maxCoeff() );
        }
    }
    UNSCOPED_INFO( "state columns " << e_state << ", epoch column " << e_epoch );
    CHECK( e_state <= 1e-7 );
    CHECK( e_epoch <= 1e-7 );
    CHECK( bitwise );
}

TEST_CASE( "Solid tides: the model layer (spec 0016 test 5)", "[tides][model]" )
{
    // YAML and back.
    const dyn::ModelDescription d = description( "2026" );
    const auto text = dyn::write_model( d );
    CHECK( text.find( "type: solid_tides" ) != std::string::npos );
    const auto back = dyn::read_model( text, "tides.yaml" );
    REQUIRE( back );
    CHECK(
        std::get< dyn::SolidTides >( back->dynamics.forces[0] ).bodies == std::vector< std::string >{ "Moon", "Sun" } );
    const dyn::TideData& t = model( "2026" ).view().terms[0].tides;
    CHECK( t.gm == 398600.4415 );
    CHECK( t.radius == 6378.1363 );
    CHECK( !t.zero_tide );
    CHECK( t.mu[0] == 4902.800066 / 398600.4415 );

    const auto error = []( dyn::ModelDescription x )
    {
        const auto e = dyn::build( std::move( x ) ).error();
        return e.path + ": " + e.message;
    };
    {
        auto x = d;
        x.earth_orientation.reset();
        CHECK( error( x ) == "dynamics.forces[0]: solid_tides needs the model's earth_orientation" );
    }
    {
        auto x = d;
        std::get< dyn::SolidTides >( x.dynamics.forces[0] ).bodies = { "Moon", "Mars" };
        CHECK( error( x ) == "dynamics.forces[0].bodies[1]: unknown body 'Mars'" );
        std::get< dyn::SolidTides >( x.dynamics.forces[0] ).bodies = { "Earth" };
        CHECK( error( x ) == "dynamics.forces[0].bodies[0]: the centre raises no tide on itself" );
        std::get< dyn::SolidTides >( x.dynamics.forces[0] ).bodies = { "Moon", "Moon" };
        CHECK( error( x ) == "dynamics.forces[0].bodies[0]: 'Moon' listed twice" );
    }
    {
        auto x = d;
        x.dynamics.forces.push_back( x.dynamics.forces[0] );
        CHECK( error( x ) == "dynamics.forces[1]: a second solid_tides term (the first is dynamics.forces[0])" );
    }
    // The field's GM, radius and tide system: a zero-tide field turns Step 3 on, a mean-tide field is an error.
    const auto field = [&]( const char* system )
    {
        const auto path =
            std::filesystem::temp_directory_path() / std::format( "lunorbit_tides_{}_{}.gfc", system, ::getpid() );
        std::ofstream out( path );
        out << "modelname test\nearth_gravity_constant 3.986004415E+14\nradius 6.3781363E+06\nmax_degree 2\n"
            << "norm fully_normalized\ntide_system " << system << "\nkey L M C S\nend_of_head\n"
            << "gfc 2 0 -4.8416E-04 0.0\ngfc 2 1 0.0 0.0\ngfc 2 2 2.4E-06 -1.4E-06\n";
        auto x = d;
        x.dynamics.forces.insert(
            x.dynamics.forces.begin(),
            dyn::SphericalHarmonics{ .body = "Earth", .field = path, .degree = 2, .order = 2 } );
        return x;
    };
    const auto zero = dyn::build( field( "zero_tide" ) );
    REQUIRE( zero );
    CHECK( zero->view().terms[1].tides.zero_tide );
    CHECK( zero->view().terms[1].tides.radius == 6378.1363 );
    CHECK(
        error( field( "mean_tide" ) ) ==
        "dynamics.forces[1]: solid_tides needs the field's tide system, tide_free or zero_tide; 'test' declares "
        "'mean_tide'" );
}

} // namespace lunorbit_unity_id
