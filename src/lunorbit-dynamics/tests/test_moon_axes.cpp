// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The Moon's axes in the universe (spec 0034 section 2.3, increment 34.3, test 4's first part): the universe's
// `orientations` and axes of the Moon with their `model` (pa, me, iau), body-fixed and equator, of date and fixed at an
// epoch, as the flight's views (lunorbit/dynamics/orbit_axes.hpp's PoleSource::Pck and ::Iau) against SPICE's sxform
// rows (oracle/independent/gen_moon_frames_reference.py) and the IAU model; another body's IAU axes; the coverage's
// end; the errors. The lunar work runs on the host and the GPU alone (spec 0032 section 10): the on-board cross build
// leaves this file out.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <print>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <unistd.h>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/text_kernel.hpp"
#include "lunorbit/time_frames/pck.hpp"
#include "lunorbit/time_frames/time_error.hpp"

#include "spk_test_support.hpp"

namespace lunorbit_unity_id
{
namespace
{

namespace dyn = lunorbit::dynamics;
namespace cfg = lunorbit::config;
namespace tf = lunorbit::time_frames;
using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using lunorbit::Mat3d;
using lunorbit::Vec3d;

// The Moon with its three models' files and Mars (its IAU model), a dynamics about the Moon, and `axes`.
[[nodiscard]] std::string universe_text( std::string_view axes, std::string_view files )
{
    return std::format(
        R"(schema_version: 1
kind: universe
name: moon
{1}bodies:
  - name: Moon
    gm: 4902.800066 km^3/s^2
  - name: Mars
    gm: 42828.375214 km^3/s^2
spacecraft:
  - name: sat
    thrusters:
      - name: hall
        thrust: 1 N
        specific_impulse: 1500 s
dynamics:
  - name: selene
    center: Moon
    forces:
      - type: point_mass
        body: Moon
{0})",
        axes, files );
}

[[nodiscard]] std::string all_files()
{
    return std::format(
        "constants:\n  - {}\n  - {}\norientations:\n  - {}\n", LUNORBIT_PCK_PATH, LUNORBIT_MOON_FK_PATH,
        LUNORBIT_MOON_PA_BPC_PATH );
}

constexpr std::string_view moon_axes = R"(axes:
  - name: pa
    type: body_fixed
    body: Moon
    model: pa
  - name: me
    type: body_fixed
    body: Moon
    model: me
  - name: iau
    type: body_fixed
    body: Moon
    model: iau
  - name: me_equator
    type: equator
    body: Moon
    model: me
  - name: iau_equator
    type: equator
    body: Moon
    model: iau
  - name: me_fixed
    type: body_fixed
    body: Moon
    model: me
    epoch: 2026-01-02T00:00:00 TDB
  - name: equator_fixed
    type: equator
    body: Moon
    model: me
    epoch: 2026-01-02T00:00:00 TDB
  - name: mars
    type: body_fixed
    body: Mars
    model: iau
)";

[[nodiscard]] const dyn::UniverseDescription& universe()
{
    static const dyn::UniverseDescription u = []
    {
        auto r = dyn::read_universe( universe_text( moon_axes, all_files() ), "moon.yaml" );
        REQUIRE( r );
        auto resolved = dyn::resolve_universe( *r );
        if ( !resolved )
        {
            for ( const lunorbit::Error& e : resolved.error() )
            {
                UNSCOPED_INFO( e.path << ": " << e.message );
            }
        }
        REQUIRE( resolved );
        return *resolved;
    }();
    return u;
}

// The dynamics' model and the universe's orientations, resolved with it as the flight resolves them.
struct Built
{
    dyn::Model model;
    dyn::detail::flight_impl::RotatingChains chains;
};

[[nodiscard]] const Built& built()
{
    static const Built b = []
    {
        auto d = dyn::model_description( universe(), "selene" );
        REQUIRE( d );
        auto m = dyn::build( std::move( *d ) );
        REQUIRE( m );
        dyn::detail::flight_impl::RotatingChains chains( universe(), *m );
        return Built{ .model = std::move( *m ), .chains = std::move( chains ) };
    }();
    return b;
}

[[nodiscard]] dyn::OrbitAxesView view( std::string_view axes )
{
    auto v = dyn::detail::flight_impl::axes_view(
        universe(), cfg::Ref< dyn::UniverseAxes >{ std::string{ axes } }, built().model, built().chains, "axes" );
    REQUIRE( v );
    return *v;
}

[[nodiscard]] Tdb epoch( std::string_view text )
{
    auto e = cfg::Scalar< Tdb >::read( text );
    REQUIRE( e );
    return *e;
}

[[nodiscard]] Mat3d rows( const dyn::OrbitAxesView& a, const Tdb& t )
{
    const auto q = dyn::axes_rows( a, t, 0.0 );
    REQUIRE( q );
    return *q;
}

// The rows' rate from a dual offset.
[[nodiscard]] Mat3d rate( const dyn::OrbitAxesView& a, const Tdb& t )
{
    using D = lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >;
    const auto q = dyn::axes_rows( a, t, D::variable( 0.0, 0 ) );
    REQUIRE( q );
    Mat3d out;
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            out( i, j ) = ( *q )( i, j ).d[0];
        }
    }
    return out;
}

// One row of oracle/independent/data/moon_frames_reference.txt (J2000 -> the frame by SPICE's sxform), as test_pck.cpp.
struct FrameRow
{
    std::int32_t frame{ 0 };
    double et{ 0.0 };
    Mat3d r{ Mat3d::Zero() };
    Mat3d r_dot{ Mat3d::Zero() };
};

[[nodiscard]] std::vector< FrameRow > frame_rows( std::int32_t frame )
{
    std::ifstream in{ LUNORBIT_MOON_FRAMES_REFERENCE_PATH };
    REQUIRE( in );
    std::vector< FrameRow > out;
    std::string line;
    while ( std::getline( in, line ) )
    {
        if ( line.starts_with( '#' ) )
        {
            continue;
        }
        std::istringstream s{ line };
        FrameRow row;
        s >> row.frame >> row.et;
        for ( int k = 0; k < 18; ++k )
        {
            s >> ( k < 9 ? row.r( k / 3, k % 3 ) : row.r_dot( ( k - 9 ) / 3, ( k - 9 ) % 3 ) );
        }
        REQUIRE( s );
        if ( row.frame == frame )
        {
            out.push_back( row );
        }
    }
    return out;
}

// A universe's errors as "path: message".
[[nodiscard]] std::vector< std::string > universe_errors( std::string_view axes, std::string_view files )
{
    auto r = dyn::read_universe( universe_text( axes, files ), "moon.yaml" );
    REQUIRE( r );
    auto resolved = dyn::resolve_universe( *r );
    REQUIRE( !resolved );
    std::vector< std::string > out;
    out.reserve( resolved.error().size() );
    for ( const lunorbit::Error& e : resolved.error() )
    {
        out.push_back( e.path + ": " + e.message );
    }
    return out;
}

[[nodiscard]] std::string one_axes(
    std::string_view body, std::string_view model, std::string_view type = "body_fixed" )
{
    return std::format(
        "axes:\n  - name: a\n    type: {}\n    body: {}\n{}", type, body,
        model.empty() ? std::string{} : std::format( "    model: {}\n", model ) );
}

TEST_CASE( "Moon axes: pa and me against SPICE, the views of the universe's axes (spec 0034 test 4)", "[lunar]" )
{
    const dyn::OrbitAxesView pa = view( "pa" );
    const dyn::OrbitAxesView me = view( "me" );
    CHECK( pa.source == dyn::PoleSource::Pck );
    CHECK( pa.body() );
    CHECK( !pa.fixed );
    CHECK( !pa.equator );
    CHECK( pa.pck_frame.pck == 31008 ); // MOON_PA, the frame kernel's alias of MOON_PA_DE440
    CHECK( pa.pck_frame.fixed == Mat3d::Identity() );
    CHECK( me.pck_frame.pck == 31008 ); // MOON_ME_DE440_ME421, (2) from MOON_PA_DE440
    CHECK( me.pck_frame.fixed != Mat3d::Identity() );
    // Each view's rows and their rate against sxform's to MOON_PA (31000) and MOON_ME (31001), bounded as test 1 by
    // 8 eps |w| + 1e-14 (the rounding of w, to 1.3e4 rad by 2150), the rate relative to its largest entry.
    for ( const auto& [name, frame] : { std::pair{ "pa", 31000 }, std::pair{ "me", 31001 } } )
    {
        const dyn::OrbitAxesView a = view( name );
        const std::vector< FrameRow > reference = frame_rows( frame );
        REQUIRE( reference.size() == 106 );
        double worst_r = 0.0;
        double worst_rate = 0.0;
        for ( const FrameRow& row : reference )
        {
            const Tdb t = tf::test::at_et( row.et );
            const auto angles = tf::pck_angles( a.pck, 31008, t, 0.0 );
            REQUIRE( angles );
            const double bound = 8.0 * 2.220446049250313e-16 * std::abs( ( *angles )[2] ) + 1e-14;
            const Mat3d q = rows( a, t );
            const Mat3d q_dot = rate( a, t );
            worst_r = std::max( worst_r, ( q - row.r ).cwiseAbs().maxCoeff() / bound );
            worst_rate = std::max(
                worst_rate, ( q_dot - row.r_dot ).cwiseAbs().maxCoeff() / row.r_dot.cwiseAbs().maxCoeff() / bound );
            // The pole is the rows' third.
            const auto pole = dyn::axes_pole( a, t, 0.0 );
            REQUIRE( pole );
            CHECK( *pole == Vec3d{ q.row( 2 ).transpose() } );
        }
        std::println(
            "  the universe's {} axes against SPICE's sxform ({} epochs): R at {:.2f} and R_dot at {:.2f} of test 1's "
            "bound",
            name, reference.size(), worst_r, worst_rate );
        CHECK( worst_r <= 1.0 );
        CHECK( worst_rate <= 1.0 );
    }
}

TEST_CASE( "Moon axes: the transforms from ICRF, against SPICE's sxform (spec 0036 test 8)", "[lunar]" )
{
    // [ R 0 ; R_dot R ] from axes_transforms at the reference's epochs, in test 1's bound as the views above; the
    // views' rows and rate to the bit.
    for ( const auto& [name, frame] : { std::pair{ "pa", 31000 }, std::pair{ "me", 31001 } } )
    {
        const dyn::OrbitAxesView a = view( name );
        const std::vector< FrameRow > reference = frame_rows( frame );
        std::vector< Tdb > epochs;
        epochs.reserve( reference.size() );
        for ( const FrameRow& row : reference )
        {
            epochs.push_back( tf::test::at_et( row.et ) );
        }
        const auto transforms = dyn::axes_transforms( universe(), name, "selene", epochs );
        REQUIRE( transforms );
        REQUIRE( transforms->size() == reference.size() );
        double worst = 0.0;
        for ( std::size_t k = 0; k < epochs.size(); ++k )
        {
            const lunorbit::Mat6d& t = ( *transforms )[k];
            const Mat3d r = t.topLeftCorner< 3, 3 >();
            const Mat3d r_dot = t.bottomLeftCorner< 3, 3 >();
            CHECK( r == rows( a, epochs[k] ) );
            CHECK( r_dot == rate( a, epochs[k] ) );
            CHECK( r == Mat3d{ t.bottomRightCorner< 3, 3 >() } );
            CHECK( Mat3d::Zero() == Mat3d{ t.topRightCorner< 3, 3 >() } );
            const auto angles = tf::pck_angles( a.pck, 31008, epochs[k], 0.0 );
            REQUIRE( angles );
            const double bound = 8.0 * 2.220446049250313e-16 * std::abs( ( *angles )[2] ) + 1e-14;
            const double largest = reference[k].r_dot.cwiseAbs().maxCoeff();
            worst = std::max( worst, ( r - reference[k].r ).cwiseAbs().maxCoeff() / bound );
            worst = std::max( worst, ( r_dot - reference[k].r_dot ).cwiseAbs().maxCoeff() / largest / bound );
        }
        CHECK( worst <= 1.0 );
    }
    // ICRF, without a dynamics; axes fixed at their epoch turn no more.
    const std::vector< Tdb > two{ epoch( "2026-01-02T00:00:00 TDB" ), epoch( "2026-02-02T00:00:00 TDB" ) };
    const auto icrf = dyn::axes_transforms( universe(), "icrf", "", two );
    REQUIRE( icrf );
    REQUIRE( icrf->size() == 2 );
    CHECK( ( *icrf )[1] == lunorbit::Mat6d::Identity() );
    const auto fixed = dyn::axes_transforms( universe(), "me_fixed", "selene", two );
    REQUIRE( fixed );
    CHECK( ( *fixed )[0] == ( *fixed )[1] );
    CHECK( Mat3d{ ( *fixed )[0].bottomLeftCorner< 3, 3 >() } == Mat3d::Zero() );
    // The errors: the axes, the dynamics, an epoch beyond the orientation file by its index.
    const auto unknown = dyn::axes_transforms( universe(), "mee", "selene", two );
    REQUIRE( !unknown );
    CHECK( unknown.error().path == "axes" );
    CHECK( unknown.error().message.contains( "no axes named 'mee'" ) );
    const auto no_dynamics = dyn::axes_transforms( universe(), "me", "selen", two );
    REQUIRE( !no_dynamics );
    CHECK( no_dynamics.error().path == "dynamics" );
    const std::vector< Tdb > beyond{ two[0], epoch( "2700-01-01T00:00:00 TDB" ) };
    const auto outside = dyn::axes_transforms( universe(), "me", "selene", beyond );
    REQUIRE( !outside );
    CHECK( outside.error().path == "epochs[1]" );
}

TEST_CASE(
    "Moon axes: the transforms between two axes, against SPICE's sxform (spec 0042 section 4.2 test 6)", "[lunar]" )
{
    // (3): from the principal axes into the mean Earth axes and back, at the reference's epochs: SPICE's matrix into
    // the one times the inverse of its matrix into the other, [ R^T 0 ; R_dot^T R^T ], within the two transforms'
    // bounds; the two differ by the frame kernel's fixed turn, so the product's rate is rounding alone.
    const std::vector< FrameRow > pa = frame_rows( 31000 );
    const std::vector< FrameRow > me = frame_rows( 31001 );
    REQUIRE( pa.size() == me.size() );
    std::vector< Tdb > epochs;
    epochs.reserve( pa.size() );
    for ( const FrameRow& row : pa )
    {
        epochs.push_back( tf::test::at_et( row.et ) );
    }
    const auto forward = dyn::axes_between( universe(), "pa", "me", "selene", epochs );
    const auto backward = dyn::axes_between( universe(), "me", "pa", "selene", epochs );
    const auto from_icrf = dyn::axes_between( universe(), "icrf", "me", "selene", epochs );
    const auto to_icrf = dyn::axes_between( universe(), "me", "icrf", "selene", epochs );
    const auto same = dyn::axes_between( universe(), "me", "me", "selene", epochs );
    const auto into_me = dyn::axes_transforms( universe(), "me", "selene", epochs );
    REQUIRE( forward );
    REQUIRE( backward );
    REQUIRE( from_icrf );
    REQUIRE( to_icrf );
    REQUIRE( same );
    REQUIRE( into_me );
    CHECK( *from_icrf == *into_me ); // from ICRF: axes_transforms' own
    double worst = 0.0;
    double turn = 0.0;
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        REQUIRE( pa[k].et == me[k].et );
        const Mat3d r = me[k].r * pa[k].r.transpose();
        const Mat3d r_dot = me[k].r_dot * pa[k].r.transpose() + me[k].r * pa[k].r_dot.transpose();
        const lunorbit::Mat6d& t = ( *forward )[k];
        const auto angles = tf::pck_angles( view( "pa" ).pck, 31008, epochs[k], 0.0 );
        REQUIRE( angles );
        const double bound = 2.0 * ( 8.0 * 2.220446049250313e-16 * std::abs( ( *angles )[2] ) + 1e-14 );
        worst = std::max( worst, ( Mat3d{ t.topLeftCorner< 3, 3 >() } - r ).cwiseAbs().maxCoeff() / bound );
        // The rate is a difference of two of the Moon's turn's size (2.66e-6 rad/s): within the bound of it.
        worst = std::max(
            worst, ( Mat3d{ t.bottomLeftCorner< 3, 3 >() } - r_dot ).cwiseAbs().maxCoeff() / ( 2.66e-6 * bound ) );
        turn = std::max( turn, Mat3d{ t.bottomLeftCorner< 3, 3 >() }.cwiseAbs().maxCoeff() );
        CHECK( Mat3d{ t.topLeftCorner< 3, 3 >() } == Mat3d{ t.bottomRightCorner< 3, 3 >() } );
        CHECK( Mat3d{ t.topRightCorner< 3, 3 >() } == Mat3d::Zero() );
        // There and back, and into ICRF and back: the identity to rounding (a rate of 1e-6 times 1e-16).
        const lunorbit::Mat6d round = ( *backward )[k] * t;
        const lunorbit::Mat6d icrf = ( *to_icrf )[k] * ( *into_me )[k];
        for ( const lunorbit::Mat6d* product : { &round, &icrf } )
        {
            const lunorbit::Mat6d apart = *product - lunorbit::Mat6d::Identity();
            CHECK( Mat3d{ apart.topLeftCorner< 3, 3 >() }.cwiseAbs().maxCoeff() < 4e-15 );
            CHECK( Mat3d{ apart.bottomLeftCorner< 3, 3 >() }.cwiseAbs().maxCoeff() < 1e-19 );
            CHECK( Mat3d{ apart.bottomRightCorner< 3, 3 >() }.cwiseAbs().maxCoeff() < 4e-15 );
        }
        CHECK( ( *same )[k] == lunorbit::Mat6d::Identity() );
    }
    CHECK( worst <= 1.0 );
    CHECK( turn < 1e-18 ); // a fixed turn: [ 67.8526, 78.6944, 0.2785 ] arc seconds in DE440's frame kernel
    std::println(
        "  pa to me against SPICE's sxform ({} epochs): {:.2f} of the bound, the fixed turn's rate {:.1e} 1/s",
        epochs.size(), worst, turn );
    // The errors name the argument.
    const auto source = dyn::axes_between( universe(), "mee", "pa", "selene", epochs );
    REQUIRE( !source );
    CHECK( source.error().path == "source" );
    const auto target = dyn::axes_between( universe(), "pa", "mee", "selene", epochs );
    REQUIRE( !target );
    CHECK( target.error().path == "target" );
    CHECK( target.error().message.contains( "no axes named 'mee'" ) );
}

TEST_CASE( "Moon axes: the IAU model, the equator, fixed axes and Mars (spec 0034 test 4)", "[lunar]" )
{
    const Tdb t = epoch( "2026-01-05T00:00:00 TDB" );
    const auto constants = tf::read_text_kernel( LUNORBIT_PCK_PATH );
    REQUIRE( constants );

    // iau: spec 0008's IAU_MOON, its rows and rate.
    const dyn::OrbitAxesView iau = view( "iau" );
    CHECK( iau.source == dyn::PoleSource::Iau );
    REQUIRE( iau.iau != nullptr );
    const tf::AxesTransform< double > moon = tf::iau_transform( tf::iau_orientation( *constants, 301 ).value(), t );
    CHECK( ( rows( iau, t ) - moon.r ).cwiseAbs().maxCoeff() < 1e-15 );
    CHECK( ( rate( iau, t ) - moon.r_dot ).cwiseAbs().maxCoeff() < 1e-20 );
    // IAU_MOON is about 100 m from ME (test 3): 6e-5 rad.
    const Mat3d d = rows( iau, t ) * rows( view( "me" ), t ).transpose();
    const double apart =
        std::asin( Vec3d{ d( 1, 2 ) - d( 2, 1 ), d( 2, 0 ) - d( 0, 2 ), d( 0, 1 ) - d( 1, 0 ) }.norm() / 2.0 );
    std::println( "  IAU_MOON from MOON_ME on 2026-01-05: {:.1f} m at 1737.4 km", apart * 1737.4e3 );
    CHECK( apart * 1737.4e3 > 20.0 );
    CHECK( apart * 1737.4e3 < 160.0 );

    // Another body's IAU model: Mars's.
    const tf::AxesTransform< double > mars = tf::iau_transform( tf::iau_orientation( *constants, 499 ).value(), t );
    CHECK( ( rows( view( "mars" ), t ) - mars.r ).cwiseAbs().maxCoeff() < 1e-15 );

    // The equator: z the model's pole, x ICRF's x projected (equator_rows), of date; its rate against differences.
    for ( const auto& [equator, fixed_axes] : { std::pair{ "me_equator", "me" }, std::pair{ "iau_equator", "iau" } } )
    {
        const dyn::OrbitAxesView e = view( equator );
        CHECK( e.equator );
        const Mat3d q = rows( e, t );
        const Vec3d pole = rows( view( fixed_axes ), t ).row( 2 ).transpose();
        CHECK( q == dyn::equator_rows( pole ) );
        CHECK( std::abs( q( 1, 0 ) ) < 1e-16 ); // x in the plane of ICRF's x and the pole: y normal to ICRF's x
        CHECK( ( q * q.transpose() - Mat3d::Identity() ).cwiseAbs().maxCoeff() < 1e-15 );
        const auto ahead = tf::Duration::nearest( 1.0 ).value();
        const Mat3d differences = ( rows( e, t + ahead ) - rows( e, t - ahead ) ) / 2.0;
        // The pole precesses in 18.6 years: a rate near 1e-9 rad/s, differences good to 1e-16.
        CHECK( ( rate( e, t ) - differences ).cwiseAbs().maxCoeff() < 1e-15 );
        CHECK( rate( e, t ).cwiseAbs().maxCoeff() < 1e-8 );
    }

    // Fixed at their epoch: the rows of date there at every epoch, their rate zero.
    const Tdb at = epoch( "2026-01-02T00:00:00 TDB" );
    const dyn::OrbitAxesView me_fixed = view( "me_fixed" );
    CHECK( me_fixed.fixed );
    CHECK( rows( me_fixed, t ) == rows( view( "me" ), at ) );
    CHECK( rate( me_fixed, t ) == Mat3d::Zero() );
    const dyn::OrbitAxesView equator_fixed = view( "equator_fixed" );
    CHECK( rows( equator_fixed, t ) == rows( view( "me_equator" ), at ) );
    CHECK( rate( equator_fixed, t ) == Mat3d::Zero() );

    // Beyond the orientation file (1550 to 2650): the error.
    const auto beyond = dyn::axes_rows( view( "me" ), epoch( "2700-01-01T00:00:00 TDB" ), 0.0 );
    REQUIRE( !beyond );
    CHECK( beyond.error() == tf::TimeError::OutsideOrientation );
    CHECK( dyn::axes_rows( me_fixed, epoch( "2700-01-01T00:00:00 TDB" ), 0.0 ) );
}

TEST_CASE( "Moon axes: the document with the three models written and read back (spec 0034 test 4)", "[lunar]" )
{
    auto read = dyn::read_universe( universe_text( moon_axes, all_files() ), "moon.yaml" );
    REQUIRE( read );
    REQUIRE( read->orientations.size() == 1 );
    CHECK( read->orientations[0] == std::filesystem::path{ LUNORBIT_MOON_PA_BPC_PATH } );
    REQUIRE( read->axes.size() == 8 );
    CHECK( read->axes[0].model == dyn::AxesModel::Pa );
    CHECK( read->axes[1].model == dyn::AxesModel::Me );
    CHECK( read->axes[2].model == dyn::AxesModel::Iau );
    const std::string text = dyn::write_universe( *read );
    CHECK( text.find( "orientations:\n" ) != std::string::npos );
    CHECK( text.find( "    model: me\n" ) != std::string::npos );
    auto again = dyn::read_universe( text, "moon.yaml" );
    REQUIRE( again );
    CHECK( dyn::write_universe( *again ) == text );
    CHECK( again->orientations == read->orientations );
    for ( std::size_t i = 0; i < read->axes.size(); ++i )
    {
        CHECK( again->axes[i].model == read->axes[i].model );
    }
}

TEST_CASE( "Moon axes: the universe's errors (spec 0034 test 4)", "[lunar]" )
{
    using V = std::vector< std::string >;
    const std::string files = all_files();
    CHECK(
        universe_errors( one_axes( "Mars", "" ), files ) ==
        V{ "axes.a.model: name the model of the body-fixed axes of Mars: iau (the IAU model of a text PCK among the "
           "constants)" } );
    CHECK(
        universe_errors( one_axes( "Moon", "itrf" ), files ) ==
        V{ "axes.a.model: the body-fixed axes of Moon: itrf is the Earth's" } );
    CHECK(
        universe_errors( one_axes( "Mars", "pa", "equator" ), files ) ==
        V{ "axes.a.model: the equator of Mars: pa and me are the Moon's; another body's model is iau" } );
    // pa without an orientation file, me without the frame kernel.
    const std::string no_orientations =
        std::format( "constants:\n  - {}\n  - {}\n", LUNORBIT_PCK_PATH, LUNORBIT_MOON_FK_PATH );
    const V without = universe_errors( one_axes( "Moon", "pa" ), no_orientations );
    REQUIRE( without.size() == 1 );
    CHECK( without[0].starts_with( "axes.a.model: the Moon's pa and me need the universe's orientations" ) );
    const std::string no_frames =
        std::format( "constants:\n  - {}\norientations:\n  - {}\n", LUNORBIT_PCK_PATH, LUNORBIT_MOON_PA_BPC_PATH );
    const V unnamed = universe_errors( one_axes( "Moon", "me" ), no_frames );
    REQUIRE( unnamed.size() == 1 );
    CHECK( unnamed[0].starts_with( "axes.a.model: MOON_ME (the frame kernel among the constants names it" ) );
    // An orientation file that is no binary PCK (an SPK), and one that does not hold the frame.
    const V spk = universe_errors(
        one_axes( "Moon", "pa" ),
        std::format( "constants:\n  - {}\norientations:\n  - {}\n", LUNORBIT_MOON_FK_PATH, LUNORBIT_DE432S_PATH ) );
    REQUIRE( !spk.empty() );
    CHECK( spk[0].starts_with( "orientations[0]: " ) );
    std::println( "  an SPK as an orientation file: {}", spk[0] );
    const tf::test::TestSegment other{ .target = 99,
                                       .center = 0,
                                       .frame = 1,
                                       .type = 2,
                                       .start = 0.0,
                                       .end = 100.0,
                                       .data = tf::test::chebyshev_data(
                                           0.0, 100.0, 1, 2, 3,
                                           []( std::size_t, std::size_t, std::size_t ) { return 0.0; } ) };
    const auto path =
        std::filesystem::temp_directory_path() / std::format( "lunorbit_moon_axes_other_{}.bpc", ::getpid() );
    {
        const auto bytes = tf::test::write_spk( std::vector{ other }, tf::ByteOrder::Little, true );
        std::ofstream out{ path, std::ios::binary };
        out.write(
            reinterpret_cast< const char* >( bytes.data() ), // NOLINT(*-reinterpret-cast)
            static_cast< std::streamsize >( bytes.size() ) );
    }
    CHECK(
        universe_errors(
            one_axes( "Moon", "pa" ),
            std::format( "constants:\n  - {}\norientations:\n  - {}\n", LUNORBIT_MOON_FK_PATH, path.string() ) ) ==
        V{ "axes.a.model: MOON_PA is the binary PCK frame 31008 (the frame kernel's), which the orientation files do "
           "not hold (they hold 99)" } );
    std::filesystem::remove( path );
}

TEST_CASE( "An orbit's states about its body along the universe's axes (spec 0042 section 4.4 test 6)", "[lunar]" )
{
    const std::vector< Tdb > epochs{ epoch( "2026-03-01T00:00:00 TDB" ), epoch( "2026-03-01T06:00:00 TDB" ),
                                     epoch( "2026-03-09T12:00:00 TDB" ) };
    const auto me_to_icrf = dyn::axes_between( universe(), "me", "icrf", "selene", epochs );
    const auto into_pa = dyn::axes_transforms( universe(), "pa", "selene", epochs );
    REQUIRE( me_to_icrf );
    REQUIRE( into_pa );
    const auto close = []( const lunorbit::Vec6d& got, const lunorbit::Vec6d& expected )
    {
        const lunorbit::Vec6d d = got - expected;
        return d.head< 3 >().norm() < 1e-13 * expected.head< 3 >().norm() &&
               d.tail< 3 >().norm() < 1e-13 * expected.tail< 3 >().norm();
    };

    // (9), a Cartesian orbit in the mean Earth axes: a point over the Moon's surface, at rest in those axes. Its
    // velocity is relative to the axes, so the whole transform takes it into ICRF's; back in its own axes it is the
    // six numbers written.
    const dyn::OrbitDescription cartesian = dyn::CartesianOrbit{ .center = { "Moon" },
                                                                 .frame = { "me" },
                                                                 .x = cfg::fixed( 1500.0 ),
                                                                 .y = cfg::fixed( -900.0 ),
                                                                 .z = cfg::fixed( 400.0 ),
                                                                 .vx = cfg::fixed( 0.3 ),
                                                                 .vy = cfg::fixed( 1.1 ),
                                                                 .vz = cfg::fixed( -0.2 ) };
    lunorbit::Vec6d local;
    local << 1500.0, -900.0, 400.0, 0.3, 1.1, -0.2;
    const auto in_icrf = dyn::orbit_states( universe(), cartesian, "", "icrf", "selene", epochs );
    const auto own_centre = dyn::orbit_states( universe(), cartesian, "Moon", "icrf", "selene", epochs );
    const auto in_me = dyn::orbit_states( universe(), cartesian, "", "me", "selene", epochs );
    const auto in_pa = dyn::orbit_states( universe(), cartesian, "", "pa", "selene", epochs );
    REQUIRE( in_icrf );
    REQUIRE( own_centre );
    REQUIRE( in_me );
    REQUIRE( in_pa );
    CHECK( *own_centre == *in_icrf ); // the orbit's own centre by its name
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        CHECK( close( ( *in_icrf )[k], ( *me_to_icrf )[k] * local ) );
        CHECK( close( ( *in_me )[k], local ) );
        CHECK( ( *in_pa )[k] == lunorbit::Vec6d{ ( *into_pa )[k] * ( *in_icrf )[k] } );
    }
    // The Moon turns: the states in ICRF differ from epoch to epoch, by the transport term too.
    CHECK( ( ( *in_icrf )[1] - ( *in_icrf )[0] ).norm() > 1.0 );

    // Keplerian elements take their axes as fixed at the epoch: the rotation alone, for the position and the velocity.
    const dyn::OrbitDescription keplerian = dyn::KeplerianOrbit{ .center = { "Moon" },
                                                                 .frame = { "me" },
                                                                 .semi_major_axis = cfg::fixed( 1900.0 ),
                                                                 .eccentricity = cfg::fixed( 0.02 ),
                                                                 .inclination = cfg::fixed( 1.5 ),
                                                                 .node = cfg::fixed( 0.4 ),
                                                                 .argument_of_perigee = cfg::fixed( 2.0 ),
                                                                 .true_anomaly = cfg::fixed( -1.0 ) };
    const double gm = 4902.800066;
    const lunorbit::Vec6d conic = dyn::orbit_state( keplerian, gm );
    const auto elements_icrf = dyn::orbit_states( universe(), keplerian, "", "icrf", "selene", epochs );
    REQUIRE( elements_icrf );
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        const Mat3d to_icrf = ( *me_to_icrf )[k].topLeftCorner< 3, 3 >();
        lunorbit::Vec6d expected;
        expected << to_icrf * Vec3d{ conic.head< 3 >() }, to_icrf * Vec3d{ conic.tail< 3 >() };
        CHECK( close( ( *elements_icrf )[k], expected ) );
    }
    // In ICRF an orbit's states are its six numbers at every epoch, to the bit.
    dyn::OrbitDescription inertial = keplerian;
    std::get< dyn::KeplerianOrbit >( inertial ).frame = { "icrf" };
    const auto fixed = dyn::orbit_states( universe(), inertial, "", "icrf", "selene", epochs );
    REQUIRE( fixed );
    CHECK( *fixed == std::vector< lunorbit::Vec6d >( epochs.size(), conic ) );

    // The errors name their place.
    const auto failed = [&]( const dyn::OrbitDescription& orbit, std::string_view center, std::string_view axes )
    {
        const auto got = dyn::orbit_states( universe(), orbit, center, axes, "selene", epochs );
        REQUIRE( !got );
        return got.error();
    };
    dyn::OrbitDescription elsewhere = cartesian;
    std::get< dyn::CartesianOrbit >( elsewhere ).center = { "Mooon" };
    CHECK( failed( elsewhere, "", "icrf" ).path == "orbit.center" );
    CHECK( failed( elsewhere, "", "icrf" ).message.contains( "did you mean 'Moon'" ) );
    dyn::OrbitDescription turned = cartesian;
    std::get< dyn::CartesianOrbit >( turned ).frame = { "mee" };
    CHECK( failed( turned, "", "icrf" ).path == "orbit.frame" );
    CHECK( failed( cartesian, "", "mee" ).message.contains( "no axes named 'mee'" ) );
    dyn::OrbitDescription open = keplerian;
    std::get< dyn::KeplerianOrbit >( open ).eccentricity = cfg::fixed( 1.5 );
    CHECK( failed( open, "", "icrf" ).path == "orbit.semi_major_axis" );
    const std::vector< Tdb > beyond{ epochs[0], epoch( "2700-01-01T00:00:00 TDB" ) };
    const auto outside = dyn::orbit_states( universe(), cartesian, "", "icrf", "selene", beyond );
    REQUIRE( !outside );
    CHECK( outside.error().path == "epochs[1]" );
}

} // namespace
} // namespace lunorbit_unity_id
