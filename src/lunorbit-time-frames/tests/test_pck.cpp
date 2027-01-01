// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The Moon's frames (spec 0034 section 2): binary PCK files, the Moon's principal axes of DE440 against SPICE (test 1),
// and the reader on synthetic files: the angles and (1), the byte orders, precedence, the types and frames refused, the
// errors; a frame kernel's fixed frames (2): the mean Earth frame and the aliases against SPICE (test 2), IAU_MOON
// against it (test 3), TK frames in each form and their errors.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <numbers>
#include <print>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/host/frame_kernel.hpp"
#include "lunorbit/time_frames/host/pck_kernels.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/host/text_kernel.hpp"
#include "lunorbit/time_frames/pck.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"

#include "spk_test_support.hpp"

namespace lunorbit_unity_id
{

using Catch::Matchers::ContainsSubstring;
using lunorbit::Mat3d;
using lunorbit::time_frames::ByteOrder;
using lunorbit::time_frames::DafError;
using lunorbit::time_frames::PckKernels;
using lunorbit::time_frames::test::at_et;
using lunorbit::time_frames::test::chebyshev_data;
using lunorbit::time_frames::test::TestSegment;
using lunorbit::time_frames::test::to_big_endian;
using lunorbit::time_frames::test::write_spk;
namespace tf = lunorbit::time_frames;

namespace
{

constexpr std::int32_t moon_pa_de440 = 31008;
constexpr double eps = 2.220446049250313e-16;

// One row of oracle/independent/data/moon_frames_reference.txt: J2000 -> the frame by SPICE's sxform.
struct FrameRow
{
    std::int32_t frame{ 0 };
    double et{ 0.0 };
    Mat3d r{ Mat3d::Zero() };
    Mat3d r_dot{ Mat3d::Zero() };
};

std::vector< FrameRow > frame_rows( std::int32_t frame )
{
    std::ifstream in{ LUNORBIT_MOON_FRAMES_REFERENCE_PATH };
    REQUIRE( in );
    std::vector< FrameRow > rows;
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
            rows.push_back( row );
        }
    }
    return rows;
}

const PckKernels& moon_pa()
{
    static const PckKernels kernels = []
    {
        PckKernels k;
        REQUIRE( k.load_file( LUNORBIT_MOON_PA_BPC_PATH ) );
        return k;
    }();
    return kernels;
}

const tf::TextKernel& moon_fk()
{
    static const tf::TextKernel kernel = tf::read_text_kernel( LUNORBIT_MOON_FK_PATH ).value();
    return kernel;
}

// A type-2 segment of three angles linear in each record's tau: phi = 0.1 + r + 0.01 tau, delta = 0.2 + 0.02 tau,
// w = 0.3 + 0.5 tau (r the record's index), so the record and tau are visible.
TestSegment angle_segment( std::int32_t frame, double init, double intlen, std::size_t n, std::int32_t type = 2 )
{
    TestSegment s{ .target = frame,
                   .center = 0,
                   .frame = 1,
                   .type = type,
                   .start = init,
                   .end = init + static_cast< double >( n ) * intlen,
                   .data = {} };
    s.data = chebyshev_data(
        init, intlen, n, 2, type == 2 ? 3 : 6,
        [&]( std::size_t r, std::size_t c, std::size_t k )
        {
            const std::array< double, 3 > value{ 0.1 + static_cast< double >( r ), 0.2, 0.3 };
            const std::array< double, 3 > slope{ 0.01, 0.02, 0.5 };
            if ( c >= 3 )
            {
                return 0.0;
            }
            return k == 0 ? value[c] : slope[c];
        } );
    return s;
}

Mat3d euler( double phi, double delta, double w )
{
    return tf::rotation_z( w ) * tf::rotation_x( delta ) * tf::rotation_z( phi );
}

PckKernels loaded( const std::vector< TestSegment >& segments, ByteOrder order = ByteOrder::Little )
{
    PckKernels k;
    REQUIRE( k.load_image( write_spk( segments, order, true ), "synthetic.bpc" ) );
    return k;
}

} // namespace

TEST_CASE( "PCK: the Moon's principal axes of DE440 against SPICE (spec 0034 test 1)", "[pck]" )
{
    const PckKernels& k = moon_pa();
    CHECK( k.frames() == std::vector< std::int32_t >{ moon_pa_de440 } );
    CHECK( k.segments().size() == 2 );
    const std::vector< FrameRow > rows = frame_rows( moon_pa_de440 );
    REQUIRE( rows.size() == 106 );
    // Largest |dR| and relative |dR_dot|, and each divided by its bound 8 eps |w| + 1e-14: the double rounding of the
    // angle w, which grows to 1.3e4 rad by 2150 (as the IAU models' prime meridian, spec 0008 test 2).
    double worst_r = 0.0;
    double worst_rate = 0.0;
    double worst_r_bound = 0.0;
    double worst_rate_bound = 0.0;
    double worst_split = 0.0;
    for ( const FrameRow& row : rows )
    {
        const tf::Epoch< tf::TimeScale::TDB > t = at_et( row.et );
        REQUIRE( tf::spk_et( t, 0.0 ) == row.et );
        const auto a = k.transform( moon_pa_de440, t );
        REQUIRE( a );
        const double bound = 8.0 * 2.220446049250313e-16 * std::abs( k.angles( moon_pa_de440, t ).value()[2] ) + 1e-14;
        const double dr = ( a->r - row.r ).cwiseAbs().maxCoeff();
        const double drate = ( a->r_dot - row.r_dot ).cwiseAbs().maxCoeff() / row.r_dot.cwiseAbs().maxCoeff();
        worst_r = std::max( worst_r, dr );
        worst_rate = std::max( worst_rate, drate );
        worst_r_bound = std::max( worst_r_bound, dr / bound );
        worst_rate_bound = std::max( worst_rate_bound, drate / bound );
        CHECK( ( a->r * a->r.transpose() - Mat3d::Identity() ).cwiseAbs().maxCoeff() < 1e-15 );
        // The tier-K view's answer is the host's, and an offset from a whole second the epoch's own.
        const auto direct = tf::pck_transform( k.table(), moon_pa_de440, t );
        REQUIRE( direct );
        CHECK( direct->r == a->r );
        CHECK( direct->r_dot == a->r_dot );
        const double whole = std::floor( row.et );
        const auto split = k.transform( moon_pa_de440, at_et( whole ), row.et - whole );
        REQUIRE( split );
        worst_split = std::max( worst_split, ( split->r - a->r ).cwiseAbs().maxCoeff() );
    }
    std::println(
        "\nMOON_PA_DE440 against SPICE's sxform ({} epochs 1950 to 2150 and the segments' boundary):", rows.size() );
    std::println(
        "  max |dR| {:.2e} ({:.2f} of 8 eps |w| + 1e-14), max |dR_dot| / |R_dot| {:.2e} ({:.2f}), max |dR| from a "
        "whole "
        "second's offset {:.2e}",
        worst_r, worst_r_bound, worst_rate, worst_rate_bound, worst_split );
    CHECK( worst_r_bound <= 1.0 );
    CHECK( worst_rate_bound <= 1.0 );
    CHECK( worst_split < 1e-13 );
}

TEST_CASE( "PCK: the angles, (1) and the rates on a synthetic file (spec 0034 section 2.1)", "[pck]" )
{
    const double init = -1000.0;
    const double intlen = 100.0;
    for ( const ByteOrder order : { ByteOrder::Little, ByteOrder::Big } )
    {
        auto bytes = write_spk( std::vector{ angle_segment( 99, init, intlen, 4 ) }, ByteOrder::Little, true );
        if ( order == ByteOrder::Big )
        {
            bytes = to_big_endian( bytes );
        }
        PckKernels k;
        const auto read = k.load_image( std::move( bytes ), "synthetic.bpc" );
        REQUIRE( read );
        // et -925: record 0, tau = ( -925 - ( -950 ) ) / 50 = 0.5.
        const auto t = at_et( -925.0 );
        const auto angles = k.angles( 99, t );
        REQUIRE( angles );
        CHECK( std::abs( ( *angles )[0] - 0.105 ) < 1e-16 );
        CHECK( std::abs( ( *angles )[1] - 0.21 ) < 1e-16 );
        CHECK( std::abs( ( *angles )[2] - 0.55 ) < 1e-16 );
        const auto a = k.transform( 99, t );
        REQUIRE( a );
        CHECK( ( a->r - euler( 0.105, 0.21, 0.55 ) ).cwiseAbs().maxCoeff() < 1e-15 );
        // The rates: the angles' slopes over the radius, against central differences of R.
        const double h = 1e-3;
        const Mat3d difference =
            ( k.transform( 99, t, h ).value().r - k.transform( 99, t, -h ).value().r ) / ( 2.0 * h );
        CHECK( ( a->r_dot - difference ).cwiseAbs().maxCoeff() < 1e-9 );
        const auto rates =
            k.angles( 99, t, lunorbit::math::Dual< double, lunorbit::math::Static< 1 > >::variable( 0.0, 0 ) );
        REQUIRE( rates );
        CHECK( std::abs( ( *rates )[2].d[0] - 0.5 / 50.0 ) < 1e-17 );
        // The next record: et -825, record 1, tau 0.5.
        CHECK( std::abs( k.angles( 99, at_et( -825.0 ) ).value()[0] - 1.105 ) < 1e-15 );
    }
}

TEST_CASE( "PCK: precedence, refused segments and errors (spec 0034 section 2.1)", "[pck]" )
{
    SECTION( "a later file's segment first, the frames listed" )
    {
        PckKernels k = loaded( { angle_segment( 99, -1000.0, 100.0, 4 ) } );
        auto later = angle_segment( 99, -900.0, 100.0, 1 );
        later.data[2] = 7.0; // phi's constant term in the later file
        REQUIRE( k.load_image(
            write_spk( std::vector{ later, angle_segment( 98, 0.0, 10.0, 1 ) }, ByteOrder::Little, true ),
            "later.bpc" ) );
        CHECK( k.angles( 99, at_et( -850.0 ) ).value()[0] == 7.0 );
        CHECK( std::abs( k.angles( 99, at_et( -950.0 ) ).value()[0] - 0.1 ) < 1e-16 );
        CHECK( k.frames() == std::vector< std::int32_t >{ 98, 99 } );
        CHECK( k.name( 1 ) == "later.bpc" );
    }
    SECTION( "types other than 2 and frames other than J2000 refused where evaluated, with their numbers" )
    {
        auto ecliptic = angle_segment( 97, 0.0, 10.0, 1 );
        ecliptic.frame = 17;
        const PckKernels k = loaded( { angle_segment( 99, 0.0, 10.0, 1, 3 ), ecliptic } );
        CHECK( k.segments()[0].status == DafError::UnsupportedType );
        const auto type3 = k.transform( 99, at_et( 5.0 ) );
        REQUIRE( !type3 );
        CHECK_THAT(
            type3.error().message,
            ContainsSubstring( "unsupported PCK segment type 3" ) && ContainsSubstring( "body frame 99" ) );
        const auto frame17 = k.transform( 97, at_et( 5.0 ) );
        REQUIRE( !frame17 );
        CHECK_THAT( frame17.error().message, ContainsSubstring( "unsupported reference frame 17" ) );
        CHECK( tf::pck_transform( k.table(), 99, at_et( 5.0 ) ).error() == DafError::UnsupportedType );
    }
    SECTION( "outside the coverage, a frame not held" )
    {
        const PckKernels k = loaded( { angle_segment( 99, 0.0, 10.0, 1 ) } );
        const auto late = k.transform( 99, at_et( 10.5 ) );
        REQUIRE( !late );
        CHECK_THAT( late.error().message, ContainsSubstring( "no orientation data for the body frame 99" ) );
        CHECK( tf::pck_angles( k.table(), 98, at_et( 5.0 ), 0.0 ).error() == DafError::NoCoverage );
        CHECK( k.transform( 99, at_et( 10.0 ) ) ); // the segment's end is covered
    }
    SECTION( "an SPK is no PCK and a PCK no SPK" )
    {
        PckKernels k;
        TestSegment spk = angle_segment( 301, 0.0, 10.0, 1 );
        spk.center = 3;
        const auto as_pck = k.load_image( write_spk( std::vector{ spk }, ByteOrder::Little ), "de.bsp" );
        REQUIRE( !as_pck );
        CHECK_THAT( as_pck.error().message, ContainsSubstring( "de.bsp: DAF is not a binary PCK file" ) );
        tf::SpkKernels s;
        const auto as_spk = s.load_image(
            write_spk( std::vector{ angle_segment( 99, 0.0, 10.0, 1 ) }, ByteOrder::Little, true ), "m.bpc" );
        REQUIRE( !as_spk );
        CHECK_THAT( as_spk.error().message, ContainsSubstring( "DAF is not an SPK file" ) );
        const auto missing = k.load_file( "/nonexistent/moon.bpc" );
        REQUIRE( !missing );
        CHECK_THAT( missing.error().message, ContainsSubstring( "cannot open" ) );
    }
}

TEST_CASE( "Frame kernels: the Moon's mean Earth frame and the aliases against SPICE (spec 0034 test 2)", "[pck]" )
{
    const PckKernels& k = moon_pa();
    const tf::TextKernel& fk = moon_fk();
    for ( const auto& [id, name] :
          { std::pair{ 31009, "MOON_ME_DE440_ME421" }, std::pair{ 31000, "MOON_PA" }, std::pair{ 31001, "MOON_ME" } } )
    {
        const auto frame = tf::pck_frame( fk, name );
        REQUIRE( frame );
        CHECK( frame->pck == moon_pa_de440 );
        CHECK( tf::frame_id( fk, name ).value() == id );
        const std::vector< FrameRow > rows = frame_rows( id );
        REQUIRE( rows.size() == 106 );
        double worst = 0.0;
        double worst_rate = 0.0;
        for ( const FrameRow& row : rows )
        {
            const auto t = at_et( row.et );
            const auto a = k.transform( *frame, t );
            REQUIRE( a );
            const double bound = 8.0 * eps * std::abs( k.angles( moon_pa_de440, t ).value()[2] ) + 1e-14;
            worst = std::max( worst, ( a->r - row.r ).cwiseAbs().maxCoeff() / bound );
            worst_rate = std::max(
                worst_rate, ( a->r_dot - row.r_dot ).cwiseAbs().maxCoeff() / row.r_dot.cwiseAbs().maxCoeff() / bound );
        }
        std::println(
            "{} ({}) against SPICE: |dR| {:.2f} and |dR_dot| / |R_dot| {:.2f} of 8 eps |w| + 1e-14", name, id, worst,
            worst_rate );
        CHECK( worst <= 1.0 );
        CHECK( worst_rate <= 1.0 );
    }
    // The PA-ME angle: 0.028863 deg, 875.2 m on the Moon's surface (1737.4 km).
    const Mat3d m = tf::pck_frame( fk, "MOON_ME" ).value().fixed;
    const double angle = std::acos( std::clamp( ( m.trace() - 1.0 ) / 2.0, -1.0, 1.0 ) );
    CHECK( std::abs( angle * 180.0 / std::numbers::pi - 0.028863 ) < 1e-6 );
    CHECK( std::abs( angle * 1737.4e3 - 875.2 ) < 0.05 );
    CHECK( tf::pck_frame( fk, "MOON_PA" ).value().fixed == Mat3d::Identity() );
}

TEST_CASE( "Frame kernels: IAU_MOON against the mean Earth frame, 2000 to 2040 (spec 0034 test 3)", "[pck]" )
{
    const PckKernels& k = moon_pa();
    const auto me = tf::pck_frame( moon_fk(), "MOON_ME" ).value();
    const auto iau = tf::iau_orientation( tf::read_text_kernel( LUNORBIT_PCK_PATH ).value(), 301 ).value();
    double sum = 0.0;
    double largest = 0.0;
    std::size_t n = 0;
    // Daily from 2000-01-01 to 2040-01-01: the angle between the two frames, along a great circle of 1737.4 km.
    for ( int day = 0; day <= 14610; ++day )
    {
        const auto t = at_et( -43200.0 + 86400.0 * day );
        const Mat3d d = tf::iau_transform( iau, t ).r * k.transform( me, t ).value().r.transpose();
        const lunorbit::Vec3d axis{ d( 1, 2 ) - d( 2, 1 ), d( 2, 0 ) - d( 0, 2 ), d( 0, 1 ) - d( 1, 0 ) };
        const double metres = std::asin( axis.norm() / 2.0 ) * 1737.4e3;
        sum += metres;
        largest = std::max( largest, metres );
        ++n;
    }
    std::println(
        "IAU_MOON against MOON_ME, daily 2000 to 2040: mean {:.1f} m, largest {:.1f} m",
        sum / static_cast< double >( n ), largest );
    // The frame kernel's comments: about 72 m on average, an amplitude of about 155 m.
    CHECK( std::abs( sum / static_cast< double >( n ) - 72.0 ) < 5.0 );
    CHECK( std::abs( largest - 155.0 ) < 10.0 );
}

TEST_CASE( "Frame kernels: TK frames in their forms against SPICE, and the errors (spec 0034 section 2.2)", "[pck]" )
{
    const PckKernels& k = moon_pa();
    tf::TextKernel fk = moon_fk();
    const auto test = tf::read_text_kernel( LUNORBIT_TEST_FRAMES_PATH ).value();
    for ( const auto& [key, value] : test.values )
    {
        fk.values[key] = value;
    }
    for ( const auto& [id, name, pck] :
          { std::tuple{ 1400001, "TEST_MATRIX", 0 }, std::tuple{ 1400002, "TEST_ANGLES", 0 },
            std::tuple{ 1400003, "TEST_ON_ME", moon_pa_de440 }, std::tuple{ 1400004, "TEST_BY_NAME", moon_pa_de440 },
            std::tuple{ 1400005, "TEST_ECLIPTIC", 0 } } )
    {
        const auto frame = tf::pck_frame( fk, id );
        REQUIRE( frame );
        CHECK( frame->pck == pck );
        double worst = 0.0;
        for ( const FrameRow& row : frame_rows( id ) )
        {
            const auto a = k.transform( *frame, at_et( row.et ) );
            REQUIRE( a );
            worst = std::max( worst, ( a->r - row.r ).cwiseAbs().maxCoeff() );
            worst = std::max( worst, ( a->r_dot - row.r_dot ).cwiseAbs().maxCoeff() * 1e6 );
        }
        INFO( name );
        std::println( "{} ({}) against SPICE: |dR| and |dR_dot| x 1e6 s {:.2e}", name, id, worst );
        CHECK( worst < ( pck == 0 ? 1e-15 : 2e-11 ) );
    }
}

TEST_CASE( "Frame kernels: the errors name the frame and the key (spec 0034 section 2.2)", "[pck]" )
{
    const auto kernel = []( std::string_view data )
    {
        return tf::parse_text_kernel(
                   std::string{ "\\begindata\n" } + std::string{ data } + "\n\\begintext\n", "test.tf" )
            .value();
    };
    const auto message = [&]( std::string_view data, std::string_view name )
    {
        const auto f = tf::pck_frame( kernel( data ), name );
        REQUIRE( !f );
        return f.error().message;
    };
    const std::string tk = "FRAME_A = 9001\nFRAME_9001_NAME = 'A'\nFRAME_9001_CLASS = 4\n";
    CHECK_THAT( message( tk, "B" ), ContainsSubstring( "frame 'B' is not defined (FRAME_B missing)" ) );
    CHECK_THAT( message( "FRAME_A = 9001", "A" ), ContainsSubstring( "FRAME_9001_CLASS missing" ) );
    CHECK_THAT( message( tk, "A" ), ContainsSubstring( "frame A (9001): TKFRAME_9001_SPEC missing" ) );
    CHECK_THAT(
        message( tk + "TKFRAME_9001_SPEC = 'QUATERNION'", "A" ),
        ContainsSubstring( "'QUATERNION' is not read ('ANGLES' and 'MATRIX' are)" ) );
    CHECK_THAT(
        message( tk + "TKFRAME_9001_SPEC = 'MATRIX'\nTKFRAME_9001_MATRIX = ( 1 0 0 )", "A" ),
        ContainsSubstring( "TKFRAME_9001_MATRIX is not 9 numbers" ) );
    const std::string angles = tk + "TKFRAME_9001_SPEC = 'ANGLES'\nTKFRAME_9001_ANGLES = ( 1 2 3 )\n";
    CHECK_THAT(
        message( angles + "TKFRAME_9001_AXES = ( 1 2 3 )\nTKFRAME_9001_UNITS = 'FURLONGS'", "A" ),
        ContainsSubstring( "TKFRAME_9001_UNITS missing or not an angle's unit" ) );
    CHECK_THAT(
        message( angles + "TKFRAME_9001_AXES = ( 1 2 4 )\nTKFRAME_9001_UNITS = 'DEGREES'", "A" ),
        ContainsSubstring( "TKFRAME_9001_AXES must be 1, 2 or 3" ) );
    const std::string complete = angles + "TKFRAME_9001_AXES = ( 1 2 3 )\nTKFRAME_9001_UNITS = 'DEGREES'\n";
    CHECK_THAT( message( complete, "A" ), ContainsSubstring( "TKFRAME_9001_RELATIVE missing" ) );
    CHECK_THAT(
        message( complete + "TKFRAME_9001_RELATIVE = 'A'", "A" ),
        ContainsSubstring( "more than 16 TK frames relative to one another (a cycle?)" ) );
    CHECK_THAT(
        message( complete + "TKFRAME_9001_RELATIVE = 'C'\nFRAME_C = 9002\nFRAME_9002_CLASS = 3", "A" ),
        ContainsSubstring( "class 3 is not read (2, a PCK frame, and 4, a TK frame, are)" ) );
    CHECK_THAT(
        message( "FRAME_P = 9003\nFRAME_9003_NAME = 'P'\nFRAME_9003_CLASS = 2", "P" ),
        ContainsSubstring( "frame P (9003): FRAME_9003_CLASS_ID missing" ) );
    // J2000 and ECLIPJ2000 are built in; a frame fixed in ICRF has no PCK frame.
    const auto icrf = tf::pck_frame( kernel( complete + "TKFRAME_9001_RELATIVE = 'J2000'" ), "a" );
    REQUIRE( icrf );
    CHECK( icrf->pck == 0 );
    CHECK( ( icrf->fixed * icrf->fixed.transpose() - Mat3d::Identity() ).cwiseAbs().maxCoeff() < 1e-15 );
    CHECK( tf::frame_id( kernel( "" ), "ECLIPJ2000" ).value() == 17 );
}

} // namespace lunorbit_unity_id
