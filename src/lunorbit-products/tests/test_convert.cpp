// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// An ephemeris converted (spec 0025 tests 1 to 3 and 7): the frame against the product written directly in it, the
// step against the prediction and the ephemeris's own states, the window, the covariances and the segments; several
// ephemerides joined.
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/products/host/convert.hpp"

#include "conversion_test_orbit.hpp"

namespace lunorbit_unity_id
{

using namespace lunorbit;
using namespace lunorbit::products;
using namespace conversion_test;
using estimation::CovarianceFrame;
using estimation::OemFrame;

namespace
{

// The two messages state by state and covariance by covariance: the largest differences of the positions [km], of
// the velocities [km/s] and of the covariances' elements (relative to each matrix's largest).
struct Difference
{
    double position{ 0.0 };
    double velocity{ 0.0 };
    double covariance{ 0.0 };
};

Difference difference( const tf::Oem& a, const tf::Oem& b )
{
    Difference out;
    REQUIRE( a.segments.size() == b.segments.size() );
    for ( std::size_t k = 0; k < a.segments.size(); ++k )
    {
        const tf::OemSegment& s = a.segments[k];
        const tf::OemSegment& t = b.segments[k];
        REQUIRE( s.states.size() == t.states.size() );
        REQUIRE( s.covariances.size() == t.covariances.size() );
        CHECK( s.metadata.ref_frame == t.metadata.ref_frame );
        for ( std::size_t i = 0; i < s.states.size(); ++i )
        {
            REQUIRE(
                tf::detail::calendar_offset( s.states[i].epoch ) == tf::detail::calendar_offset( t.states[i].epoch ) );
            const Vec6d d = s.states[i].x - t.states[i].x;
            out.position = std::max( out.position, d.head< 3 >().norm() );
            out.velocity = std::max( out.velocity, d.tail< 3 >().norm() );
        }
        for ( std::size_t i = 0; i < s.covariances.size(); ++i )
        {
            REQUIRE(
                tf::detail::calendar_offset( s.covariances[i].epoch ) ==
                tf::detail::calendar_offset( t.covariances[i].epoch ) );
            CHECK( s.covariances[i].frame == t.covariances[i].frame );
            const double size = t.covariances[i].matrix.cwiseAbs().maxCoeff();
            out.covariance = std::max(
                out.covariance, ( s.covariances[i].matrix - t.covariances[i].matrix ).cwiseAbs().maxCoeff() / size );
        }
    }
    return out;
}

Conversion converted( const tf::Oem& oem, const ConversionSettings& settings )
{
    const tf::EarthOrientationTable table = model().earth_orientation();
    auto out = convert_oem( oem, settings, &table );
    INFO( ( out ? std::string{} : out.error().message ) );
    REQUIRE( out );
    // What is written passes the writer's checks (spec 0017).
    const auto text = tf::format_oem( out->oem );
    INFO( ( text ? std::string{} : text.error().message ) );
    REQUIRE( text );
    return std::move( *out );
}

} // namespace

TEST_CASE( "Conversion: the frame, against the product written directly (spec 0025 test 1)", "[products][convert]" )
{
    for ( const CovarianceFrame frame : { CovarianceFrame::Rtn, CovarianceFrame::Reference } )
    {
        const tf::Oem gcrf = product( coast(), OemFrame::Gcrf, frame );
        const tf::Oem itrf = product( coast(), OemFrame::Itrf, frame );
        REQUIRE( gcrf.segments[0].covariances.size() > 30 );

        const Conversion to_itrf = converted( gcrf, { .frame = FrameChoice::Itrf } );
        CHECK( to_itrf.oem.segments[0].metadata.ref_frame == "ITRF2000" );
        CHECK( to_itrf.states == gcrf.segments[0].states.size() );
        CHECK( to_itrf.covariances == gcrf.segments[0].covariances.size() );
        const Difference a = difference( to_itrf.oem, itrf );
        UNSCOPED_INFO( "to ITRF: " << a.position << " km, " << a.velocity << " km/s, covariance " << a.covariance );
        CHECK( a.position < 1e-9 );
        CHECK( a.velocity < 1e-12 );
        CHECK( a.covariance < 1e-9 );

        const Conversion to_gcrf = converted( itrf, { .frame = FrameChoice::Gcrf } );
        CHECK( to_gcrf.oem.segments[0].metadata.ref_frame == "GCRF" );
        const Difference b = difference( to_gcrf.oem, gcrf );
        UNSCOPED_INFO( "to GCRF: " << b.position << " km, " << b.velocity << " km/s, covariance " << b.covariance );
        CHECK( b.position < 1e-9 );
        CHECK( b.velocity < 1e-12 );
        CHECK( b.covariance < 1e-9 );

        // A frame of the kind asked for stays as it is, bit for bit, with its label; so does everything with no
        // frame asked for.
        for ( const FrameChoice same : { FrameChoice::Itrf, FrameChoice::Same } )
        {
            const Difference c = difference( converted( itrf, { .frame = same } ).oem, itrf );
            CHECK( c.position == 0.0 );
            CHECK( c.velocity == 0.0 );
            CHECK( c.covariance == 0.0 );
        }
    }
    // The same states written in EME2000 (eq. (2a)): the GCRF's file without the Earth orientation, and the ITRF's.
    for ( const CovarianceFrame frame : { CovarianceFrame::Rtn, CovarianceFrame::Reference } )
    {
        const tf::Oem given = product( coast(), OemFrame::Gcrf, frame );
        tf::Oem turned = given;
        const lunorbit::Mat3d bias = tf::gcrf_to_eme2000();
        lunorbit::Mat6d both = lunorbit::Mat6d::Zero();
        both.topLeftCorner< 3, 3 >() = bias;
        both.bottomRightCorner< 3, 3 >() = bias;
        for ( tf::OemSegment& s : turned.segments )
        {
            s.metadata.ref_frame = "EME2000";
            for ( tf::OemState& x : s.states )
            {
                x.x = Vec6d{ both * x.x };
            }
            for ( tf::OemCovariance& c : s.covariances )
            {
                if ( frame == CovarianceFrame::Reference )
                {
                    c.matrix = lunorbit::Mat6d{ both * c.matrix * both.transpose() };
                }
            }
        }
        // The bias is 0.8 m at this height: a message read without it would be that far off.
        CHECK( ( turned.segments[0].states[0].x - given.segments[0].states[0].x ).head< 3 >().norm() > 1e-4 );
        const auto back = convert_oem( turned, { .frame = FrameChoice::Gcrf } );
        REQUIRE( back );
        CHECK( back->oem.segments[0].metadata.ref_frame == "GCRF" );
        const Difference a = difference( back->oem, given );
        const Difference b = difference(
            converted( turned, { .frame = FrameChoice::Itrf } ).oem, product( coast(), OemFrame::Itrf, frame ) );
        for ( const Difference& d : { a, b } )
        {
            UNSCOPED_INFO( "EME2000: " << d.position << " km, " << d.velocity << " km/s, covariance " << d.covariance );
            CHECK( d.position < 1e-9 );
            CHECK( d.velocity < 1e-12 );
            CHECK( d.covariance < 1e-9 );
        }
        CHECK_FALSE( convert_oem( turned, { .frame = FrameChoice::Itrf } ) ); // this one turns with the Earth
    }
    // The header: the originator given or the ephemeris's, the comment added, version 3.0.
    const tf::Oem gcrf = product( coast(), OemFrame::Gcrf, CovarianceFrame::Rtn );
    const Conversion named = converted( gcrf, { .originator = "LUNA SPACE", .comments = { "Converted" } } );
    CHECK( named.oem.header.originator == "LUNA SPACE" );
    CHECK( named.oem.header.comments.back() == "Converted" );
    CHECK( named.oem.header.version == "3.0" );
    CHECK( converted( gcrf, {} ).oem.header.originator == "LUNORBIT" );
    // What is not converted: a frame change without the Earth orientation; another frame; another covariance frame.
    CHECK_FALSE( convert_oem( gcrf, { .frame = FrameChoice::Itrf } ) );
    const tf::EarthOrientationTable table = model().earth_orientation();
    tf::Oem other = gcrf;
    other.segments[0].metadata.ref_frame = "TEME";
    CHECK_FALSE( convert_oem( other, { .frame = FrameChoice::Itrf }, &table ) );
    CHECK( convert_oem( other, { .step = 120 }, &table ) ); // in step alone it is
    other = gcrf;
    other.segments[0].covariances[0].frame = "TNW";
    CHECK_FALSE( convert_oem( other, { .frame = FrameChoice::Itrf }, &table ) );
    CHECK( convert_oem( other, { .frame = FrameChoice::Itrf, .covariance = false }, &table ) );
}

TEST_CASE( "Conversion: the step (spec 0025 test 2)", "[products][convert]" )
{
    const tf::Oem minute = product( coast(), OemFrame::Gcrf, CovarianceFrame::Rtn );
    const tf::OemSegment& source = minute.segments[0];

    // Finer: the prediction written at 10 s, within the interpolation's error.
    const tf::Oem truth = product( coast(), OemFrame::Gcrf, CovarianceFrame::Rtn, 10 );
    const Conversion fine = converted( minute, { .step = 10, .covariance = false } );
    const tf::OemSegment& f = fine.oem.segments[0];
    // From the ephemeris's first tag to its last: the prediction's last 50 s lie after it.
    REQUIRE( f.states.size() + 5 == truth.segments[0].states.size() );
    double worst = 0.0;
    for ( std::size_t i = 0; i < f.states.size(); ++i )
    {
        const tf::Duration label = tf::detail::calendar_offset( f.states[i].epoch );
        CHECK( label.attoseconds() == 0 );
        CHECK( label.seconds() % 10 == 0 );
        REQUIRE( label == tf::detail::calendar_offset( truth.segments[0].states[i].epoch ) );
        worst = std::max( worst, ( f.states[i].x - truth.segments[0].states[i].x ).head< 3 >().norm() );
    }
    UNSCOPED_INFO( "10 s from 60 s: " << 1e6 * worst << " mm" );
    CHECK( worst < 1e-6 );
    CHECK( f.covariances.empty() );
    CHECK( f.covariance_comments.empty() );

    // Coarser: every state one of the ephemeris's own, bit for bit; the covariances those between the first and
    // the last tag.
    const Conversion coarse = converted( minute, { .step = 300 } );
    const tf::OemSegment& c = coarse.oem.segments[0];
    CHECK( c.states.size() == 36 ); // three hours from 05:58:50.8 UTC: 06:00 to 08:55
    std::size_t found = 0;
    for ( const tf::OemState& x : c.states )
    {
        const tf::Duration label = tf::detail::calendar_offset( x.epoch );
        CHECK( label.seconds() % 300 == 0 );
        for ( const tf::OemState& y : source.states )
        {
            if ( tf::detail::calendar_offset( y.epoch ) == label )
            {
                CHECK( ( x.x - y.x ).cwiseAbs().maxCoeff() == 0.0 );
                ++found;
            }
        }
    }
    CHECK( found == c.states.size() );
    std::size_t inside = 0;
    for ( const tf::OemCovariance& p : source.covariances )
    {
        const tf::Duration at = tf::detail::calendar_offset( p.epoch );
        if ( !( at < tf::detail::calendar_offset( c.states.front().epoch ) ) &&
             !( tf::detail::calendar_offset( c.states.back().epoch ) < at ) )
        {
            REQUIRE( inside < c.covariances.size() );
            CHECK( ( c.covariances[inside].matrix - p.matrix ).cwiseAbs().maxCoeff() == 0.0 );
            ++inside;
        }
    }
    CHECK( inside == c.covariances.size() );
    CHECK( inside + 1 >= source.covariances.size() ); // all but one before the first tag written
    CHECK( c.metadata.interpolation_degree == source.metadata.interpolation_degree );
    CHECK(
        tf::detail::calendar_offset( c.metadata.start_time ) == tf::detail::calendar_offset( c.states.front().epoch ) );
    CHECK(
        tf::detail::calendar_offset( c.metadata.stop_time ) == tf::detail::calendar_offset( c.states.back().epoch ) );
    // A step and a frame together: the ITRF product at the same tags.
    const tf::Oem itrf = product( coast(), OemFrame::Itrf, CovarianceFrame::Rtn, 300 );
    const Conversion both = converted( minute, { .frame = FrameChoice::Itrf, .step = 300, .covariance = false } );
    REQUIRE( both.oem.segments[0].states.size() == itrf.segments[0].states.size() );
    for ( std::size_t i = 0; i < itrf.segments[0].states.size(); ++i )
    {
        CHECK( ( both.oem.segments[0].states[i].x - itrf.segments[0].states[i].x ).head< 3 >().norm() < 1e-9 );
    }
    CHECK_FALSE( convert_oem( minute, { .step = -1 } ) );
}

TEST_CASE( "Conversion: the window, the covariance, the segments (spec 0025 test 3)", "[products][convert]" )
{
    const tf::Oem whole = product( burnt(), OemFrame::Gcrf, CovarianceFrame::Rtn );
    REQUIRE( whole.segments.size() == 2 );
    const std::size_t before = whole.segments[0].states.size();
    const std::size_t after = whole.segments[1].states.size();

    // As it is: the two segments, every state and covariance.
    const Conversion same = converted( whole, {} );
    CHECK( same.oem.segments.size() == 2 );
    CHECK( same.states == before + after );
    CHECK( difference( same.oem, whole ).position == 0.0 );

    // A window from half an hour to an hour and a half: cut at the tags inside it, across the burn.
    const Tdb from = start() + tf::Duration::from_minutes( 30 );
    const Tdb to = start() + tf::Duration::from_minutes( 90 );
    const Conversion cut = converted( whole, { .start = from, .end = to } );
    REQUIRE( cut.oem.segments.size() == 2 );
    CHECK( cut.states == 60 ); // a tag a minute over an hour whose ends are no tags
    const auto epoch = []( const tf::OemState& x ) { return tf::oem_epoch( x.epoch, "UTC" ).value(); };
    CHECK( !( epoch( cut.oem.segments[0].states.front() ) < from ) );
    CHECK( ( epoch( cut.oem.segments[0].states.front() ) - from ).to_seconds() < 60.0 );
    CHECK( !( to < epoch( cut.oem.segments[1].states.back() ) ) );
    CHECK( epoch( cut.oem.segments[0].states.back() ) < burn() );
    CHECK( burn() < epoch( cut.oem.segments[1].states.front() ) );
    CHECK( cut.covariances > 8 );
    CHECK( converted( whole, { .covariance = false, .start = from, .end = to } ).covariances == 0 );

    // A window after the burn: the first segment is left out.
    const Conversion late = converted( whole, { .start = burn() + tf::Duration::from_minutes( 5 ) } );
    REQUIRE( late.oem.segments.size() == 1 );
    CHECK( late.states < after );

    // A window that leaves the first segment three states: its degree is lowered to two.
    const Conversion few = converted( whole, { .start = burn() - tf::Duration::from_seconds( 150 ) } );
    REQUIRE( few.oem.segments.size() == 2 );
    CHECK( few.oem.segments[0].states.size() == 3 );
    CHECK( few.oem.segments[0].metadata.interpolation_degree == 2 );
    CHECK( few.oem.segments[1].metadata.interpolation_degree == whole.segments[1].metadata.interpolation_degree );
    // One state: no interpolation.
    const Conversion one = converted(
        whole,
        { .start = burn() - tf::Duration::from_seconds( 30 ), .end = burn() - tf::Duration::from_seconds( 1 ) } );
    REQUIRE( one.oem.segments.size() == 1 );
    CHECK( one.states == 1 );
    CHECK( one.oem.segments[0].metadata.interpolation.empty() );

    // Outside the ephemeris, or a window that does not end after it starts: an error.
    CHECK_FALSE( convert_oem( whole, { .start = start() + tf::Duration::from_hours( 4 ) } ) );
    CHECK_FALSE( convert_oem( whole, { .start = to, .end = from } ) );
    // A step on an ephemeris with a burn: the grid in each segment, nothing across.
    const Conversion stepped = converted( whole, { .step = 120 } );
    REQUIRE( stepped.oem.segments.size() == 2 );
    CHECK( epoch( stepped.oem.segments[0].states.back() ) < burn() );
    CHECK( burn() < epoch( stepped.oem.segments[1].states.front() ) );
}

TEST_CASE( "Conversion: several ephemerides joined (spec 0025 test 7)", "[products][convert]" )
{
    const tf::Oem whole = product( coast(), OemFrame::Gcrf, CovarianceFrame::Rtn );
    const tf::OemSegment& w = whole.segments[0];
    const tf::EarthOrientationTable table = model().earth_orientation();
    const auto epoch = []( const tf::OemState& x ) { return tf::oem_epoch( x.epoch, "UTC" ).value(); };
    // Three pieces of one ephemeris, their ends at two of its tags: a tag at an end belongs to the later piece.
    const Tdb first_end = epoch( w.states[31] );
    const Tdb second_end = epoch( w.states[106] );
    const std::vector< EphemerisPiece > pieces{ { .oem = &whole, .end = first_end },
                                                { .oem = &whole, .start = first_end, .end = second_end },
                                                { .oem = &whole, .start = second_end } };
    const auto joined = join_oems( pieces, {} );
    INFO( ( joined ? std::string{} : joined.error().message ) );
    REQUIRE( joined );
    REQUIRE( joined->oem.segments.size() == 3 );
    CHECK( joined->oem.segments[0].states.size() == 31 );
    CHECK( joined->oem.segments[1].states.size() == 75 );
    CHECK( joined->states == w.states.size() );
    CHECK( joined->covariances == w.covariances.size() );
    CHECK( tf::format_oem( joined->oem ) );
    std::size_t i = 0;
    for ( const tf::OemSegment& s : joined->oem.segments )
    {
        CHECK(
            tf::detail::calendar_offset( s.metadata.start_time ) ==
            tf::detail::calendar_offset( s.states.front().epoch ) );
        for ( const tf::OemState& x : s.states )
        {
            REQUIRE( i < w.states.size() );
            CHECK( tf::detail::calendar_offset( x.epoch ) == tf::detail::calendar_offset( w.states[i].epoch ) );
            CHECK( ( x.x - w.states[i].x ).cwiseAbs().maxCoeff() == 0.0 );
            ++i;
        }
    }
    CHECK( i == w.states.size() );

    // With a frame and a step: the whole ephemeris converted so, in three segments.
    const ConversionSettings settings{ .frame = FrameChoice::Itrf, .step = 300 };
    const auto stepped = join_oems( pieces, settings, &table );
    const auto reference = convert_oem( whole, settings, &table );
    REQUIRE( stepped );
    REQUIRE( reference );
    CHECK( stepped->oem.segments.size() == 3 );
    CHECK( stepped->states == reference->states );
    // A covariance between one piece's last state written and the next piece's first is in neither: one at each
    // of the two ends here.
    CHECK( stepped->covariances + 2 == reference->covariances );
    i = 0;
    for ( const tf::OemSegment& s : stepped->oem.segments )
    {
        CHECK( s.metadata.ref_frame == "ITRF2000" );
        for ( const tf::OemState& x : s.states )
        {
            CHECK( ( x.x - reference->oem.segments[0].states[i].x ).cwiseAbs().maxCoeff() == 0.0 );
            ++i;
        }
    }

    // Inside the settings' window: a piece wholly outside it is left out, the others are cut.
    const auto cut = join_oems( pieces, { .start = epoch( w.states[10] ), .end = epoch( w.states[40] ) } );
    REQUIRE( cut );
    REQUIRE( cut->oem.segments.size() == 2 );
    CHECK( cut->oem.segments[0].states.size() == 21 ); // tags 10 to 30
    CHECK( cut->oem.segments[1].states.size() == 10 ); // tags 31 to 40, the window's end included
    // Pieces of two ephemerides: the second with a burn inside its piece keeps its two segments.
    const tf::Oem other = product( burnt(), OemFrame::Gcrf, CovarianceFrame::Rtn );
    const auto mixed = join_oems(
        { { .oem = &whole, .end = first_end }, { .oem = &other, .start = first_end, .end = second_end } }, {} );
    REQUIRE( mixed );
    CHECK( mixed->oem.segments.size() == 3 );
    CHECK( mixed->oem.header.originator == "LUNORBIT" );

    // The pieces follow one another: out of order, overlapping, or ending before they start is an error.
    CHECK_FALSE( join_oems( { pieces[1], pieces[0] }, {} ) );
    CHECK_FALSE( join_oems( { { .oem = &whole }, pieces[1] }, {} ) );
    CHECK_FALSE( join_oems( { { .oem = &whole, .start = second_end, .end = first_end } }, {} ) );
    CHECK_FALSE( join_oems( {}, {} ) );
}

} // namespace lunorbit_unity_id
