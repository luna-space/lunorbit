// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in the headers below.
#include "lunorbit/products/host/convert.hpp"
#include "lunorbit/products/host/events.hpp"
#include "lunorbit/products/host/omm.hpp"
#include "lunorbit/products/host/opm.hpp"
#include "lunorbit/products/host/passes.hpp"
#include "lunorbit/products/host/tle.hpp"
#include "lunorbit/products/host/tle_fit.hpp"
#include "lunorbit/products/host/universe.hpp"

namespace lunorbit::products
{

std::expected< Conversion, Error > convert_oem(
    const time_frames::Oem& oem, const ConversionSettings& settings, const time_frames::EarthOrientationTable* table )
{
    using namespace detail::convert_impl;
    if ( const auto e = settings_error( settings ) )
    {
        return std::unexpected{ *e };
    }
    Conversion out;
    if ( auto ok = append_segments( oem, settings, Window{ .start = settings.start, .end = settings.end }, table, out );
         !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( out.oem.segments.empty() )
    {
        return std::unexpected{ error(
            "no state of the ephemeris is written: none inside the window or on the grid" ) };
    }
    out.oem.header = header_of( oem.header, oem.header.version == "2.0", settings );
    return out;
}

std::expected< Conversion, Error > join_oems(
    const std::vector< EphemerisPiece >& pieces, const ConversionSettings& settings,
    const time_frames::EarthOrientationTable* table )
{
    using namespace detail::convert_impl;
    if ( const auto e = settings_error( settings ) )
    {
        return std::unexpected{ *e };
    }
    Conversion out;
    bool version_2 = !pieces.empty();
    for ( std::size_t k = 0; k < pieces.size(); ++k )
    {
        const EphemerisPiece& piece = pieces[k];
        if ( piece.oem == nullptr || ( piece.start && piece.end && !( *piece.start < *piece.end ) ) )
        {
            return std::unexpected{ error( std::format( "piece {}: it must end after it starts", k ) ) };
        }
        version_2 = version_2 && piece.oem->header.version == "2.0";
        const auto window = window_of( piece, settings );
        if ( !window )
        {
            continue; // outside the window
        }
        const std::size_t before = out.oem.segments.size();
        if ( auto ok = append_segments( *piece.oem, settings, *window, table, out ); !ok )
        {
            return std::unexpected{ error( std::format( "piece {}: {}", k, ok.error().message ) ) };
        }
        if ( before == 0 || out.oem.segments.size() == before )
        {
            continue;
        }
        // The pieces follow one another: nothing of this one at or before the last state written.
        const auto last = epoch_of( out.oem.segments[before - 1], true );
        const auto first = epoch_of( out.oem.segments[before], false );
        if ( !last || !first )
        {
            return std::unexpected{ last ? first.error() : last.error() };
        }
        if ( !( *last < *first ) )
        {
            return std::unexpected{ error(
                std::format(
                    "piece {} begins at {}, not after {}: the pieces must follow one another", k, *first, *last ) ) };
        }
    }
    if ( out.oem.segments.empty() )
    {
        return std::unexpected{ error(
            "no state of the ephemerides is written: none inside the window or on the grid" ) };
    }
    out.oem.header = header_of( pieces.front().oem->header, version_2, settings );
    return out;
}

} // namespace lunorbit::products

namespace lunorbit::products
{

std::expected< OrbitEvents, Error > find_orbit_events(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, const EventSettings& settings )
{
    namespace impl = detail::events_impl;
    if ( !orbit.has_orientation() )
    {
        return std::unexpected{ impl::error( "the events need the Earth orientation" ) };
    }
    const auto blocks = impl::blocks_of( orbit, kernels, settings );
    if ( !blocks )
    {
        return std::unexpected{ blocks.error() };
    }
    OrbitEvents out;
    std::int32_t number = settings.first_orbit - 1; // of the orbit under way
    // The ascending nodes of each block, as indices into out.nodes: an orbit lies inside one block.
    std::vector< std::vector< std::size_t > > ascending;
    for ( const impl::Block& block : *blocks )
    {
        impl::eclipses_of( block, out.eclipses );
        ascending.emplace_back();
        for ( const impl::Crossing& c : block.crossings )
        {
            if ( c.kind != impl::Kind::Node )
            {
                continue;
            }
            auto node = impl::node_of( orbit, kernels, c );
            if ( !node )
            {
                return std::unexpected{ node.error() };
            }
            if ( node->ascending )
            {
                ++number;
                ascending.back().push_back( out.nodes.size() );
            }
            node->orbit = number;
            out.nodes.push_back( *node );
        }
    }
    for ( const auto& block : ascending )
    {
        for ( std::size_t k = 0; k + 1 < block.size(); ++k )
        {
            const Node& a = out.nodes[block[k]];
            const Node& b = out.nodes[block[k + 1]];
            Revolution r{ .number = a.orbit,
                          .start = a.epoch,
                          .end = b.epoch,
                          .period = ( b.epoch - a.epoch ).to_seconds(),
                          .beta = a.beta };
            for ( const Eclipse& e : out.eclipses )
            {
                r.eclipse += impl::overlap( e.start, e.end, a.epoch, b.epoch );
                if ( e.umbra )
                {
                    r.umbra += impl::overlap( e.umbra->first, e.umbra->second, a.epoch, b.epoch );
                }
            }
            r.sunlit_share = 1.0 - r.eclipse / r.period;
            out.orbits.push_back( r );
        }
    }
    return out;
}

std::expected< std::vector< GroundPoint >, Error > ground_track(
    const Orbit& orbit, const time_frames::SpkKernels& kernels, const Duration& step, const std::optional< Tdb >& start,
    const std::optional< Tdb >& end )
{
    namespace impl = detail::events_impl;
    if ( !orbit.has_orientation() )
    {
        return std::unexpected{ impl::error( "the ground track needs the Earth orientation" ) };
    }
    const double h = step.to_seconds();
    if ( !( h > 0.0 ) )
    {
        return std::unexpected{ impl::error( "the ground track's step must be positive" ) };
    }
    std::vector< GroundPoint > out;
    for ( const impl::Interval& i :
          detail::passes_impl::intervals_of( orbit, PassSettings{ .start = start, .end = end } ) )
    {
        const double length = ( i.end - i.start ).to_seconds();
        for ( long long n = 0;; ++n )
        {
            const double offset = static_cast< double >( n ) * h;
            const bool last = !( offset < length );
            // A segment that continues the one before it starts at that one's last point.
            if ( n != 0 || i.block_start )
            {
                const auto p = ground_point( orbit, kernels, i.segment, last ? i.end : impl::after( i.start, offset ) );
                if ( !p )
                {
                    return std::unexpected{ p.error() };
                }
                out.push_back( *p );
            }
            if ( last )
            {
                break;
            }
        }
    }
    return out;
}

} // namespace lunorbit::products

namespace lunorbit::products
{

std::expected< Opm, Error > opm_of(
    const time_frames::Oem& oem, const OpmSettings& settings, const time_frames::EarthOrientationTable* table )
{
    using namespace detail::opm_impl;
    const auto segment = segment_at( oem, settings.epoch );
    if ( !segment )
    {
        return std::unexpected{ segment.error() };
    }
    const OemSegment& s = **segment;
    const auto change = detail::convert_impl::change_of( settings.frame, s.metadata.ref_frame );
    const auto tag = time_frames::oem_time_tag( settings.epoch, s.metadata.time_system );
    if ( !change || !tag )
    {
        return std::unexpected{ change ? tag.error() : change.error() };
    }
    const auto x = detail::convert_impl::state_at( s, *tag );
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    // At one of the ephemeris's tags the epoch written is that tag.
    const time_frames::OemState* own = detail::convert_impl::own_state( s, *tag );
    const DateTime epoch = own != nullptr ? own->epoch : *tag;
    Opm out{ .comments = settings.comments,
             .creation_date = settings.creation_date,
             .originator = settings.originator.empty() ? oem.header.originator : settings.originator,
             .object_name = s.metadata.object_name,
             .object_id = s.metadata.object_id,
             .center_name = s.metadata.center_name,
             .ref_frame = s.metadata.ref_frame,
             .time_system = s.metadata.time_system,
             .epoch = epoch,
             .x = *x,
             .spacecraft = settings.spacecraft };
    Mat6d map = Mat6d::Identity();
    if ( *change != Change::None )
    {
        const auto t = detail::convert_impl::transform( *change, table, settings.epoch );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        map = *t;
        out.x = map * *x;
        out.ref_frame = *change == Change::ToItrf ? settings.itrf_name : std::string{ "GCRF" };
    }
    const OemCovariance* covariance = settings.covariance ? covariance_at( s, *tag ) : nullptr;
    if ( covariance != nullptr )
    {
        const auto mapped = *change == Change::None
                                ? std::expected< OemCovariance, Error >{ *covariance }
                                : detail::convert_impl::mapped_covariance( *covariance, s.metadata.ref_frame, *x, map );
        if ( !mapped )
        {
            return std::unexpected{ mapped.error() };
        }
        out.covariance = mapped->matrix;
        out.covariance_frame = mapped->frame;
    }
    // The elements belong to an inertial frame (the standard gives them in REF_FRAME).
    const std::string frame = time_frames::detail::oem_impl::upper( out.ref_frame );
    if ( settings.gm > 0.0 && !frame.starts_with( "ITRF" ) )
    {
        const auto elements = keplerian( out.x, settings.gm );
        if ( !elements )
        {
            return std::unexpected{ elements.error() };
        }
        out.keplerian = *elements;
    }
    auto manoeuvres = manoeuvres_of( settings, out.time_system );
    if ( !manoeuvres )
    {
        return std::unexpected{ manoeuvres.error() };
    }
    out.manoeuvres = std::move( *manoeuvres );
    return out;
}

std::string format_opm( const Opm& m )
{
    using namespace detail::opm_impl;
    std::string out = std::format( "CCSDS_OPM_VERS = {}\n", m.version );
    for ( const std::string& c : m.comments )
    {
        out += std::format( "COMMENT {}\n", c );
    }
    out += std::format(
        "CREATION_DATE = {}\nORIGINATOR = {}\n\n", time_frames::format_time_tag( m.creation_date, 0 ), m.originator );
    out += std::format(
        "OBJECT_NAME = {}\nOBJECT_ID = {}\nCENTER_NAME = {}\nREF_FRAME = {}\nTIME_SYSTEM = {}\n\n",
        m.object_name.empty() ? "UNKNOWN" : m.object_name, m.object_id.empty() ? "UNKNOWN" : m.object_id, m.center_name,
        m.ref_frame, m.time_system );
    out += std::format( "EPOCH = {}\n", time_frames::format_time_tag( m.epoch, 6 ) );
    out += line( "X", m.x[0], "km" ) + line( "Y", m.x[1], "km" ) + line( "Z", m.x[2], "km" );
    out += line( "X_DOT", m.x[3], "km/s" ) + line( "Y_DOT", m.x[4], "km/s" ) + line( "Z_DOT", m.x[5], "km/s" );
    out += keplerian_lines( m.keplerian ) + spacecraft_lines( m.spacecraft );
    out += covariance_lines( m.covariance, m.covariance_frame );
    out += manoeuvre_lines( m.manoeuvres );
    return out;
}

std::expected< Opm, Error > parse_opm( std::string_view message )
{
    using namespace detail::opm_impl;
    Opm out;
    std::string text;
    const auto blocks = manoeuvre_blocks( message, text );
    if ( !blocks )
    {
        return std::unexpected{ blocks.error() };
    }
    for ( const Keywords& block : *blocks )
    {
        auto manoeuvre = manoeuvre_of( block );
        if ( !manoeuvre )
        {
            return std::unexpected{ manoeuvre.error() };
        }
        out.manoeuvres.push_back( std::move( *manoeuvre ) );
    }
    const auto kv = detail::omm_impl::keywords_of( text, out.comments );
    if ( !kv )
    {
        return std::unexpected{ error( kv.error().message ) };
    }
    if ( auto ok = check_keywords( *kv ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( auto ok = identity_into( *kv, out ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    const auto x = state_of( *kv );
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    auto elements = keplerian_of( *kv );
    if ( !elements )
    {
        return std::unexpected{ elements.error() };
    }
    auto spacecraft = spacecraft_of( *kv );
    if ( !spacecraft )
    {
        return std::unexpected{ spacecraft.error() };
    }
    auto covariance = covariance_of( *kv );
    if ( !covariance )
    {
        return std::unexpected{ covariance.error() };
    }
    out.x = *x;
    out.keplerian = *elements;
    out.spacecraft = *spacecraft;
    out.covariance = *covariance;
    const auto cov_frame = kv->find( "COV_REF_FRAME" );
    out.covariance_frame = cov_frame == kv->end() ? std::string{} : cov_frame->second;
    return out;
}

} // namespace lunorbit::products

namespace lunorbit::products
{

std::string format_omm( const Omm& m )
{
    const Tle& t = m.tle;
    std::string out = std::format( "CCSDS_OMM_VERS = {}\n", m.version );
    out += std::format( "CREATION_DATE = {}\nORIGINATOR = {}\n\n", m.creation_date, m.originator );
    out += std::format(
        "OBJECT_NAME = {}\nOBJECT_ID = {}\n", t.name.empty() ? "UNKNOWN" : t.name,
        m.object_id.empty() ? "UNKNOWN" : m.object_id );
    out += "CENTER_NAME = EARTH\nREF_FRAME = TEME\nTIME_SYSTEM = UTC\nMEAN_ELEMENT_THEORY = SGP4\n\n";
    for ( const std::string& c : m.comments )
    {
        out += std::format( "COMMENT {}\n", c );
    }
    out += std::format( "EPOCH = {}\n", m.epoch );
    out += std::format( "MEAN_MOTION = {:.17g} [rev/day]\n", t.mean_motion );
    out += std::format( "ECCENTRICITY = {:.17g}\n", t.eccentricity );
    out += std::format( "INCLINATION = {:.17g} [deg]\n", t.inclination );
    out += std::format( "RA_OF_ASC_NODE = {:.17g} [deg]\n", t.node );
    out += std::format( "ARG_OF_PERICENTER = {:.17g} [deg]\n", t.argument_of_perigee );
    out += std::format( "MEAN_ANOMALY = {:.17g} [deg]\n\n", t.mean_anomaly );
    out += std::format(
        "EPHEMERIS_TYPE = {}\nCLASSIFICATION_TYPE = {}\nNORAD_CAT_ID = {}\n", t.ephemeris_type, t.classification,
        t.catalog );
    out += std::format( "ELEMENT_SET_NO = {}\nREV_AT_EPOCH = {}\n", t.element_set, t.revolution );
    out += std::format( "BSTAR = {:.17g} [1/ER]\n", t.bstar );
    out += std::format( "MEAN_MOTION_DOT = {:.17g} [rev/day**2]\n", t.mean_motion_dot );
    out += std::format( "MEAN_MOTION_DDOT = {:.17g} [rev/day**3]\n", t.mean_motion_ddot );
    return out;
}

std::expected< Omm, Error > parse_omm( std::string_view text )
{
    using namespace detail::omm_impl;
    Omm out;
    auto kv = keywords_of( text, out.comments );
    if ( !kv )
    {
        return std::unexpected{ kv.error() };
    }
    for ( const auto* key : { "CCSDS_OMM_VERS", "CREATION_DATE", "ORIGINATOR", "OBJECT_NAME", "OBJECT_ID",
                              "CENTER_NAME", "REF_FRAME", "TIME_SYSTEM", "MEAN_ELEMENT_THEORY", "EPOCH" } )
    {
        if ( !kv->contains( key ) )
        {
            return std::unexpected{ error( std::format( "{} is missing", key ) ) };
        }
    }
    Keywords& k = *kv;
    if ( k["MEAN_ELEMENT_THEORY"] != "SGP4" || k["REF_FRAME"] != "TEME" || k["TIME_SYSTEM"] != "UTC" )
    {
        return std::unexpected{ error( "only SGP4's elements in TEME and UTC" ) };
    }
    out.version = k["CCSDS_OMM_VERS"];
    out.creation_date = k["CREATION_DATE"];
    out.originator = k["ORIGINATOR"];
    out.object_id = k["OBJECT_ID"] == "UNKNOWN" ? std::string{} : k["OBJECT_ID"];
    out.epoch = k["EPOCH"];
    out.tle.name = k["OBJECT_NAME"] == "UNKNOWN" ? std::string{} : k["OBJECT_NAME"];
    if ( auto r = epoch_into( out.epoch, out.tle ); !r )
    {
        return std::unexpected{ r.error() };
    }
    if ( auto r = elements_into( k, out.tle ); !r )
    {
        return std::unexpected{ r.error() };
    }
    return out;
}

} // namespace lunorbit::products

namespace lunorbit::products
{

std::expected< std::vector< Pass >, Error > find_passes(
    const Orbit& orbit, const Station& station, const PassSettings& settings )
{
    namespace impl = detail::passes_impl;
    if ( !( Duration{} < settings.step ) )
    {
        return std::unexpected{ impl::error( "the step must be positive" ) };
    }
    if ( settings.light_time != LightTime::None && !orbit.has_orientation() )
    {
        return std::unexpected{ impl::error( "light time needs the Earth orientation" ) };
    }
    const impl::Site site = impl::site_of( station );
    auto intervals = impl::intervals_of( orbit, settings );
    if ( auto r = impl::shorten( intervals, orbit, site, settings.light_time ); !r )
    {
        return std::unexpected{ r.error() };
    }
    if ( intervals.empty() )
    {
        return std::vector< Pass >{};
    }
    const impl::Evaluator at{ orbit, site, settings.light_time };
    const Tdb origin = settings.start.value_or( orbit.segments().front().start );
    const auto samples = impl::samples_of( intervals, at, origin, settings.step );
    if ( !samples )
    {
        return std::unexpected{ samples.error() };
    }
    return impl::passes_of( at, *samples );
}

} // namespace lunorbit::products

namespace lunorbit::products
{

std::expected< Tle, Error > parse_tle( std::string_view line1, std::string_view line2, std::string_view title )
{
    using namespace detail::tle_impl;
    while ( !line1.empty() && ( line1.back() == '\r' || line1.back() == ' ' ) )
    {
        line1.remove_suffix( 1 );
    }
    while ( !line2.empty() && ( line2.back() == '\r' || line2.back() == ' ' ) )
    {
        line2.remove_suffix( 1 );
    }
    if ( line1.size() < line_length || line2.size() < line_length )
    {
        return std::unexpected{ error( line1.size() < line_length ? "line1" : "line2", "a line of 69 characters" ) };
    }
    if ( line1[0] != '1' || line2[0] != '2' )
    {
        return std::unexpected{ error( "line1", "the lines begin with 1 and 2" ) };
    }
    for ( const auto& [line, name] : { std::pair{ line1, "line1" }, std::pair{ line2, "line2" } } )
    {
        if ( line[68] - '0' != checksum( line ) )
        {
            return std::unexpected{ error(
                name, std::format( "checksum {} where the line sums to {}", line[68], checksum( line ) ) ) };
        }
    }
    Tle out{ .name = std::string{ trimmed( title ) } };
    const auto catalog = catalog_of( line1.substr( 2, 5 ) );
    const auto catalog2 = catalog_of( line2.substr( 2, 5 ) );
    if ( !catalog || !catalog2 || *catalog != *catalog2 )
    {
        return std::unexpected{ catalog ? error( "catalog", "the two lines name different objects" )
                                        : catalog.error() };
    }
    out.catalog = *catalog;
    out.classification = line1[7];
    out.international_designator = std::string{ trimmed( line1.substr( 9, 8 ) ) };
    const auto year = integer( line1.substr( 18, 2 ), "epoch" );
    const auto day = real( line1.substr( 20, 12 ), "epoch" );
    const auto dot = real( line1.substr( 33, 10 ), "mean_motion_dot" );
    const auto ddot = exponent_field( line1.substr( 44, 8 ), "mean_motion_ddot" );
    const auto bstar = exponent_field( line1.substr( 53, 8 ), "bstar" );
    // A blank ephemeris type or element set number is 0 (the paper's set has one).
    const auto blank_zero = []( std::string_view field, std::string_view name )
    { return trimmed( field ).empty() ? std::expected< std::int32_t, Error >{ 0 } : integer( field, name ); };
    const auto type = blank_zero( line1.substr( 62, 1 ), "ephemeris_type" );
    const auto set = blank_zero( line1.substr( 64, 4 ), "element_set" );
    if ( auto e = first_error( year, day, dot, ddot, bstar, type, set ) )
    {
        return std::unexpected{ *e };
    }
    out.epoch_year = *year < 57 ? 2000 + *year : 1900 + *year;
    out.epoch_day = *day;
    out.mean_motion_dot = *dot;
    out.mean_motion_ddot = *ddot;
    out.bstar = *bstar;
    out.ephemeris_type = *type;
    out.element_set = *set;
    const auto i = real( line2.substr( 8, 8 ), "inclination" );
    const auto node = real( line2.substr( 17, 8 ), "node" );
    const auto e = real( std::string{ "0." } + std::string{ line2.substr( 26, 7 ) }, "eccentricity" );
    const auto w = real( line2.substr( 34, 8 ), "argument_of_perigee" );
    const auto m = real( line2.substr( 43, 8 ), "mean_anomaly" );
    const auto n = real( line2.substr( 52, 11 ), "mean_motion" );
    const auto rev = trimmed( line2.substr( 63, 5 ) ).empty() ? std::expected< std::int32_t, Error >{ 0 }
                                                              : integer( line2.substr( 63, 5 ), "revolution" );
    if ( auto bad = first_error( i, node, e, w, m, n, rev ) )
    {
        return std::unexpected{ *bad };
    }
    out.inclination = *i;
    out.node = *node;
    out.eccentricity = *e;
    out.argument_of_perigee = *w;
    out.mean_anomaly = *m;
    out.mean_motion = *n;
    out.revolution = *rev;
    return out;
}

Tle tle_of( const dynamics::Sgp4Elements< double >& e, std::int32_t year, double day, Tle base )
{
    using detail::tle_impl::degree;
    const auto angle = []( double radians )
    {
        const double d = std::fmod( radians / degree, 360.0 );
        return d < 0.0 ? d + 360.0 : d;
    };
    base.epoch_year = year;
    base.epoch_day = day;
    base.inclination = e.inclination / degree;
    base.node = angle( e.node );
    base.eccentricity = e.eccentricity;
    base.argument_of_perigee = angle( e.argument_of_perigee );
    base.mean_anomaly = angle( e.mean_anomaly );
    base.mean_motion = e.mean_motion * detail::tle_impl::minutes_per_day / ( 2.0 * std::numbers::pi );
    base.bstar = e.bstar;
    return base;
}

} // namespace lunorbit::products

namespace lunorbit::products
{

std::expected< TleFit, Error > fit_sgp4(
    const Orbit& orbit, const time_frames::EarthOrientationTable& table, const TleFitSettings& settings )
{
    namespace impl = detail::tle_fit_impl;
    const auto& segments = orbit.segments();
    // The epoch asked for, or the span's start; a span asked to begin before the orbit begins with it.
    const Tdb first = segments.front().start;
    const Tdb wanted = settings.epoch.value_or( std::max( settings.start.value_or( first ), first ) );
    const auto epoch = impl::tle_epoch_in( orbit, wanted );
    if ( !epoch )
    {
        return std::unexpected{ epoch.error() };
    }
    const std::size_t segment = epoch->segment;
    const OrbitSegment& s = segments[segment];
    TleFit out{ .epoch = epoch->epoch.epoch,
                .start = std::max( settings.start.value_or( s.start ), s.start ),
                .end = std::min( settings.end.value_or( segments.back().stop ), s.stop ) };
    out.cut = segment + 1 < segments.size() && settings.end.value_or( segments.back().stop ) > s.stop;
    if ( !( out.start < out.end ) || out.epoch < out.start - Duration::from_seconds( 1 ) )
    {
        return std::unexpected{ impl::error( "the span is empty, or begins after the epoch" ) };
    }
    const auto samples = impl::samples_of( orbit, table, segment, out.epoch, out.start, out.end, settings.step );
    if ( !samples )
    {
        return std::unexpected{ samples.error() };
    }
    out.samples = samples->size();
    // The first guess: the osculating elements of the ephemeris's state at the epoch.
    const auto x = orbit.itrf( segment, out.epoch );
    const auto m = time_frames::itrf_from_teme( table, out.epoch );
    if ( !x || !m )
    {
        return std::unexpected{ x ? impl::error( describe( m.error() ) ) : x.error() };
    }
    dynamics::Sgp4Elements< double > e =
        impl::osculating( time_frames::teme_state_from_itrf( *m, *x ), settings.bstar );
    const auto solved = impl::gauss_newton( e, *samples, settings.estimate_bstar, settings.max_iterations );
    if ( !solved )
    {
        return std::unexpected{ solved.error() };
    }
    e = solved->elements;
    out.iterations = solved->iterations;
    out.converged = solved->converged;
    out.elements = e;
    const auto fitted = impl::errors_of( e, *samples );
    if ( !fitted )
    {
        return std::unexpected{ fitted.error() };
    }
    out.fitted = *fitted;
    // The TLE's rounding: written and read back.
    const Tle t = tle_of( e, epoch->epoch.year, epoch->epoch.day, Tle{} );
    const auto [line1, line2] = format_tle_lines( t );
    const auto back = parse_tle( line1, line2 );
    if ( !back )
    {
        return std::unexpected{ impl::error(
            std::format(
                "the elements do not fit the TLE's columns ({}):\n{}\n{}", back.error().message, line1, line2 ) ) };
    }
    const auto rounded = impl::errors_of( sgp4_elements( *back ), *samples );
    if ( !rounded )
    {
        return std::unexpected{ rounded.error() };
    }
    out.rounded = *rounded;
    return out;
}

} // namespace lunorbit::products

namespace lunorbit::products
{

namespace
{

[[nodiscard]] Error universe_error( std::string path, std::string message )
{
    return Error{ .component = "products.universe", .message = std::move( message ), .path = std::move( path ) };
}

} // namespace

std::expected< Station, Error > universe_station( const dynamics::UniverseDescription& universe, std::string_view name )
{
    const auto s = std::ranges::find( universe.stations, name, &dynamics::UniverseStation::name );
    if ( s == universe.stations.end() )
    {
        return std::unexpected{ dynamics::detail::universe_impl::not_found(
            "station", "stations", name, universe.stations ) };
    }
    const auto at = std::format( "stations.{}", s->name );
    const auto body = std::ranges::find( universe.bodies, s->body.name, &dynamics::UniverseBody::name );
    const bool known = body != universe.bodies.end();
    const std::optional< dynamics::ShapeDescription > shape = known ? body->shape : std::nullopt;
    const std::optional< std::int32_t > id = known ? body->naif_id : std::nullopt;
    if ( !shape || !id )
    {
        return std::unexpected{ universe_error(
            at,
            std::format( "its body {} with a NAIF id and a shape: the universe resolved has them", s->body.name ) ) };
    }
    if ( *id != 399 )
    {
        return std::unexpected{ universe_error(
            at, std::format( "it stands on {}: the passes are a station's on the Earth", s->body.name ) ) };
    }
    Station out{ .name = s->name,
                 .place = { .latitude = s->latitude, .longitude = s->longitude, .height = s->height },
                 .mask = s->mask,
                 .ellipsoid = { .equatorial_radius = shape->equatorial_radius, .flattening = shape->flattening } };
    out.horizon.reserve( s->horizon.size() );
    for ( const dynamics::HorizonPointDescription& h : s->horizon )
    {
        out.horizon.push_back( { .azimuth = h.azimuth, .elevation = h.elevation } );
    }
    return out;
}

std::expected< Orbit, Error > universe_orbit( const time_frames::Oem& oem, const dynamics::Model& model )
{
    for ( std::size_t k = 0; k < oem.segments.size(); ++k )
    {
        const std::string center = time_frames::detail::oem_impl::upper( oem.segments[k].metadata.center_name );
        if ( center != "EARTH" )
        {
            return std::unexpected{ universe_error(
                std::format( "segments[{}]", k ),
                std::format(
                    "CENTER_NAME {}: the passes and the TLE are of an orbit about the Earth",
                    oem.segments[k].metadata.center_name ) ) };
        }
    }
    const time_frames::EarthOrientationTable table = model.earth_orientation();
    return Orbit::of(
        oem, table.count > 0 ? std::optional< time_frames::EarthOrientationTable >{ table } : std::nullopt );
}

std::expected< Orbit, Error > universe_orbit(
    OrbitStateAt state, const std::vector< OrbitStretch >& stretches, const dynamics::Model& model )
{
    const time_frames::EarthOrientationTable table = model.earth_orientation();
    if ( table.count == 0 )
    {
        return std::unexpected{ universe_error(
            "earth_orientation", "what a station sees of an orbit needs the universe's earth_orientation" ) };
    }
    return Orbit::of( std::move( state ), stretches, table );
}

std::expected< TleFit, Error > universe_tle_fit(
    const Orbit& orbit, const dynamics::Model& model, const TleFitSettings& settings )
{
    const time_frames::EarthOrientationTable table = model.earth_orientation();
    if ( table.count == 0 )
    {
        return std::unexpected{ universe_error(
            "earth_orientation", "a TLE's fit needs the universe's earth_orientation (TEME is the Earth's)" ) };
    }
    return fit_sgp4( orbit, table, settings );
}

std::expected< std::vector< Vec6d >, Error > tle_states(
    const Tle& tle, std::span< const Tdb > epochs, TleFrame frame, const dynamics::Model* model )
{
    const time_frames::EarthOrientationTable table =
        model != nullptr ? model->earth_orientation() : time_frames::EarthOrientationTable{};
    if ( frame != TleFrame::Teme && table.count == 0 )
    {
        return std::unexpected{ universe_error(
            "earth_orientation", "a TLE's states in ITRF or GCRF need the universe's earth_orientation" ) };
    }
    const auto epoch = tle_epoch( tle.epoch_year, tle.epoch_day );
    if ( !epoch )
    {
        return std::unexpected{ epoch.error() };
    }
    const auto sgp4 = dynamics::sgp4_init( sgp4_elements( tle ) );
    if ( !sgp4 )
    {
        return std::unexpected{ universe_error( "tle", std::string{ dynamics::describe( sgp4.error() ) } ) };
    }
    std::vector< Vec6d > out;
    out.reserve( epochs.size() );
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        const std::string at = std::format( "epochs[{}]", k );
        const double minutes = detail::tle_fit_impl::minutes_between( *epoch, epochs[k] );
        const auto teme = dynamics::sgp4_propagate( *sgp4, minutes );
        if ( !teme )
        {
            return std::unexpected{ universe_error(
                at,
                std::format( "{} at {:.3f} min from the TLE's epoch", dynamics::describe( teme.error() ), minutes ) ) };
        }
        if ( frame == TleFrame::Teme )
        {
            out.emplace_back( *teme );
            continue;
        }
        const auto m = time_frames::itrf_from_teme( table, epochs[k] );
        if ( !m )
        {
            return std::unexpected{ universe_error(
                at, std::format( "the Earth orientation at {}: {}", epochs[k], describe( m.error() ) ) ) };
        }
        const Vec6d itrf = time_frames::itrf_state_from_teme( *m, Vec6d{ *teme } );
        if ( frame == TleFrame::Itrf )
        {
            out.push_back( itrf );
            continue;
        }
        const auto rot = time_frames::itrf_to_icrf( table, epochs[k] );
        if ( !rot )
        {
            return std::unexpected{ universe_error(
                at, std::format( "the Earth orientation at {}: {}", epochs[k], describe( rot.error() ) ) ) };
        }
        const Vec3d r = itrf.head< 3 >();
        const Vec3d v = itrf.tail< 3 >();
        Vec6d gcrf;
        gcrf << rot->r * r, rot->r_dot * r + rot->r * v;
        out.push_back( gcrf );
    }
    return out;
}

std::expected< Tle, Error > fitted_tle( const TleFit& fit, Tle base )
{
    const auto epoch = detail::tle_fit_impl::tle_epoch_near( fit.epoch );
    if ( !epoch )
    {
        return std::unexpected{ epoch.error() };
    }
    return tle_of( fit.elements, epoch->year, epoch->day, std::move( base ) );
}

} // namespace lunorbit::products
