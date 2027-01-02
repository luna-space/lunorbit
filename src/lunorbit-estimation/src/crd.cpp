// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The reader of Consolidated Laser Ranging Data files (spec 0043, "Laser ranges"): the lines into sessions, each
// session's normal points into ranges at their reception, with the light and the weather of each.
#include "lunorbit/estimation/host/crd.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <format>
#include <fstream>
#include <iterator>
#include <optional>
#include <set>
#include <tuple>
#include <utility>

#include "lunorbit/estimation/host/laser.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::estimation
{

namespace
{

namespace kvn = time_frames::detail::oem_impl;
using time_frames::speed_of_light;

constexpr double day = 86400.0;

[[nodiscard]] std::unexpected< Error > fail( std::string message )
{
    return std::unexpected{ Error{ .component = "estimation.crd", .message = std::move( message ) } };
}

[[nodiscard]] std::unexpected< Error > fail( std::size_t line, std::string_view message )
{
    return fail( std::format( "line {}: {}", line, message ) );
}

// What an epoch is of (record 11, "epoch event"): the two-way events alone.
enum class Event : std::uint8_t
{
    Reception = 0,
    Bounce = 1,
    Transmission = 2,
};

struct Weather
{
    double second{ 0.0 };
    LaserLight air; // its wavelength none
};

struct Point
{
    double second{ 0.0 };
    double flight{ 0.0 };
    std::string configuration;
    Event event{ Event::Transmission };
    std::size_t line{ 0 };
};

// One station's session on one target, H4 to H8. Its seconds count from the midnight before its start.
struct Session
{
    std::string pad;
    std::string target;
    time_frames::CalendarDate date;
    double start{ 0.0 };
    bool suspect{ false };
    std::map< std::string, double > wavelengths; // by configuration [um]
    std::vector< Weather > weather;
    std::vector< Point > points;
};

using Words = std::vector< std::string_view >;

// The numbers of a record from word `first` on, or nothing where one is missing or is none.
template< std::size_t N >
[[nodiscard]] std::optional< std::array< double, N > > numbers( const Words& w, std::size_t first )
{
    std::array< double, N > out{};
    for ( std::size_t i = 0; i < N; ++i )
    {
        const auto x = first + i < w.size() ? kvn::number( w[first + i] ) : std::nullopt;
        if ( !x || !std::isfinite( *x ) )
        {
            return std::nullopt;
        }
        out[i] = *x;
    }
    return out;
}

template< std::size_t N >
[[nodiscard]] std::optional< std::array< int, N > > integers( const Words& w, std::size_t first )
{
    std::array< int, N > out{};
    for ( std::size_t i = 0; i < N; ++i )
    {
        const auto x = first + i < w.size() ? kvn::integer( w[first + i] ) : std::nullopt;
        if ( !x )
        {
            return std::nullopt;
        }
        out[i] = *x;
    }
    return out;
}

// The records read, and those that say nothing the ranges need.
constexpr std::array other_records{ "00", "C1", "C2", "C3", "C4", "C5", "C6", "C7",
                                    "12", "21", "30", "40", "41", "42", "50", "60" };

// The file's lines, one after another, as its sessions. A header holds for what is below it until the next of its kind:
// the format (H1), the station (H2, and the configurations beside it), the target (H3), the session (H4 to H8).
class Lines
{
public:
    [[nodiscard]] std::expected< void, Error > take( std::size_t n, std::string_view text )
    {
        const Words w = kvn::tokens( text );
        if ( w.empty() )
        {
            return {};
        }
        const std::string key = kvn::upper( w[0] );
        if ( key == "H1" )
        {
            return open( n, w );
        }
        if ( key == "H9" || key == "00" || ( key.size() == 2 && key[0] == '9' ) ) // 9x: a station's own
        {
            return {};
        }
        if ( !opened_ )
        {
            return fail( n, std::format( "the record {} before an H1: no laser ranging file (CRD)", w[0] ) );
        }
        if ( key[0] == 'H' )
        {
            return header( n, key, w );
        }
        return session_ == Block::Other ? std::expected< void, Error >{} : record( n, key, w );
    }

    [[nodiscard]] std::expected< std::vector< Session >, Error > ended()
    {
        if ( session_ != Block::None )
        {
            return fail( "the file ends inside a session, without its H8" );
        }
        if ( sessions_.empty() )
        {
            return fail(
                others_ ? "full-rate or engineering data alone (H4's type): normal points (1) are read"
                        : "no session (H4) in the file" );
        }
        return std::move( sessions_ );
    }

private:
    enum class Block : std::uint8_t
    {
        None,
        NormalPoints,
        Other, // full-rate or engineering data, passed over
    };

    std::vector< Session > sessions_;
    Session above_; // what the headers above a session say: its station, target and configurations
    Block session_{ Block::None };
    bool opened_{ false };
    bool others_{ false };

    [[nodiscard]] std::expected< void, Error > open( std::size_t n, const Words& w )
    {
        const auto version = w.size() > 2 ? kvn::integer( w[2] ) : std::nullopt;
        if ( w.size() < 3 || kvn::upper( w[1] ) != "CRD" || !version || *version < 1 || *version > 2 )
        {
            return fail( n, "H1 CRD 1 or H1 CRD 2 opens a session of laser ranging data" );
        }
        if ( session_ != Block::None )
        {
            return fail( n, "an H1 before the H8 of the session before" );
        }
        opened_ = true;
        above_ = {};
        return {};
    }

    [[nodiscard]] std::expected< void, Error > header( std::size_t n, const std::string& key, const Words& w )
    {
        if ( key == "H5" )
        {
            return {};
        }
        if ( key == "H8" )
        {
            if ( session_ == Block::None )
            {
                return fail( n, "an H8 without the session it ends (H4)" );
            }
            session_ = Block::None;
            return {};
        }
        if ( session_ != Block::None )
        {
            return fail( n, std::format( "an {} before the H8 of the session before", key ) );
        }
        if ( key == "H2" )
        {
            return station( n, w );
        }
        if ( key == "H3" )
        {
            if ( w.size() < 2 )
            {
                return fail( n, "H3 without the target's name" );
            }
            above_.target = w[1];
            return {};
        }
        if ( key == "H4" )
        {
            return session( n, w );
        }
        return fail( n, std::format( "no record {} in the format", w[0] ) );
    }

    [[nodiscard]] std::expected< void, Error > record( std::size_t n, const std::string& key, const Words& w )
    {
        if ( key == "C0" )
        {
            return configuration( n, w );
        }
        if ( session_ == Block::None && ( key == "10" || key == "11" || key == "20" ) )
        {
            return fail( n, std::format( "the record {} outside a session, H4 to H8", key ) );
        }
        if ( key == "20" )
        {
            return weather( n, w );
        }
        if ( key == "11" )
        {
            return point( n, w );
        }
        if ( key == "10" )
        {
            return fail( n, "full-rate data (record 10): its normal points (record 11) are read" );
        }
        if ( std::ranges::none_of( other_records, [&]( std::string_view k ) { return k == key; } ) )
        {
            return fail( n, std::format( "no record {} in the format", w[0] ) );
        }
        return {};
    }

    // H2 name pad system occupancy timescale
    [[nodiscard]] std::expected< void, Error > station( std::size_t n, const Words& w )
    {
        const auto pad = w.size() > 2 ? kvn::integer( w[2] ) : std::nullopt;
        const auto scale = w.size() > 5 ? kvn::integer( w[5] ) : std::nullopt;
        if ( !pad || w[2].size() != 4 || !scale )
        {
            return fail(
                n, "H2: the station's name, its pad number of four digits, its system, occupancy and timescale" );
        }
        if ( *scale != 3 && *scale != 4 && *scale != 7 && *scale < 10 ) // UTC by USNO, GPS, BIPM, a laboratory
        {
            return fail( n, std::format( "the timescale {}: UTC's (3, 4, 7) are read", *scale ) );
        }
        above_ = {};
        above_.pad = w[2];
        return {};
    }

    // H4 type, start (6), end (6), release, corrections applied: troposphere, centre of mass, amplitude, the station's
    // delay, the spacecraft's; the ranges' type; the data's quality. The station's delay is not asked after: stations
    // set it to "not applied" on data that have it.
    [[nodiscard]] std::expected< void, Error > session( std::size_t n, const Words& w )
    {
        const auto type = integers< 1 >( w, 1 );
        const auto start = integers< 6 >( w, 2 );
        const auto applied = integers< 2 >( w, 15 );
        const auto last = integers< 2 >( w, 20 );
        if ( !type || !start || !applied || !last )
        {
            return fail( n, "H4: the data's type, start, end, release, corrections, the ranges' type and the quality" );
        }
        if ( above_.pad.empty() || above_.target.empty() )
        {
            return fail( n, "H4 without its station (H2) and its target (H3) above it" );
        }
        if ( ( *type )[0] != 1 )
        {
            session_ = Block::Other;
            others_ = true;
            return {};
        }
        const auto& [year, month, of_month, hour, minute, second] = *start;
        Session s = above_;
        s.date = { .year = year, .month = month, .day = of_month };
        if ( !is_valid( s.date ) || hour < 0 || hour > 23 || minute < 0 || minute > 59 || second < 0 || second > 60 )
        {
            return fail( n, "H4: the session's start is no date and time" );
        }
        s.start = 3600.0 * hour + 60.0 * minute + second;
        if ( ( *applied )[0] != 0 || ( *applied )[1] != 0 )
        {
            return fail( n, "the ranges have their troposphere's or centre of mass' correction in them already" );
        }
        if ( ( *last )[0] != 2 )
        {
            return fail( n, std::format( "ranges of type {}: two-way ones (2) are read", ( *last )[0] ) );
        }
        s.suspect = ( *last )[1] != 0;
        sessions_.push_back( std::move( s ) );
        session_ = Block::NormalPoints;
        return {};
    }

    // C0 detail wavelength [nm] configuration ...
    [[nodiscard]] std::expected< void, Error > configuration( std::size_t n, const Words& w )
    {
        const auto x = numbers< 1 >( w, 2 );
        if ( !x || !( ( *x )[0] > 200.0 ) || !( ( *x )[0] < 2000.0 ) || w.size() < 4 )
        {
            return fail( n, "C0: a wavelength between 200 and 2000 nm and its configuration" );
        }
        Session& held = session_ == Block::None ? above_ : sessions_.back();
        held.wavelengths[std::string{ w[3] }] = 1e-3 * ( *x )[0];
        return {};
    }

    // 20 second pressure [hPa] temperature [K] humidity [%] origin
    [[nodiscard]] std::expected< void, Error > weather( std::size_t n, const Words& w )
    {
        const auto x = numbers< 4 >( w, 1 );
        if ( !x )
        {
            return fail( n, "20: the second of the day, the pressure, the temperature and the humidity" );
        }
        const LaserLight air{ .pressure = ( *x )[1], .temperature = ( *x )[2], .humidity = ( *x )[3] };
        if ( !on_the_ground( air ) )
        {
            return fail(
                n, std::format(
                       "the weather {} hPa, {} K, {} %: none on the ground", air.pressure, air.temperature,
                       air.humidity ) );
        }
        sessions_.back().weather.push_back( { .second = of_session( ( *x )[0] ), .air = air } );
        return {};
    }

    // 11 second flight configuration event window points ...
    [[nodiscard]] std::expected< void, Error > point( std::size_t n, const Words& w )
    {
        const auto x = numbers< 2 >( w, 1 );
        const auto event = integers< 1 >( w, 4 );
        if ( !x || !event )
        {
            return fail( n, "11: the second of the day, the time of flight, the configuration and the epoch's event" );
        }
        const auto& [second, flight] = *x;
        const bool of_a_day = second >= 0.0 && second < day + 1.0;
        const bool of_an_orbit = flight > 0.0 && flight < 10.0;
        if ( !of_a_day || !of_an_orbit )
        {
            return fail( n, std::format( "a flight of {} s at the second {} of a day", flight, second ) );
        }
        if ( ( *event )[0] < 0 || ( *event )[0] > 2 )
        {
            return fail(
                n, std::format( "the epoch's event {}: a two-way range's (0, 1, 2) are read", ( *event )[0] ) );
        }
        sessions_.back().points.push_back(
            { .second = of_session( second ),
              .flight = flight,
              .configuration = std::string{ w[3] },
              .event = static_cast< Event >( ( *event )[0] ),
              .line = n } );
        return {};
    }

    // A session over midnight goes on counting from its own day.
    [[nodiscard]] double of_session( double second ) const
    {
        return second < sessions_.back().start - 0.5 * day ? second + day : second;
    }
};

// The weather at a second of a session's, linear between its records and held beyond them; none without a record.
[[nodiscard]] std::optional< LaserLight > at( const std::vector< Weather >& sorted, double second )
{
    if ( sorted.empty() )
    {
        return std::nullopt;
    }
    const auto after = std::ranges::upper_bound( sorted, second, {}, &Weather::second );
    if ( after == sorted.begin() || after == sorted.end() )
    {
        return after == sorted.end() ? sorted.back().air : sorted.front().air;
    }
    const Weather& a = *std::prev( after );
    const double share = ( second - a.second ) / ( after->second - a.second );
    return LaserLight{ .pressure = std::lerp( a.air.pressure, after->air.pressure, share ),
                       .temperature = std::lerp( a.air.temperature, after->air.temperature, share ),
                       .humidity = std::lerp( a.air.humidity, after->air.humidity, share ) };
}

// A session's points as ranges of station `number`.
[[nodiscard]] std::expected< std::vector< TrackingMeasurement >, Error > ranges_of(
    Session s, std::size_t number, const CrdSettings& settings )
{
    // The seconds are UTC's, counted on TAI: TDB runs by up to 30 us a day otherwise, 20 cm of a low orbit.
    const auto midnight =
        time_frames::utc_to_tai( { .date = s.date, .time = {} }, time_frames::LeapSecondTable::iers() );
    if ( !midnight )
    {
        return fail(
            std::format( "the day of the session at {}: {}", s.pad, time_frames::describe( midnight.error() ) ) );
    }
    std::ranges::sort( s.weather, {}, &Weather::second );
    std::vector< TrackingMeasurement > out;
    for ( const Point& p : s.points )
    {
        const auto colour = s.wavelengths.find( p.configuration );
        if ( colour == s.wavelengths.end() )
        {
            return fail( p.line, std::format( "no C0 record of the configuration {}", p.configuration ) );
        }
        const double late = 0.5 * static_cast< double >( p.event ) * p.flight; // from a bounce half of it
        const auto second = time_frames::Duration::nearest( p.second );
        const auto later = time_frames::Duration::nearest( late );
        if ( !second || !later )
        {
            return fail( p.line, "an epoch beyond the clock's range" );
        }
        TrackingMeasurement m{ .epoch = time_frames::tdb_from_tt(
                                   time_frames::convert< time_frames::TimeScale::TT >( *midnight + *second + *later ) ),
                               .station = number,
                               .kind = TrackingKind::LaserRange,
                               .value = 0.5 * speed_of_light * p.flight + settings.centre_of_mass,
                               .sigma = settings.sigma };
        if ( m.light = at( s.weather, p.second ); m.light )
        {
            m.light->wavelength = colour->second;
        }
        out.push_back( m );
    }
    return out;
}

[[nodiscard]] std::expected< std::vector< Session >, Error > sessions_of( std::string_view text )
{
    Lines lines;
    std::size_t n = 0;
    while ( !text.empty() )
    {
        const std::size_t end = std::min( text.find( '\n' ), text.size() );
        if ( const auto ok = lines.take( ++n, kvn::trim( text.substr( 0, end ) ) ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        text.remove_prefix( std::min( end + 1, text.size() ) );
    }
    auto all = lines.ended();
    if ( !all )
    {
        return all;
    }
    // A pass sent again, in a later release: the last is the one that counts. Two colours of one pass are two.
    std::map< std::tuple< std::string, std::string, std::int64_t, double, std::map< std::string, double > >, Session >
        last;
    for ( Session& s : *all )
    {
        auto key = std::tuple{ s.pad, s.target, time_frames::days_from_civil( s.date ), s.start, s.wavelengths };
        last.insert_or_assign( std::move( key ), std::move( s ) );
    }
    std::vector< Session > out;
    out.reserve( last.size() );
    for ( auto& [key, s] : last )
    {
        out.push_back( std::move( s ) );
    }
    return out;
}

[[nodiscard]] std::string listed( const std::set< std::string >& names )
{
    std::string out;
    for ( const std::string& name : names )
    {
        out += ( out.empty() ? "" : ", " ) + name;
    }
    return out;
}

// The one target of the file's that is taken.
[[nodiscard]] std::expected< std::string, Error > target_of(
    const std::vector< Session >& sessions, const std::string& asked )
{
    std::set< std::string > targets;
    for ( const Session& s : sessions )
    {
        targets.insert( s.target );
    }
    if ( asked.empty() && targets.size() > 1 )
    {
        return fail( std::format( "the file tracks {}: say which (satellite)", listed( targets ) ) );
    }
    if ( !asked.empty() && !targets.contains( asked ) )
    {
        return fail( std::format( "no target '{}' in the file, which tracks {}", asked, listed( targets ) ) );
    }
    return asked.empty() ? *targets.begin() : asked;
}

} // namespace

std::expected< CrdRanges, Error > parse_crd( std::string_view text, const CrdSettings& settings )
{
    if ( !( settings.sigma > 0.0 ) || !std::isfinite( settings.sigma ) || !std::isfinite( settings.centre_of_mass ) )
    {
        return fail( std::format( "a sigma of {} km: a normal point's, above zero", settings.sigma ) );
    }
    const auto sessions = sessions_of( text );
    if ( !sessions )
    {
        return std::unexpected{ sessions.error() };
    }
    const auto target = target_of( *sessions, settings.satellite );
    if ( !target )
    {
        return std::unexpected{ target.error() };
    }
    CrdRanges out{ .satellite = *target };
    std::map< std::string, std::size_t > numbers_of;
    std::set< std::string > pads;
    for ( const Session& s : *sessions )
    {
        if ( s.target != *target )
        {
            continue;
        }
        pads.insert( s.pad );
        const auto name = settings.stations.find( s.pad );
        const bool taken = settings.stations.empty() || name != settings.stations.end();
        if ( !taken || s.suspect )
        {
            out.passed_over[s.suspect ? std::format( "{} (suspect)", s.pad ) : s.pad] += s.points.size();
            continue;
        }
        const auto [number, fresh] =
            numbers_of.try_emplace( settings.stations.empty() ? s.pad : name->second, out.stations.size() );
        if ( fresh )
        {
            out.stations.push_back( number->first );
        }
        const auto ranges = ranges_of( s, number->second, settings );
        if ( !ranges )
        {
            return std::unexpected{ ranges.error() };
        }
        out.measurements.insert( out.measurements.end(), ranges->begin(), ranges->end() );
    }
    if ( out.measurements.empty() )
    {
        return fail(
            std::format(
                "no normal point of the stations asked for; the file has {} by {}", *target, listed( pads ) ) );
    }
    std::ranges::stable_sort( out.measurements, {}, &TrackingMeasurement::epoch );
    return out;
}

std::expected< CrdRanges, Error > read_crd( const std::filesystem::path& path, const CrdSettings& settings )
{
    std::ifstream in{ path, std::ios::binary };
    if ( !in )
    {
        return fail( std::format( "cannot read '{}'", path.string() ) );
    }
    const std::string text{ std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
    auto out = parse_crd( text, settings );
    if ( !out )
    {
        out.error().message = std::format( "{}: {}", path.string(), out.error().message );
    }
    return out;
}

} // namespace lunorbit::estimation
