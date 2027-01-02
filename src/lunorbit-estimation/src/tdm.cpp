// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The reader of CCSDS Tracking Data Messages (spec 0043): the lines into segments, then each segment's records into
// measurements, by the paths, tags and units its metadata gives.
#include "lunorbit/estimation/host/tdm.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <fstream>
#include <iterator>
#include <numbers>
#include <optional>
#include <utility>

#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/format.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::estimation
{

namespace
{

namespace kvn = time_frames::detail::oem_impl;
using time_frames::speed_of_light;

// What is tracked is nearer than this, as the estimator has it [km].
constexpr double farthest = 1e7;
// A range modulus beyond this leaves nothing ambiguous of an orbit about the Earth or the Moon [km].
constexpr double widest_modulus = 1e6;
// The uplink's frequency holds for the way up and down of what is received: the Moon's round trip is 2.6 s [s].
constexpr double longest_round_trip = 5.0;
// No spacecraft about the Earth is this fast: a wrong turnaround ratio is [km/s].
constexpr double fastest = 20.0;
// A Doppler count is no longer than this [s].
constexpr double longest_count = 86400.0;
// The word of DATA_QUALITY, and of `skip`, for data that their sender found faults in.
constexpr std::string_view degraded = "DEGRADED";

// False for a NaN, as the next.
[[nodiscard]] bool a_count( double seconds )
{
    return seconds > 0.0 && seconds <= longest_count;
}

// A station's or a transponder's [s].
[[nodiscard]] bool a_delay( double seconds )
{
    return seconds >= 0.0 && seconds < 1.0;
}

[[nodiscard]] std::unexpected< Error > fail( std::string message )
{
    return std::unexpected{ Error{ .component = "estimation.tdm", .message = std::move( message ) } };
}

[[nodiscard]] std::unexpected< Error > fail( std::size_t line, std::string_view message )
{
    return fail( std::format( "line {}: {}", line, message ) );
}

// Of several results, one of them an error: the first error.
template< class... Results >
[[nodiscard]] Error first_error( const Results&... results )
{
    Error out;
    bool found = false;
    const auto take = [&]( const auto& r )
    {
        if ( !found && !r )
        {
            out = r.error();
            found = true;
        }
    };
    ( take( results ), ... );
    return out;
}

struct Entry
{
    std::string value;
    std::size_t line{ 0 };
};

struct Record
{
    std::string key; // without the participant's number
    int number{ 0 }; // the participant's; 0: none given
    time_frames::DateTime tag;
    double value{ 0.0 };
    std::size_t line{ 0 };
};

struct Segment
{
    std::map< std::string, Entry > metadata;
    std::vector< Record > records;
    std::size_t line{ 0 };

    [[nodiscard]] const Entry* find( const std::string& key ) const
    {
        const auto at = metadata.find( key );
        return at == metadata.end() ? nullptr : &at->second;
    }

    [[nodiscard]] bool has( std::string_view key ) const { return std::ranges::contains( records, key, &Record::key ); }

    // Whether it has more than an uplink's frequencies.
    [[nodiscard]] bool measures() const
    {
        return !std::ranges::all_of( records, []( const Record& r ) { return r.key.starts_with( "TRANSMIT" ); } );
    }
};

// Table 3-3's keywords, and those of them that stand with a participant's number behind them.
constexpr std::array metadata_keys{
    "TRACK_ID",
    "DATA_TYPES",
    "TIME_SYSTEM",
    "START_TIME",
    "STOP_TIME",
    "MODE",
    "PATH",
    "PATH_1",
    "PATH_2",
    "TRANSMIT_BAND",
    "RECEIVE_BAND",
    "TURNAROUND_NUMERATOR",
    "TIMETAG_REF",
    "INTEGRATION_REF",
    "TURNAROUND_DENOMINATOR",
    "INTEGRATION_INTERVAL",
    "FREQ_OFFSET",
    "RANGE_MODE",
    "RANGE_MODULUS",
    "RANGE_UNITS",
    "ANGLE_TYPE",
    "REFERENCE_FRAME",
    "INTERPOLATION",
    "INTERPOLATION_DEGREE",
    "DATA_QUALITY",
    "DOPPLER_COUNT_ROLLOVER",
    "DOPPLER_COUNT_BIAS",
    "DOPPLER_COUNT_SCALE",
    "CORRECTION_ANGLE_1",
    "CORRECTION_ANGLE_2",
    "CORRECTION_DOPPLER",
    "CORRECTION_MAG",
    "CORRECTION_RANGE",
    "CORRECTION_RCS",
    "CORRECTION_RECEIVE",
    "CORRECTIONS_APPLIED",
    "CORRECTION_TRANSMIT",
    "CORRECTION_ABERRATION_YEARLY",
    "CORRECTION_ABERRATION_DIURNAL",
};
constexpr std::array numbered_metadata_keys{ "PARTICIPANT", "EPHEMERIS_NAME", "TRANSMIT_DELAY", "RECEIVE_DELAY" };

// The data keywords read here; those of Table 3-5 that say something else than the orbit, which are passed over; and
// those that do measure it in a way the estimator does not take.
constexpr std::array read_keys{ "RANGE",   "DOPPLER_INTEGRATED", "DOPPLER_INSTANTANEOUS", "ANGLE_1",
                                "ANGLE_2", "RECEIVE_FREQ",       "TRANSMIT_FREQ",         "TRANSMIT_FREQ_RATE" };
constexpr std::array other_keys{ "CARRIER_POWER", "PC_N0",     "PR_N0",    "MAG",       "RCS",        "STEC",
                                 "TROPO_DRY",     "TROPO_WET", "PRESSURE", "RHUMIDITY", "TEMPERATURE" };
constexpr std::array refused_keys{ "DOPPLER_COUNT", "RECEIVE_PHASE_CT", "TRANSMIT_PHASE_CT", "DOR",
                                   "VLBI_DELAY",    "CLOCK_BIAS",       "CLOCK_DRIFT" };

// Those of the data that stand with a participant's number; a received frequency may stand without one too.
constexpr std::array numbered_data_keys{ "RECEIVE_FREQ", "TRANSMIT_FREQ", "TRANSMIT_FREQ_RATE", "RECEIVE_PHASE_CT",
                                         "TRANSMIT_PHASE_CT" };

// A keyword and the participant's number behind it, 0 where it has none.
struct Numbered
{
    std::string key;
    int number{ 0 };
};

template< std::size_t N >
[[nodiscard]] bool among( const std::array< const char*, N >& keys, std::string_view key )
{
    return std::ranges::any_of( keys, [&]( std::string_view k ) { return k == key; } );
}

[[nodiscard]] Numbered numbered( const std::string& key )
{
    if ( key.size() > 2 && key[key.size() - 2] == '_' && key.back() >= '1' && key.back() <= '5' )
    {
        return { .key = key.substr( 0, key.size() - 2 ), .number = key.back() - '0' };
    }
    return { .key = key, .number = 0 };
}

// A metadata keyword as the standard has it, with a number or without.
[[nodiscard]] bool metadata_known( const std::string& key )
{
    const Numbered n = numbered( key );
    return among( metadata_keys, key ) || ( n.number != 0 && among( numbered_metadata_keys, n.key ) );
}

// A data keyword as the standard has it: its name and number, none where there is no such one.
[[nodiscard]] std::optional< Numbered > data_keyword( const std::string& key )
{
    Numbered n = numbered( key );
    if ( n.number != 0 && among( numbered_data_keys, n.key ) )
    {
        return n;
    }
    const bool plain = among( read_keys, key ) || among( other_keys, key ) || among( refused_keys, key );
    if ( plain && ( !among( numbered_data_keys, key ) || key == "RECEIVE_FREQ" ) )
    {
        return Numbered{ .key = key, .number = 0 };
    }
    return std::nullopt;
}

// Why a keyword is refused that the standard has with a number, or without one.
[[nodiscard]] std::string misnumbered( const std::string& key, bool with )
{
    return with ? std::format( "{} stands with its participant's number: {}_1", key, key )
                : std::format( "{} stands without a number: {}", key, numbered( key ).key );
}

// The message's lines, one after another, as its segments.
class Lines
{
public:
    explicit Lines( std::set< std::string > skip )
        : skip_{ std::move( skip ) }
    {
    }

    // One line, trimmed, neither empty nor a comment.
    [[nodiscard]] std::expected< void, Error > take( std::size_t n, std::string_view line )
    {
        if ( block_ == Block::Start && ( line.starts_with( "<?xml" ) || line.starts_with( "<tdm" ) ) )
        {
            return fail( n, "a message in XML: the key-value form (KVN) is read" );
        }
        if ( line == "META_START" )
        {
            return open( n );
        }
        if ( bounds( line ) )
        {
            return {};
        }
        const auto a = kvn::assignment( line );
        if ( !a || block_ == Block::Between )
        {
            return fail( n, std::format( "'{}' is no KEYWORD = value of a tracking data message here", line ) );
        }
        const std::string key{ a->key };
        const std::string value{ a->value };
        switch ( block_ )
        {
        case Block::Start:
            return version( n, line, key, value );
        case Block::Header:
            return header( n, key );
        case Block::Metadata:
            return metadata( n, key, value );
        default:
            return data( n, key, value );
        }
    }

    [[nodiscard]] std::expected< void, Error > ended() const
    {
        if ( segments_.empty() )
        {
            return fail( "no segment (META_START) in the message" );
        }
        if ( block_ != Block::Header )
        {
            return fail( "the message ends inside a segment" );
        }
        return {};
    }

    [[nodiscard]] const std::vector< Segment >& segments() const noexcept { return segments_; }
    [[nodiscard]] const std::map< std::string, std::size_t >& passed_over() const noexcept { return passed_over_; }

private:
    enum class Block : std::uint8_t
    {
        Start,
        Header,
        Metadata,
        Between,
        Data,
    };

    std::set< std::string > skip_;
    std::map< std::string, std::size_t > passed_over_;
    std::vector< Segment > segments_;
    Block block_{ Block::Start };

    [[nodiscard]] std::expected< void, Error > open( std::size_t n )
    {
        if ( block_ != Block::Header )
        {
            return fail( n, block_ == Block::Start ? "CCSDS_TDM_VERS comes first" : "META_START before the DATA_STOP" );
        }
        block_ = Block::Metadata;
        segments_.push_back( { .metadata = {}, .records = {}, .line = n } );
        return {};
    }

    // Whether the line ends a block where it stands.
    [[nodiscard]] bool bounds( std::string_view line )
    {
        struct Bound
        {
            std::string_view line;
            Block from;
            Block to;
        };
        constexpr std::array all{ Bound{ .line = "META_STOP", .from = Block::Metadata, .to = Block::Between },
                                  Bound{ .line = "DATA_START", .from = Block::Between, .to = Block::Data },
                                  Bound{ .line = "DATA_STOP", .from = Block::Data, .to = Block::Header } };
        const auto* const here =
            std::ranges::find_if( all, [&]( const Bound& b ) { return line == b.line && block_ == b.from; } );
        if ( here == all.end() )
        {
            return false;
        }
        block_ = here->to;
        return true;
    }

    [[nodiscard]] std::expected< void, Error > version(
        std::size_t n, std::string_view line, const std::string& key, const std::string& value )
    {
        if ( key != "CCSDS_TDM_VERS" || ( value != "1.0" && value != "2.0" ) )
        {
            return fail(
                n, std::format( "CCSDS_TDM_VERS = 1.0 or 2.0 opens a tracking data message, not '{}'", line ) );
        }
        block_ = Block::Header;
        return {};
    }

    [[nodiscard]] std::expected< void, Error > header( std::size_t n, const std::string& key ) const
    {
        if ( segments_.empty() && ( key == "CREATION_DATE" || key == "ORIGINATOR" || key == "MESSAGE_ID" ) )
        {
            return {};
        }
        return fail( n, std::format( "the keyword {} outside a segment", key ) );
    }

    [[nodiscard]] std::expected< void, Error > metadata(
        std::size_t n, const std::string& key, const std::string& value )
    {
        if ( !metadata_known( key ) )
        {
            if ( among( numbered_metadata_keys, key ) || among( metadata_keys, numbered( key ).key ) )
            {
                return fail( n, misnumbered( key, among( numbered_metadata_keys, key ) ) );
            }
            const std::vector< std::string > names( metadata_keys.begin(), metadata_keys.end() );
            return fail(
                n, std::format(
                       "the metadata keyword {} is not the standard's{}", key, config::did_you_mean( key, names ) ) );
        }
        if ( !segments_.back().metadata.emplace( key, Entry{ .value = value, .line = n } ).second )
        {
            return fail( n, std::format( "{} given twice", key ) );
        }
        return {};
    }

    [[nodiscard]] std::expected< void, Error > data( std::size_t n, const std::string& given, const std::string& text )
    {
        const auto known = data_keyword( given );
        if ( !known )
        {
            const bool with = among( numbered_data_keys, given );
            return fail(
                n, with || data_keyword( numbered( given ).key )
                       ? misnumbered( given, with )
                       : std::format( "the data keyword {} is not the standard's", given ) );
        }
        const Numbered& key = *known;
        if ( skip_.contains( given ) || skip_.contains( key.key ) || among( other_keys, key.key ) )
        {
            ++passed_over_[key.key];
            return {};
        }
        if ( among( refused_keys, key.key ) )
        {
            return fail(
                n, std::format(
                       "{} is a measurement the estimate does not take: name it in `skip` to leave it out", given ) );
        }
        const auto words = kvn::tokens( text );
        const auto tag = words.empty() ? std::nullopt : kvn::parse_time_tag( words[0] );
        const auto value = words.size() == 2 ? kvn::number( words[1] ) : std::nullopt;
        if ( !tag || !value )
        {
            return fail( n, std::format( "{}: an epoch and a number, not '{}'", given, text ) );
        }
        segments_.back().records.push_back(
            { .key = key.key, .number = key.number, .tag = *tag, .value = *value, .line = n } );
        return {};
    }
};

[[nodiscard]] std::expected< Lines, Error > lines_of( std::string_view text, const std::set< std::string >& skip )
{
    Lines out{ skip };
    std::size_t n = 0;
    while ( !text.empty() )
    {
        const auto end = text.find( '\n' );
        const std::string_view line = kvn::trim( text.substr( 0, end ) );
        text = end == std::string_view::npos ? std::string_view{} : text.substr( end + 1 );
        ++n;
        if ( line.empty() || kvn::comment( line ) )
        {
            continue;
        }
        if ( const auto ok = out.take( n, line ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    if ( const auto ok = out.ended(); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    return out;
}

// A segment's metadata as its measurements need it.
struct Setting
{
    const Segment* segment{ nullptr };
    const TdmSettings* asked{ nullptr };
    std::string time_system;
    std::vector< std::string > participants; // by number less one; empty: not named
    std::vector< int > path;

    [[nodiscard]] std::expected< double, Error > number( const std::string& key, double otherwise ) const
    {
        const Entry* const e = segment->find( key );
        if ( e == nullptr )
        {
            return otherwise;
        }
        const auto x = kvn::number( e->value );
        if ( !x )
        {
            return fail( e->line, std::format( "{} = '{}': a number", key, e->value ) );
        }
        return *x;
    }

    [[nodiscard]] std::string text( const std::string& key, const char* otherwise ) const
    {
        const Entry* const e = segment->find( key );
        return e == nullptr ? std::string{ otherwise } : kvn::upper( e->value );
    }

    [[nodiscard]] const std::string& participant( int number ) const
    {
        return participants[static_cast< std::size_t >( number - 1 )];
    }

    // The station's name as the caller has it.
    [[nodiscard]] std::string name( int number ) const
    {
        const std::string& p = participant( number );
        const auto own = asked->stations.find( p );
        return own == asked->stations.end() ? p : own->second;
    }

    [[nodiscard]] bool one_way() const noexcept { return path.size() == 2; }
    [[nodiscard]] int spacecraft() const noexcept { return one_way() ? path[0] : path[1]; }
    [[nodiscard]] int receiver() const noexcept { return path.back(); }

    [[nodiscard]] std::expected< Tdb, Error > epoch( const Record& r ) const
    {
        const auto t = time_frames::oem_epoch( r.tag, time_system );
        if ( !t )
        {
            return fail( r.line, t.error().message );
        }
        return *t;
    }
};

// The words of the standard's where it allows no others: one misspelt would read as the default.
[[nodiscard]] std::expected< void, Error > said_right( const Segment& s )
{
    struct Words
    {
        const char* key;
        std::array< const char*, 3 > words;
    };
    constexpr std::array all{ Words{ .key = "TIMETAG_REF", .words = { "TRANSMIT", "RECEIVE", "" } },
                              Words{ .key = "INTEGRATION_REF", .words = { "START", "MIDDLE", "END" } },
                              Words{ .key = "DATA_QUALITY", .words = { "RAW", "VALIDATED", "DEGRADED" } },
                              Words{ .key = "CORRECTIONS_APPLIED", .words = { "YES", "NO", "" } } };
    for ( const Words& w : all )
    {
        const Entry* const e = s.find( w.key );
        if ( e == nullptr || among( w.words, kvn::upper( e->value ) ) )
        {
            continue;
        }
        std::string list;
        for ( const std::string_view word : w.words )
        {
            list += word.empty() ? "" : std::format( "{}{}", list.empty() ? "" : ", ", word );
        }
        return fail( e->line, std::format( "{} = {}: one of {}", w.key, e->value, list ) );
    }
    return {};
}

[[nodiscard]] std::expected< Setting, Error > setting_of( const Segment& s, const TdmSettings& asked )
{
    Setting out{ .segment = &s, .asked = &asked, .time_system = {}, .participants = {}, .path = {} };
    const Entry* const system = s.find( "TIME_SYSTEM" );
    if ( system == nullptr )
    {
        return fail( s.line, "the segment has no TIME_SYSTEM" );
    }
    out.time_system = kvn::upper( system->value );
    out.participants.resize( 5 );
    for ( int k = 1; k <= 5; ++k )
    {
        if ( const Entry* const p = s.find( std::format( "PARTICIPANT_{}", k ) ) )
        {
            out.participants[static_cast< std::size_t >( k - 1 )] = p->value;
        }
    }
    if ( const auto ok = said_right( s ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( const Entry* const mode = s.find( "MODE" ); mode != nullptr && kvn::upper( mode->value ) != "SEQUENTIAL" )
    {
        return fail( mode->line, std::format( "MODE = {}: differenced data is not read", mode->value ) );
    }
    const Entry* const path = s.find( "PATH" );
    if ( path == nullptr )
    {
        return fail( s.line, "the segment has measurements and no PATH" );
    }
    for ( const char c : path->value )
    {
        if ( c >= '1' && c <= '5' )
        {
            out.path.push_back( c - '0' );
            if ( out.participants[static_cast< std::size_t >( c - '1' )].empty() )
            {
                return fail( path->line, std::format( "PATH = {}: no PARTICIPANT_{}", path->value, c ) );
            }
        }
        else if ( c != ',' && c != ' ' )
        {
            return fail( path->line, std::format( "PATH = {}: the participants' numbers with commas", path->value ) );
        }
    }
    if ( out.path.size() != 2 && out.path.size() != 3 )
    {
        return fail(
            path->line,
            std::format(
                "PATH = {}: from the spacecraft to a station (2,1), or from a station to it and back to one (1,2,1 or "
                "1,2,3); a relayed signal is not read",
                path->value ) );
    }
    if ( out.spacecraft() == out.receiver() || ( !out.one_way() && out.path[0] == out.path[1] ) )
    {
        return fail( path->line, std::format( "PATH = {}: a way from a participant to itself", path->value ) );
    }
    return out;
}

// An uplink's frequencies [Hz], each from its epoch on (3.5.2.9).
struct Uplink
{
    struct Step
    {
        Tdb epoch;
        double frequency{ 0.0 };
    };
    std::vector< Step > steps;
    std::size_t ramp{ 0 }; // the line of a rate that is not zero; 0: none

    // The frequency over [ from, to ], that at the first epoch taken to have held since `from`; or why there is none.
    [[nodiscard]] std::expected< double, std::string > over( const Tdb& from, const Tdb& to ) const
    {
        if ( to < steps.front().epoch )
        {
            return std::unexpected{ "the uplink's first frequency is of a later epoch" };
        }
        double f = steps.front().frequency;
        for ( std::size_t k = 0; k < steps.size() && !( to < steps[k].epoch ); ++k )
        {
            const Step& s = steps[k];
            if ( k > 0 && !( steps[k - 1].epoch < s.epoch ) && steps[k - 1].frequency != s.frequency )
            {
                return std::unexpected{ "the uplink has two frequencies at one epoch" };
            }
            if ( from < s.epoch && s.frequency != f )
            {
                return std::unexpected{ "the uplink's frequency changes within the count: it is not read" };
            }
            f = s.frequency;
        }
        return f;
    }
};

// By the sending station and the spacecraft: a segment's own, or every segment's, as a message may give them apart from
// the received ones.
using Uplinks = std::map< std::pair< std::string, std::string >, Uplink >;

[[nodiscard]] std::expected< double, Error > correction( const Setting& s, const char* key )
{
    const Entry* const e = s.segment->find( key );
    if ( e == nullptr )
    {
        return 0.0;
    }
    const auto value = s.number( key, 0.0 );
    if ( !value )
    {
        return std::unexpected{ value.error() };
    }
    const std::string applied = s.text( "CORRECTIONS_APPLIED", "" );
    if ( *value != 0.0 && applied != "YES" && applied != "NO" )
    {
        return fail( e->line, std::format( "{} without CORRECTIONS_APPLIED = YES or NO", key ) );
    }
    return applied == "NO" ? *value : 0.0;
}

[[nodiscard]] std::expected< void, Error > add_uplinks( Uplinks& out, const Setting& s )
{
    const auto add = correction( s, "CORRECTION_TRANSMIT" );
    if ( !add )
    {
        return std::unexpected{ add.error() };
    }
    for ( const Record& r : s.segment->records )
    {
        if ( !r.key.starts_with( "TRANSMIT_FREQ" ) || s.participant( r.number ).empty() )
        {
            continue;
        }
        // Of two participants the spacecraft is the one that does not send: an uplink alone has the PATH 1,2.
        const int craft = s.one_way() && r.number == s.spacecraft() ? s.receiver() : s.spacecraft();
        Uplink& u = out[{ s.name( r.number ), s.participant( craft ) }];
        if ( r.key == "TRANSMIT_FREQ_RATE" )
        {
            u.ramp = r.value != 0.0 && u.ramp == 0 ? r.line : u.ramp;
            continue;
        }
        const auto t = s.epoch( r );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        u.steps.push_back( { .epoch = *t, .frequency = r.value + *add } );
    }
    for ( auto& [names, u] : out )
    {
        std::ranges::stable_sort( u.steps, {}, &Uplink::Step::epoch );
    }
    return {};
}

// Whether a segment's data are left out whole, as its sender calls them degraded and `skip` has that word.
[[nodiscard]] bool left_out( const Segment& s, const TdmSettings& asked )
{
    const Entry* const e = s.find( "DATA_QUALITY" );
    return e != nullptr && kvn::upper( e->value ) == degraded && asked.skip.contains( std::string{ degraded } );
}

[[nodiscard]] std::expected< Uplinks, Error > uplinks_of(
    const std::vector< Segment >& segments, const TdmSettings& asked )
{
    Uplinks out;
    for ( const Segment& segment : segments )
    {
        if ( left_out( segment, asked ) || ( !segment.has( "TRANSMIT_FREQ" ) && !segment.has( "TRANSMIT_FREQ_RATE" ) ) )
        {
            continue;
        }
        const auto s = setting_of( segment, asked );
        if ( !s )
        {
            return std::unexpected{ s.error() };
        }
        if ( const auto ok = add_uplinks( out, *s ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    return out;
}

// One segment's records as measurements.
class Measuring
{
public:
    Measuring( Setting s, const Uplinks* uplinks, TdmTracking* out )
        : s_{ std::move( s ) }
        , uplinks_{ uplinks }
        , out_{ out }
    {
    }

    [[nodiscard]] std::expected< void, Error > run()
    {
        if ( !s_.segment->measures() )
        {
            out_->passed_over["TRANSMIT_FREQ"] += s_.segment->records.size();
            return {};
        }
        if ( auto ok = add_uplinks( own_, s_ ); !ok )
        {
            return ok;
        }
        if ( auto ok = prepare(); !ok )
        {
            return ok;
        }
        const bool doppler = s_.segment->has( "DOPPLER_INTEGRATED" ) || s_.segment->has( "DOPPLER_INSTANTANEOUS" );
        for ( const Record& r : s_.segment->records )
        {
            if ( r.key.starts_with( "TRANSMIT_FREQ" ) || ( r.key == "RECEIVE_FREQ" && doppler ) )
            {
                ++out_->passed_over[r.key]; // what a range rate was made from
                continue;
            }
            if ( auto ok = measure( r ); !ok )
            {
                return ok;
            }
        }
        return {};
    }

private:
    Setting s_;
    const Uplinks* uplinks_; // the message's
    Uplinks own_;            // this segment's, which come first
    TdmTracking* out_;
    int received_by_{ 0 };         // the participant of the received frequencies, one a segment
    double delay_received_{ 0.0 }; // the receiver's, off every tag [s]
    double delay_way_{ 0.0 };      // of the whole way, off a range [s]
    double half_{ 1.0 };           // a two-way value's share that is ours

    [[nodiscard]] std::expected< void, Error > prepare()
    {
        double way = 0.0;
        const auto add = [&]( const char* key, int participant ) -> std::expected< double, Error >
        {
            const std::string name = std::format( "{}_{}", key, participant );
            const auto x = s_.number( name, 0.0 );
            if ( x && !a_delay( *x ) )
            {
                return fail(
                    s_.segment->find( name )->line, std::format( "{} = {}: seconds, not negative", name, *x ) );
            }
            way += x ? *x : 0.0;
            return x;
        };
        const auto received = add( "RECEIVE_DELAY", s_.receiver() );
        const auto sent = add( "TRANSMIT_DELAY", s_.path.front() );
        if ( !received || !sent )
        {
            return std::unexpected{ received ? sent.error() : received.error() };
        }
        if ( !s_.one_way() ) // the transponder's, half of it in each
        {
            const auto in = add( "RECEIVE_DELAY", s_.spacecraft() );
            const auto on = add( "TRANSMIT_DELAY", s_.spacecraft() );
            if ( !in || !on )
            {
                return std::unexpected{ in ? on.error() : in.error() };
            }
        }
        if ( way != 0.0 && s_.asked->delays == TdmDelays::Unsaid )
        {
            return fail(
                s_.segment->line,
                "the segment names TRANSMIT_DELAY or RECEIVE_DELAY: whether the measurements still have them is an "
                "agreement with the station; say delays 'included' (they are taken off here) or 'removed'" );
        }
        if ( s_.asked->delays == TdmDelays::Included )
        {
            delay_received_ = *received;
            delay_way_ = way;
        }
        half_ = s_.asked->two_way == TdmTwoWay::Whole ? 0.5 : 1.0;
        return {};
    }

    [[nodiscard]] std::expected< void, Error > two_way_said( const Record& r ) const
    {
        if ( !s_.one_way() && s_.asked->two_way == TdmTwoWay::Unsaid )
        {
            return fail(
                r.line,
                std::format(
                    "a two-way {}: whether it is the whole way's, up and down, or half of it, is an agreement with the "
                    "station; say two_way 'whole' or 'half'",
                    r.key ) );
        }
        return {};
    }

    [[nodiscard]] std::size_t station( int participant )
    {
        const std::string name = s_.name( participant );
        const auto found = std::ranges::find( out_->stations, name );
        if ( found != out_->stations.end() )
        {
            return static_cast< std::size_t >( found - out_->stations.begin() );
        }
        out_->stations.push_back( name );
        return out_->stations.size() - 1;
    }

    // A measurement received `later` after its record's tag.
    [[nodiscard]] std::expected< void, Error > add(
        const Record& r, TrackingKind kind, double value, double later, double count = 0.0 )
    {
        const double sigma = s_.asked->sigma[static_cast< std::size_t >( kind )];
        if ( !( sigma > 0.0 ) )
        {
            return fail(
                r.line, std::format(
                            "{} gives a {}, for which there is no sigma: a message has none, so give sigma['{}'], or "
                            "name {} in "
                            "`skip` to leave it out",
                            r.key, tracking_kind_name( kind ), tracking_kind_name( kind ), r.key ) );
        }
        const auto t = s_.epoch( r );
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        const auto moved = time_frames::Duration::nearest( later - delay_received_ );
        if ( !moved || !std::isfinite( value ) )
        {
            return fail( r.line, std::format( "{} {}: beyond any orbit's", r.key, r.value ) );
        }
        TrackingMeasurement m{ .epoch = *t + *moved,
                               .station = station( s_.receiver() ),
                               .kind = kind,
                               .value = value,
                               .sigma = sigma,
                               .count = count };
        const bool two_way = kind == TrackingKind::Range || kind == TrackingKind::RangeRate;
        if ( two_way && s_.path.front() != s_.receiver() )
        {
            m.uplink = station( s_.path.front() );
        }
        out_->measurements.push_back( m );
        return {};
    }

    [[nodiscard]] std::expected< void, Error > measure( const Record& r )
    {
        const Entry* const ref = s_.segment->find( "TIMETAG_REF" );
        const bool sent = ref != nullptr && kvn::upper( ref->value ) == "TRANSMIT";
        if ( sent && r.key != "RANGE" )
        {
            return fail( r.line, std::format( "{} with TIMETAG_REF = TRANSMIT: a range's alone is read", r.key ) );
        }
        if ( r.key == "RANGE" )
        {
            return range( r, sent );
        }
        if ( r.key == "ANGLE_1" || r.key == "ANGLE_2" )
        {
            return angle( r );
        }
        return rate( r );
    }

    [[nodiscard]] std::expected< void, Error > range( const Record& r, bool sent )
    {
        const auto said = two_way_said( r );
        const auto add_km = correction( s_, "CORRECTION_RANGE" );
        const auto modulus = s_.number( "RANGE_MODULUS", 0.0 );
        if ( !said || !add_km || !modulus )
        {
            return std::unexpected{ first_error( said, add_km, modulus ) };
        }
        const std::string units = s_.text( "RANGE_UNITS", "KM" );
        if ( units != "KM" && units != "S" )
        {
            return fail( r.line, std::format( "RANGE_UNITS = {}: km or s is read", units ) );
        }
        const double unit = units == "S" ? speed_of_light : 1.0;
        if ( *modulus != 0.0 && *modulus * unit < widest_modulus )
        {
            return fail(
                r.line,
                std::format( "RANGE_MODULUS = {} {}: an ambiguous range, which is not read", *modulus, units ) );
        }
        const double given = ( r.value + *add_km ) * unit;
        // The whole way in the message, with its delays: what stands between the tag of the sending and of the
        // receiving.
        const double whole = s_.one_way() ? given : 2.0 * half_ * given;
        if ( !( std::abs( whole ) < 2.0 * farthest ) )
        {
            return fail(
                r.line, std::format( "a range of {:.4g} km: tracking is taken up to {:.0g} km", given, farthest ) );
        }
        const double way = whole - speed_of_light * delay_way_;
        return add(
            r, s_.one_way() ? TrackingKind::RangeOneWay : TrackingKind::Range, s_.one_way() ? way : 0.5 * way,
            sent ? whole / speed_of_light : 0.0 );
    }

    [[nodiscard]] std::expected< void, Error > angle( const Record& r )
    {
        const std::string type = s_.text( "ANGLE_TYPE", "" );
        if ( type != "AZEL" )
        {
            return fail(
                r.line, type.empty() ? std::string{ "angles without an ANGLE_TYPE" }
                                     : std::format( "ANGLE_TYPE = {}: azimuth and elevation (AZEL) are read", type ) );
        }
        const bool azimuth = r.key == "ANGLE_1";
        const auto add_deg = correction( s_, azimuth ? "CORRECTION_ANGLE_1" : "CORRECTION_ANGLE_2" );
        if ( !add_deg )
        {
            return std::unexpected{ add_deg.error() };
        }
        for ( const char* const key : { "CORRECTION_ABERRATION_YEARLY", "CORRECTION_ABERRATION_DIURNAL" } )
        {
            const auto left = correction( s_, key );
            if ( !left || *left != 0.0 )
            {
                return left ? fail( r.line, std::format( "{} not applied: azimuth and elevation have none", key ) )
                            : std::unexpected{ left.error() };
            }
        }
        return add(
            r, azimuth ? TrackingKind::Azimuth : TrackingKind::Elevation,
            ( r.value + *add_deg ) * std::numbers::pi / 180.0, 0.0 );
    }

    // From a count's tag to its end [s].
    [[nodiscard]] std::expected< double, Error > end_after_tag( const Record& r, double count ) const
    {
        const std::string at = s_.text( "INTEGRATION_REF", "" );
        if ( !a_count( count ) || at.empty() )
        {
            return fail(
                r.line,
                std::format(
                    "{} needs INTEGRATION_INTERVAL above zero, a day at most, and INTEGRATION_REF = START, MIDDLE "
                    "or END: what the count is and where its tag stands",
                    r.key ) );
        }
        if ( at == "START" )
        {
            return count;
        }
        return at == "MIDDLE" ? 0.5 * count : 0.0;
    }

    // DOPPLER_INTEGRATED, DOPPLER_INSTANTANEOUS, and RECEIVE_FREQ with its uplink's frequency.
    [[nodiscard]] std::expected< void, Error > rate( const Record& r )
    {
        if ( s_.one_way() )
        {
            return fail(
                r.line,
                std::format(
                    "a one-way {} has the spacecraft's oscillator in it, which the estimate does not model: name it in "
                    "`skip` to leave it out",
                    r.key ) );
        }
        const auto interval = s_.number( "INTEGRATION_INTERVAL", 0.0 );
        if ( !interval )
        {
            return std::unexpected{ interval.error() };
        }
        const bool counted = r.key == "DOPPLER_INTEGRATED" || ( r.key == "RECEIVE_FREQ" && *interval != 0.0 );
        const double count = counted ? *interval : 0.0;
        const auto after = counted ? end_after_tag( r, count ) : std::expected< double, Error >{ 0.0 };
        if ( !after )
        {
            return std::unexpected{ after.error() };
        }
        const double later = *after;
        if ( r.key == "RECEIVE_FREQ" )
        {
            if ( received_by_ != 0 && r.number != 0 && r.number != received_by_ )
            {
                return fail(
                    r.line,
                    std::format(
                        "RECEIVE_FREQ_{} beside RECEIVE_FREQ_{}: one PATH is of one of them, give each its segment",
                        r.number, received_by_ ) );
            }
            received_by_ = r.number != 0 ? r.number : received_by_;
            const auto value = by_frequency( r, later, count );
            return value ? add( r, TrackingKind::RangeRate, *value, later, count )
                         : std::expected< void, Error >{ std::unexpected{ value.error() } };
        }
        const auto said = two_way_said( r );
        const auto add_km_s = correction( s_, "CORRECTION_DOPPLER" );
        if ( !said || !add_km_s )
        {
            return std::unexpected{ said ? add_km_s.error() : said.error() };
        }
        return add( r, TrackingKind::RangeRate, half_ * ( r.value + *add_km_s ), later, count );
    }

    // The mean received frequency over a count is the uplink's times the transponder's ratio, less by the whole way's
    // rate over c: exactly so for an uplink at one frequency.
    [[nodiscard]] std::expected< double, Error > by_frequency( const Record& r, double later, double count ) const
    {
        const auto add_hz = correction( s_, "CORRECTION_RECEIVE" );
        const auto offset = s_.number( "FREQ_OFFSET", 0.0 );
        const auto over = s_.number( "TURNAROUND_NUMERATOR", 0.0 );
        const auto under = s_.number( "TURNAROUND_DENOMINATOR", 0.0 );
        const auto t = s_.epoch( r );
        for ( const auto* const e : { &add_hz, &offset, &over, &under } )
        {
            if ( !*e )
            {
                return std::unexpected{ e->error() };
            }
        }
        if ( !t )
        {
            return std::unexpected{ t.error() };
        }
        if ( ( *over != 0.0 ) != ( *under != 0.0 ) )
        {
            return fail( r.line, "TURNAROUND_NUMERATOR and TURNAROUND_DENOMINATOR stand together" );
        }
        const double ratio = *over != 0.0 ? *over / *under : s_.asked->turnaround;
        if ( !( ratio > 0.0 ) )
        {
            return fail(
                r.line, "received frequencies without TURNAROUND_NUMERATOR and TURNAROUND_DENOMINATOR: give the "
                        "transponder's ratio (turnaround)" );
        }
        const int sender = s_.path.front();
        const std::string& craft = s_.participant( s_.spacecraft() );
        const std::pair names{ s_.name( sender ), craft };
        const Uplinks& from = own_.contains( names ) && !own_.at( names ).steps.empty() ? own_ : *uplinks_;
        const auto u = from.find( names );
        if ( u == from.end() || u->second.steps.empty() )
        {
            return fail(
                r.line, std::format( "received frequencies without the uplink's (TRANSMIT_FREQ_{})", sender ) );
        }
        if ( u->second.ramp != 0 )
        {
            return fail( u->second.ramp, "a ramped uplink (TRANSMIT_FREQ_RATE) is not read" );
        }
        const auto span = time_frames::Duration::nearest( count - later + longest_round_trip );
        const auto after = time_frames::Duration::nearest( later );
        if ( !span || !after )
        {
            return fail( r.line, "a count that is no duration" );
        }
        const auto f = u->second.over( *t - *span, *t + *after );
        if ( !f || !( *f > 0.0 ) )
        {
            return fail( r.line, f ? std::string{ "an uplink's frequency that is not above zero" } : f.error() );
        }
        const double rate = 0.5 * speed_of_light * ( 1.0 - ( r.value + *add_hz + *offset ) / ( ratio * *f ) );
        if ( !( std::abs( rate ) < fastest ) )
        {
            return fail(
                r.line, std::format(
                            "a range rate of {:.4g} km/s from the received frequency with the turnaround ratio {:.9g} "
                            "on {} Hz: "
                            "the ratio or FREQ_OFFSET is not this signal's",
                            rate, ratio, *f ) );
        }
        return rate;
    }
};

// The names with commas between them.
[[nodiscard]] std::string listed( const std::set< std::string >& names )
{
    std::string out;
    for ( const std::string& n : names )
    {
        out += std::format( "{}{}", out.empty() ? "" : ", ", n );
    }
    return out;
}

// The segments that measure the spacecraft asked for, and its name; an error where the message does not say which.
struct Tracked
{
    std::string spacecraft;
    std::vector< Setting > segments;
};

[[nodiscard]] std::expected< Tracked, Error > tracked(
    const std::vector< Segment >& segments, const TdmSettings& asked )
{
    Tracked out{ .spacecraft = asked.spacecraft, .segments = {} };
    std::set< std::string > crafts;
    for ( const Segment& segment : segments )
    {
        if ( segment.records.empty() || left_out( segment, asked ) )
        {
            continue;
        }
        auto s = setting_of( segment, asked );
        if ( !s )
        {
            return std::unexpected{ s.error() };
        }
        const std::string craft = s->participant( s->spacecraft() );
        if ( segment.measures() )
        {
            if ( const Entry* const q = segment.find( "DATA_QUALITY" );
                 q != nullptr && kvn::upper( q->value ) == degraded )
            {
                return fail(
                    q->line, "DATA_QUALITY = DEGRADED: the segment's sender found faults in it; name DEGRADED in "
                             "`skip` to leave such segments out" );
            }
            crafts.insert( craft );
        }
        if ( asked.spacecraft.empty() || asked.spacecraft == craft )
        {
            out.segments.push_back( std::move( *s ) );
        }
    }
    if ( asked.spacecraft.empty() && crafts.size() > 1 )
    {
        return fail( std::format( "the message tracks {}: say which (spacecraft)", listed( crafts ) ) );
    }
    if ( !asked.spacecraft.empty() && !crafts.contains( asked.spacecraft ) )
    {
        return fail(
            std::format( "no spacecraft '{}' in the message, which tracks {}", asked.spacecraft, listed( crafts ) ) );
    }
    if ( asked.spacecraft.empty() && !crafts.empty() )
    {
        out.spacecraft = *crafts.begin();
    }
    return out;
}

} // namespace

std::expected< TdmTracking, Error > parse_tdm( std::string_view text, const TdmSettings& settings )
{
    for ( const std::string& key : settings.skip )
    {
        if ( key != degraded && !data_keyword( key ) && !data_keyword( key + "_1" ) )
        {
            return fail( std::format( "skip names '{}', which is no data keyword of the standard's", key ) );
        }
    }
    const auto lines = lines_of( text, settings.skip );
    if ( !lines )
    {
        return std::unexpected{ lines.error() };
    }
    const auto uplinks = uplinks_of( lines->segments(), settings );
    if ( !uplinks )
    {
        return std::unexpected{ uplinks.error() };
    }
    const auto of = tracked( lines->segments(), settings );
    if ( !of )
    {
        return std::unexpected{ of.error() };
    }
    TdmTracking out{
        .spacecraft = of->spacecraft, .stations = {}, .measurements = {}, .passed_over = lines->passed_over()
    };
    for ( const Setting& s : of->segments )
    {
        if ( const auto ok = Measuring{ s, &*uplinks, &out }.run(); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    if ( out.measurements.empty() )
    {
        std::set< std::string > had;
        for ( const auto& [key, count] : out.passed_over )
        {
            had.insert( std::format( "{} ({})", key, count ) );
        }
        return fail(
            std::format(
                "no measurement of an orbit in the message{}{}",
                had.empty() ? "" : "; passed over: ", listed( had ) ) );
    }
    return out;
}

std::expected< TdmTracking, Error > read_tdm( const std::filesystem::path& path, const TdmSettings& settings )
{
    std::ifstream in{ path, std::ios::binary };
    if ( !in )
    {
        return fail( std::format( "cannot read '{}'", path.string() ) );
    }
    const std::string text{ std::istreambuf_iterator< char >{ in }, std::istreambuf_iterator< char >{} };
    auto out = parse_tdm( text, settings );
    if ( !out )
    {
        out.error().message = std::format( "{}: {}", path.string(), out.error().message );
    }
    return out;
}

} // namespace lunorbit::estimation
