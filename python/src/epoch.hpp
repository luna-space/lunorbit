// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The Python epoch (spec 0042 section 4.1): one class, an instant held exactly in the scale it was written in (TAI, TT,
// TDB, GPS time, or UTC held on TAI), and the casters through which every binding keeps the engine's Epoch< TDB > and
// Epoch< GPS > in its signatures: such an argument takes an Epoch of any scale, or its text, and brings it to its own
// scale; such a result is an Epoch in the engine's scale. time.cpp binds the class.
#include <algorithm>
#include <array>
#include <cmath>
#include <compare>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/host/config/units.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/config.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit_python
{

// The scale a Python epoch is in: the engine's four, and UTC.
enum class Scale : std::uint8_t
{
    TAI,
    TT,
    TDB,
    GPS,
    UTC, // held on TAI through the leap seconds (spec 0006 (10), (11)): its arithmetic is TAI's, its text UTC's
};

// An instant: the exact time from 2000-01-01T00:00:00 of its scale (UTC's: of TAI).
struct PyEpoch
{
    Scale scale{ Scale::TDB };
    lunorbit::time_frames::Duration offset;
};

namespace epoch_impl
{

namespace tf = lunorbit::time_frames;

struct ScaleName
{
    std::string_view name;
    Scale scale;
};

inline constexpr std::array< ScaleName, 5 > scale_names{ { { .name = "UTC", .scale = Scale::UTC },
                                                           { .name = "TAI", .scale = Scale::TAI },
                                                           { .name = "TT", .scale = Scale::TT },
                                                           { .name = "TDB", .scale = Scale::TDB },
                                                           { .name = "GPS", .scale = Scale::GPS } } };

inline constexpr std::string_view scale_list = "UTC, TAI, TT, TDB, GPS";

// The documents' years, 0000 to 9999 (time_frames/host/config.hpp): the range of a Python epoch too.
inline constexpr std::int64_t first_second = -lunorbit::config::detail::epoch_config_impl::days_before * 86'400;
inline constexpr std::int64_t end_second = lunorbit::config::detail::epoch_config_impl::days_after * 86'400;

[[nodiscard]] inline const tf::LeapSecondTable& leap_seconds()
{
    static const tf::LeapSecondTable table = tf::LeapSecondTable::iers();
    return table;
}

template< tf::TimeScale S >
[[nodiscard]] constexpr Scale scale_of() noexcept
{
    switch ( S )
    {
    case tf::TimeScale::TAI:
        return Scale::TAI;
    case tf::TimeScale::TT:
        return Scale::TT;
    case tf::TimeScale::TDB:
        return Scale::TDB;
    case tf::TimeScale::GPS:
        break;
    }
    return Scale::GPS;
}

// Spec 0042 (2)'s inverse: the TT epoch whose TDB (the engine's tdb_from_tt) is the one given, so that an epoch taken
// to TDB and back is itself. The engine's tt_from_tdb evaluates the series at the TDB epoch and lands up to 6e-13 s
// from it: the start of a fixed-point iteration, which ends in a step or two. Where the rounded series leaves no
// such epoch (about three in 10^10 of them, at a step of the series' double), one within its step of 60 as.
[[nodiscard]] inline tf::Duration tt_of_tdb( const tf::Duration& tdb )
{
    tf::Duration tt = tf::tt_from_tdb( tf::Epoch< tf::TimeScale::TDB >::from_offset( tdb ) ).offset();
    for ( int k = 0; k < 4; ++k )
    {
        const tf::Duration miss = tf::tdb_from_tt( tf::Epoch< tf::TimeScale::TT >::from_offset( tt ) ).offset() - tdb;
        if ( miss == tf::Duration{} )
        {
            break;
        }
        tt -= miss;
    }
    return tt;
}

// Spec 0042 (1), (2): the instant in TT.
[[nodiscard]] inline tf::Duration tt_offset( const PyEpoch& e )
{
    switch ( e.scale )
    {
    case Scale::TAI:
    case Scale::UTC:
        return e.offset + tf::tt_minus_tai();
    case Scale::GPS:
        return e.offset - tf::gps_minus_tai() + tf::tt_minus_tai();
    case Scale::TDB:
        return tt_of_tdb( e.offset );
    case Scale::TT:
        break;
    }
    return e.offset;
}

} // namespace epoch_impl

[[nodiscard]] constexpr std::string_view scale_name( Scale s ) noexcept
{
    for ( const auto& n : epoch_impl::scale_names )
    {
        if ( n.scale == s )
        {
            return n.name;
        }
    }
    return "?";
}

[[nodiscard]] constexpr std::optional< Scale > scale_named( std::string_view name ) noexcept
{
    for ( const auto& n : epoch_impl::scale_names )
    {
        if ( n.name == name )
        {
            return n.scale;
        }
    }
    return std::nullopt;
}

// The scale of a name, or the message that lists the scales.
[[nodiscard]] inline std::expected< Scale, std::string > scale_or_message( std::string_view name )
{
    if ( const auto s = scale_named( name ) )
    {
        return *s;
    }
    return std::unexpected{ std::format( "'{}' is not a time scale: one of {}", name, epoch_impl::scale_list ) };
}

// Spec 0042 (1), (2): the same instant in another scale; exact between TAI, TT, GPS time and UTC, by the series of
// spec 0011 (2) to TDB (the engine's tdb_from_tt) and by its inverse from TDB. An epoch already in the scale is
// given back unchanged.
[[nodiscard]] inline PyEpoch in_scale( const PyEpoch& e, Scale to )
{
    namespace tf = lunorbit::time_frames;
    if ( e.scale == to )
    {
        return e;
    }
    const tf::Duration tt = epoch_impl::tt_offset( e );
    switch ( to )
    {
    case Scale::TAI:
    case Scale::UTC:
        return PyEpoch{ .scale = to, .offset = tt - tf::tt_minus_tai() };
    case Scale::GPS:
        return PyEpoch{ .scale = to, .offset = tt - tf::tt_minus_tai() + tf::gps_minus_tai() };
    case Scale::TDB:
        return PyEpoch{ .scale = to,
                        .offset = tf::tdb_from_tt( tf::Epoch< tf::TimeScale::TT >::from_offset( tt ) ).offset() };
    case Scale::TT:
        break;
    }
    return PyEpoch{ .scale = to, .offset = tt };
}

// The instant on TAI and in TDB. Two epochs of different scales are compared as instants: exactly on TAI between
// UTC, TAI, TT and GPS time, and in TDB where one of them is TDB's, to which (2) takes every epoch one way. An
// epoch is hashed by its instant in TDB, which equal epochs of either kind share.
[[nodiscard]] inline lunorbit::time_frames::Duration tai_offset( const PyEpoch& e )
{
    return in_scale( e, Scale::TAI ).offset;
}

[[nodiscard]] inline lunorbit::time_frames::Duration tdb_offset( const PyEpoch& e )
{
    return in_scale( e, Scale::TDB ).offset;
}

[[nodiscard]] inline std::strong_ordering compare( const PyEpoch& a, const PyEpoch& b )
{
    if ( a.scale == b.scale )
    {
        return a.offset <=> b.offset;
    }
    if ( a.scale == Scale::TDB || b.scale == Scale::TDB )
    {
        return tdb_offset( a ) <=> tdb_offset( b );
    }
    return tai_offset( a ) <=> tai_offset( b );
}

// The engine's epoch in its scale S of a Python epoch in any, and back.
template< lunorbit::time_frames::TimeScale S >
[[nodiscard]] lunorbit::time_frames::Epoch< S > engine_epoch( const PyEpoch& e )
{
    return lunorbit::time_frames::Epoch< S >::from_offset( in_scale( e, epoch_impl::scale_of< S >() ).offset );
}

template< lunorbit::time_frames::TimeScale S >
[[nodiscard]] PyEpoch python_epoch( const lunorbit::time_frames::Epoch< S >& e )
{
    return PyEpoch{ .scale = epoch_impl::scale_of< S >(), .offset = e.offset() };
}

// Many epochs as an argument (spec 0042 convention 2 and section 4.3): a sequence of Epochs or of their texts, or a
// grid (lunorbit.time's Epochs: `start` and each epoch's `seconds` after it), which is read as its start and its
// array, so that no Epoch object is made for a point.
template< lunorbit::time_frames::TimeScale S >
struct EpochList
{
    std::vector< lunorbit::time_frames::Epoch< S > > epochs{}; // NOLINT(readability-redundant-member-init)
};

// An epoch within the calendar's years and, in UTC, within the leap seconds' table; else why not.
[[nodiscard]] inline std::expected< PyEpoch, std::string > checked( const PyEpoch& e )
{
    namespace tf = lunorbit::time_frames;
    if ( e.offset.seconds() < epoch_impl::first_second || e.offset.seconds() >= epoch_impl::end_second )
    {
        return std::unexpected{ std::string{ "the epoch lies outside the years 0000 to 9999" } };
    }
    if ( e.scale == Scale::UTC &&
         !tf::tai_to_utc( tf::Epoch< tf::TimeScale::TAI >::from_offset( e.offset ), epoch_impl::leap_seconds() ) )
    {
        return std::unexpected{ std::string{
            "the epoch lies before 1972-01-01, where UTC's leap seconds begin: use TAI, TT, TDB or GPS" } };
    }
    return e;
}

// The epoch `seconds` later, the seconds as the nearest attosecond to the double's value.
[[nodiscard]] inline std::expected< PyEpoch, std::string > shifted( const PyEpoch& e, double seconds )
{
    namespace tf = lunorbit::time_frames;
    const auto d = tf::Duration::nearest( seconds );
    if ( !std::isfinite( seconds ) || !d || std::abs( seconds ) > 4e11 )
    {
        return std::unexpected{ std::format( "{} s is not a time an epoch can move by", seconds ) };
    }
    return checked( PyEpoch{ .scale = e.scale, .offset = e.offset + *d } );
}

namespace epoch_impl
{

// A text in the engine's scale S, as the documents read it (a calendar date or a day count).
template< tf::TimeScale S >
[[nodiscard]] std::expected< PyEpoch, std::string > read_in( std::string_view text )
{
    const auto e = lunorbit::config::Scalar< tf::Epoch< S > >::read( text );
    if ( !e )
    {
        return std::unexpected{ e.error() };
    }
    return python_epoch( *e );
}

} // namespace epoch_impl

// ISO 8601's and RFC 3339's other spellings as the one form the readers take (spec 0042 section 4.9 (3)): a UTC date
// that ends in Z or +00:00 ('2026-03-01T12:00:00Z'), and a space between the date and the time in the T's place.
[[nodiscard]] inline std::string one_form( std::string_view text )
{
    std::string out{ text };
    const std::size_t colon = out.find( ':' );
    for ( const std::string_view utc : { std::string_view{ "Z" }, std::string_view{ "+00:00" } } )
    {
        if ( out.ends_with( utc ) && colon < out.size() - utc.size() )
        {
            out.resize( out.size() - utc.size() );
            out.resize( out.find_last_not_of( ' ' ) + 1 );
            out += " UTC";
            break;
        }
    }
    // The date's digits and hyphens, one space, and the time's two digits and a colon.
    if ( const std::size_t space = out.find_first_not_of( "0123456789-" );
         space != std::string::npos && space >= 8 && out[space] == ' ' && colon == space + 3 )
    {
        out[space] = 'T';
    }
    return out;
}

// Spec 0042's text: a calendar date or a day count, then the scale.
[[nodiscard]] inline std::expected< PyEpoch, std::string > parse_epoch_text( std::string_view given )
{
    namespace tf = lunorbit::time_frames;
    namespace cfg = lunorbit::config;
    const std::string held = one_form( given );
    const std::string_view text = held;
    const std::size_t space = text.rfind( ' ' );
    const auto scale =
        space == std::string_view::npos ? std::optional< Scale >{} : scale_named( text.substr( space + 1 ) );
    if ( !scale )
    {
        return std::unexpected{ std::format(
            "'{}' is not an epoch: YYYY-MM-DDThh:mm:ss[.f] SCALE, or days from 2000-01-01T00:00:00 SCALE, with SCALE "
            "one of {}",
            text, epoch_impl::scale_list ) };
    }
    switch ( *scale )
    {
    case Scale::TAI:
        return epoch_impl::read_in< tf::TimeScale::TAI >( text );
    case Scale::TT:
        return epoch_impl::read_in< tf::TimeScale::TT >( text );
    case Scale::TDB:
        return epoch_impl::read_in< tf::TimeScale::TDB >( text );
    case Scale::GPS:
        return epoch_impl::read_in< tf::TimeScale::GPS >( text );
    case Scale::UTC:
        break;
    }
    if ( cfg::detail::epoch_config_impl::day_count( text.substr( 0, space ) ) )
    {
        return std::unexpected{ std::format(
            "'{}': a day count in UTC is refused, as its days differ in length: write a calendar date, or the count "
            "in TAI, TT, TDB or GPS",
            text ) };
    }
    const auto tai = tf::parse_epoch< tf::TimeScale::TAI >( text );
    if ( !tai )
    {
        return std::unexpected{ tai.error().message };
    }
    return PyEpoch{ .scale = Scale::UTC, .offset = tai->offset() };
}

// The decimals of a second that the attoseconds need: none for whole seconds.
[[nodiscard]] constexpr int exact_digits( const lunorbit::time_frames::Duration& d ) noexcept
{
    std::int64_t atto = d.attoseconds();
    int digits = atto == 0 ? 0 : 18;
    while ( atto != 0 && atto % 10 == 0 )
    {
        atto /= 10;
        --digits;
    }
    return digits;
}

// The text with `digits` decimals of a second (none: exact), the scale after it. A checked epoch always has one.
[[nodiscard]] inline std::string epoch_text( const PyEpoch& e, std::optional< int > digits = std::nullopt )
{
    namespace tf = lunorbit::time_frames;
    const int n = digits ? std::clamp( *digits, 0, 18 ) : exact_digits( e.offset );
    switch ( e.scale )
    {
    case Scale::TAI:
        return tf::format_epoch( tf::Epoch< tf::TimeScale::TAI >::from_offset( e.offset ), n );
    case Scale::TT:
        return tf::format_epoch( tf::Epoch< tf::TimeScale::TT >::from_offset( e.offset ), n );
    case Scale::TDB:
        return tf::format_epoch( tf::Epoch< tf::TimeScale::TDB >::from_offset( e.offset ), n );
    case Scale::GPS:
        return tf::format_epoch( tf::Epoch< tf::TimeScale::GPS >::from_offset( e.offset ), n );
    case Scale::UTC:
        break;
    }
    const auto tai = tf::Epoch< tf::TimeScale::TAI >::from_offset( e.offset );
    const auto text = tf::format_utc( tai, epoch_impl::leap_seconds(), n );
    return text ? *text : tf::format_epoch( tai, n ); // before the table (never a checked epoch): TAI's text
}

// The text for a summary (a flight's, an arc's, an interval set's): exact to the microsecond, no further.
[[nodiscard]] inline std::string brief_text( const PyEpoch& e )
{
    return epoch_text( e, std::min( exact_digits( e.offset ), 6 ) );
}

// An epoch as it was given, in its own scale (an Epoch of any scale, or its text): for a binding that counts seconds
// on from it as Python's `epoch + seconds` does.
struct GivenEpoch
{
    PyEpoch epoch;
};

// Where a span ends as it was given (spec 0042 section 4.10 (5)): an epoch, or a duration from its start, seconds or a
// text with its unit ("12 h").
struct GivenEnd
{
    std::variant< double, PyEpoch > given{ 0.0 };
};

// The end of a span from `start`, its seconds counted in the start's own scale.
[[nodiscard]] inline std::expected< PyEpoch, std::string > end_from( const PyEpoch& start, const GivenEnd& end )
{
    const auto* seconds = std::get_if< double >( &end.given );
    return seconds != nullptr ? shifted( start, *seconds ) : std::get< PyEpoch >( end.given );
}

// A span's end from its text: an epoch's, or a duration's; what is wrong with one that is neither, as an epoch where it
// begins as a date does and as a duration elsewhere.
[[nodiscard]] inline std::expected< GivenEnd, std::string > end_of_text( std::string_view text )
{
    auto epoch = parse_epoch_text( text );
    if ( epoch )
    {
        return GivenEnd{ .given = *epoch };
    }
    const auto seconds = lunorbit::config::parse_quantity( text, lunorbit::config::units::time );
    if ( seconds )
    {
        return GivenEnd{ .given = *seconds };
    }
    const bool date = text.size() > 4 && text[4] == '-' &&
                      std::ranges::all_of( text.substr( 0, 4 ), []( char c ) { return c >= '0' && c <= '9'; } );
    return std::unexpected{ date ? epoch.error()
                                 : std::format( "'{}' is no epoch and no duration: {}", text, seconds.error() ) };
}

} // namespace lunorbit_python

namespace nanobind::detail
{

// An argument whose text may not read (spec 0042 section 4.9 (9)): such a text is taken with what is wrong with it, and
// the call refuses it with that, a ValueError, where nanobind would only say that no overload takes the arguments. A
// caster's operators may throw; its from_python may not. Inside a container (can_cast) the text is not taken.
template< class V >
struct RefusingCaster // NOLINT(misc-use-internal-linkage): the base of type_caster specialisations
{
    using Value = V;
    template< class T >
    using Cast = movable_cast_t< T >;

    template< class T >
    [[nodiscard]] bool can_cast() const noexcept
    {
        return !refused;
    }

    explicit operator Value*() { return &checked(); }
    explicit operator Value&() { return checked(); }
    explicit operator Value&&() { return std::move( checked() ); }

    Value value{};
    std::optional< std::string > refused{}; // NOLINT(readability-redundant-member-init)

private:
    [[nodiscard]] Value& checked()
    {
        if ( refused )
        {
            throw value_error( refused->c_str() );
        }
        return value;
    }
};

// The epoch a Python string says, or what is wrong with it; none where the object is no string (or none in UTF-8).
[[nodiscard]] inline std::optional< std::expected< lunorbit_python::PyEpoch, std::string > > epoch_of_text(
    handle src ) noexcept
{
    if ( !PyUnicode_Check( src.ptr() ) )
    {
        return std::nullopt;
    }
    Py_ssize_t size = 0;
    const char* text = PyUnicode_AsUTF8AndSize( src.ptr(), &size );
    if ( text == nullptr )
    {
        PyErr_Clear();
        return std::nullopt;
    }
    return lunorbit_python::parse_epoch_text( std::string_view{ text, static_cast< std::size_t >( size ) } );
}

// An epoch as an argument and a result (spec 0042 section 4.1, convention 2), the engine's in its scale or one kept as
// given (GivenEpoch): an Epoch of any scale, or, where conversions are allowed (never in an overload's first pass), its
// text.
template< class V >
struct EpochCaster : RefusingCaster< V > // NOLINT(misc-use-internal-linkage): the base of type_caster specialisations
{
    using Python = make_caster< lunorbit_python::PyEpoch >;

    // The names as text: nanobind copies what stands between an input's and an output's markers as it is, a type's
    // placeholder too, so the class is named as nanobind itself would name it.
    static constexpr auto Name = io_name( "lunorbit._lunorbit.Epoch | str", "lunorbit._lunorbit.Epoch" );

    bool from_python( handle src, uint32_t flags, cleanup_list* cleanup ) noexcept
    {
        this->refused.reset();
        if ( src.is_none() )
        {
            return false;
        }
        Python epoch;
        if ( epoch.from_python( src, flags & ~static_cast< uint32_t >( cast_flags::convert ), cleanup ) )
        {
            this->value = taken( epoch.operator lunorbit_python::PyEpoch&() );
            return true;
        }
        if ( ( flags & static_cast< uint32_t >( cast_flags::convert ) ) == 0 )
        {
            return false;
        }
        const auto read = epoch_of_text( src );
        if ( !read )
        {
            return false;
        }
        if ( *read )
        {
            this->value = taken( **read );
        }
        else
        {
            this->refused = read->error();
        }
        return true;
    }

    static handle from_cpp( const V& v, rv_policy /*policy*/, cleanup_list* cleanup ) noexcept
    {
        if constexpr ( std::same_as< V, lunorbit_python::GivenEpoch > )
        {
            return Python::from_cpp( v.epoch, rv_policy::move, cleanup );
        }
        else
        {
            return Python::from_cpp( lunorbit_python::python_epoch( v ), rv_policy::move, cleanup );
        }
    }

    static handle from_cpp( const V* v, rv_policy policy, cleanup_list* cleanup ) noexcept
    {
        return v == nullptr ? none().release() : from_cpp( *v, policy, cleanup );
    }

private:
    [[nodiscard]] static V taken( const lunorbit_python::PyEpoch& e )
    {
        if constexpr ( std::same_as< V, lunorbit_python::GivenEpoch > )
        {
            return V{ .epoch = e };
        }
        else
        {
            return lunorbit_python::engine_epoch< V::scale >( e );
        }
    }
};

template<>
struct type_caster< lunorbit_python::GivenEpoch > : EpochCaster< lunorbit_python::GivenEpoch >
{
};

// A span's end (GivenEnd): a number of seconds, an Epoch, or the text of either.
template<>
struct type_caster< lunorbit_python::GivenEnd > : RefusingCaster< lunorbit_python::GivenEnd >
{
    static constexpr auto Name = const_name( "lunorbit._lunorbit.Epoch | str | float" );

    bool from_python( handle src, uint32_t flags, cleanup_list* cleanup ) noexcept
    {
        this->refused.reset();
        make_caster< double > seconds;
        if ( !src.is_none() && !isinstance< str >( src ) && seconds.from_python( src, flags, cleanup ) )
        {
            this->value.given = seconds.operator double&();
            return true;
        }
        make_caster< lunorbit_python::PyEpoch > epoch;
        if ( !src.is_none() &&
             epoch.from_python( src, flags & ~static_cast< uint32_t >( cast_flags::convert ), cleanup ) )
        {
            this->value.given = epoch.operator lunorbit_python::PyEpoch&();
            return true;
        }
        if ( !isinstance< str >( src ) || ( flags & static_cast< uint32_t >( cast_flags::convert ) ) == 0 )
        {
            return false;
        }
        Py_ssize_t size = 0;
        const char* text = PyUnicode_AsUTF8AndSize( src.ptr(), &size );
        if ( text == nullptr )
        {
            PyErr_Clear();
            return false;
        }
        auto read = lunorbit_python::end_of_text( std::string_view{ text, static_cast< std::size_t >( size ) } );
        if ( read )
        {
            this->value = *read;
        }
        else
        {
            this->refused = std::move( read ).error();
        }
        return true;
    }
};

template<>
struct type_caster< lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB > >
    : EpochCaster< lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::TDB > >
{
};

template<>
struct type_caster< lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::GPS > >
    : EpochCaster< lunorbit::time_frames::Epoch< lunorbit::time_frames::TimeScale::GPS > >
{
};

// Many epochs (EpochList): a grid by its start and its seconds, point k the epoch `start + seconds[k]` as the grid's
// own entry k is; any other sequence entry by entry. A text is one epoch, never a sequence of them.
template< lunorbit::time_frames::TimeScale S >
struct type_caster< lunorbit_python::EpochList< S > > : RefusingCaster< lunorbit_python::EpochList< S > >
{
    using List = lunorbit_python::EpochList< S >;
    using Engine = lunorbit::time_frames::Epoch< S >;
    using Entries = make_caster< std::vector< Engine > >;

    static constexpr auto Name = const_name( "collections.abc.Sequence[lunorbit._lunorbit.Epoch | str]" );

    bool from_python( handle src, uint32_t flags, cleanup_list* cleanup ) noexcept
    {
        this->refused.reset();
        if ( src.is_none() || PyUnicode_Check( src.ptr() ) )
        {
            return false;
        }
        if ( PyObject_HasAttrString( src.ptr(), "seconds" ) == 1 && PyObject_HasAttrString( src.ptr(), "start" ) == 1 )
        {
            try
            {
                return from_grid( src );
            }
            catch ( ... )
            {
                PyErr_Clear();
                return false;
            }
        }
        Entries entries;
        if ( entries.from_python( src, flags, cleanup ) )
        {
            this->value.epochs = std::move( entries.value );
            return true;
        }
        if ( ( flags & static_cast< uint32_t >( cast_flags::convert ) ) != 0 )
        {
            this->refused = wrong_entry( src );
        }
        return this->refused.has_value();
    }

    static handle from_cpp( const List& l, rv_policy policy, cleanup_list* cleanup ) noexcept
    {
        return Entries::from_cpp( l.epochs, policy, cleanup );
    }

private:
    // The first text of a list or a tuple that is no epoch, and why; none where there is none.
    [[nodiscard]] static std::optional< std::string > wrong_entry( handle src ) noexcept
    {
        const bool list = PyList_Check( src.ptr() );
        if ( !list && !PyTuple_Check( src.ptr() ) )
        {
            return std::nullopt;
        }
        const Py_ssize_t n = list ? PyList_Size( src.ptr() ) : PyTuple_Size( src.ptr() );
        for ( Py_ssize_t k = 0; k < n; ++k )
        {
            const auto read = epoch_of_text( list ? PyList_GetItem( src.ptr(), k ) : PyTuple_GetItem( src.ptr(), k ) );
            if ( read && !*read )
            {
                return std::format( "epoch {} of {}: {}", k, n, read->error() );
            }
        }
        return std::nullopt;
    }

    bool from_grid( handle src )
    {
        namespace nb = nanobind;
        const auto start = nb::cast< lunorbit_python::PyEpoch >( src.attr( "start" ) );
        const auto seconds = nb::cast< nb::ndarray< const double, nb::ndim< 1 >, nb::c_contig, nb::device::cpu > >(
            src.attr( "seconds" ) );
        const std::size_t n = seconds.shape( 0 );
        this->value.epochs.clear();
        this->value.epochs.reserve( n );
        for ( std::size_t k = 0; k < n; ++k )
        {
            const auto e = lunorbit_python::shifted( start, seconds( k ) );
            if ( !e )
            {
                return false;
            }
            this->value.epochs.push_back( lunorbit_python::engine_epoch< S >( *e ) );
        }
        return true;
    }
};

} // namespace nanobind::detail
