// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python's Epoch (spec 0042 section 4.1): an instant held exactly in the scale it was written in, with its text, its
// scales, its arithmetic in seconds, its calendar fields and day numbers. The type and the casters that give it to
// every binding are epoch.hpp's; lunorbit/time.py has the grids.
#include <cmath>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/tuple.h>

#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/utc.hpp"

#include "common.hpp"

namespace lunorbit_python
{
// The file's own names in a namespace of their own: in a unity build (LUNORBIT_UNITY_BUILD) lunorbit_unity_id is a name
// of this file's, so that the bindings' helpers do not meet; the module's entry point forwards to them below.
namespace lunorbit_unity_id
{
namespace
{

namespace
{

namespace tf = lunorbit::time_frames;
using namespace nb::literals;

using Tai = tf::Epoch< tf::TimeScale::TAI >;

// A value, or Python's ValueError with the message.
template< class T >
T valid( std::expected< T, std::string > r )
{
    if ( !r )
    {
        throw nb::value_error( r.error().c_str() );
    }
    return std::move( *r );
}

Scale scale_arg( std::string_view name )
{
    return valid( scale_or_message( name ) );
}

// The calendar fields in the epoch's scale, UTC's through the leap seconds (second 60 inside one).
tf::DateTime fields( const PyEpoch& e )
{
    if ( e.scale == Scale::UTC )
    {
        const auto utc = tf::tai_to_utc( Tai::from_offset( e.offset ), epoch_impl::leap_seconds() );
        if ( !utc )
        {
            throw nb::value_error( "the epoch lies before 1972-01-01, where UTC's leap seconds begin" );
        }
        return *utc;
    }
    return tf::detail::calendar_from_offset( e.offset );
}

double second_of_day( const tf::TimeOfDay& t )
{
    return static_cast< double >( t.hour * 3'600 + t.minute * 60 + t.second ) +
           static_cast< double >( t.attoseconds ) / 1e18;
}

// The seconds of the UTC day `day` (days from 2000-01-01): 86 400, or 86 401 where it ends with a leap second.
double utc_day_length( std::int64_t day )
{
    const auto& table = epoch_impl::leap_seconds();
    const auto before = table.tai_minus_utc( day );
    const auto after = table.tai_minus_utc( day + 1 );
    if ( !before || !after )
    {
        throw nb::value_error( "the day lies before 1972-01-01, where UTC's leap seconds begin" );
    }
    return static_cast< double >( 86'400 + *after - *before );
}

// Spec 0042 (3): days from 2000-01-01T00:00:00 of the scale; in UTC the calendar day's number and the seconds of
// the day over that day's length.
double days_of( const PyEpoch& e )
{
    if ( e.scale == Scale::UTC )
    {
        const tf::DateTime f = fields( e );
        const std::int64_t day = tf::days_from_civil( f.date );
        return static_cast< double >( day ) + second_of_day( f.time ) / utc_day_length( day );
    }
    const std::int64_t day = tf::detail::floor_div( e.offset.seconds(), 86'400 );
    const double rest = static_cast< double >( e.offset.seconds() - day * 86'400 ) +
                        static_cast< double >( e.offset.attoseconds() ) / 1e18;
    return static_cast< double >( day ) + rest / 86'400.0;
}

// (3)'s inverse: the whole days exactly, the day's fraction to the nearest attosecond of its seconds.
PyEpoch from_days( double days, Scale scale )
{
    if ( !std::isfinite( days ) || std::abs( days ) > 4e6 )
    {
        throw nb::value_error( std::format( "day {} lies outside the years 0000 to 9999", days ).c_str() );
    }
    const double whole = std::floor( days );
    const auto day = static_cast< std::int64_t >( whole );
    const double fraction = days - whole;
    if ( scale == Scale::UTC )
    {
        const auto dat = epoch_impl::leap_seconds().tai_minus_utc( day );
        const double length = utc_day_length( day );
        const tf::Duration start = tf::Duration::from_seconds( day * 86'400 + *dat );
        return valid( checked(
            PyEpoch{ .scale = scale, .offset = start + tf::Duration::nearest( fraction * length ).value() } ) );
    }
    return valid( checked(
        PyEpoch{ .scale = scale,
                 .offset = tf::Duration::from_days( day ) + tf::Duration::nearest( fraction * 86'400.0 ).value() } ) );
}

// TAI - UTC at 2000-01-01, the seconds between the two scales' origins.
tf::Duration utc_origin()
{
    return tf::Duration::from_seconds( *epoch_impl::leap_seconds().tai_minus_utc( 0 ) );
}

double seconds_of( const PyEpoch& e )
{
    return ( e.scale == Scale::UTC ? e.offset - utc_origin() : e.offset ).to_seconds();
}

PyEpoch from_seconds( double seconds, Scale scale )
{
    const tf::Duration origin = scale == Scale::UTC ? utc_origin() : tf::Duration{};
    return valid( shifted( PyEpoch{ .scale = scale, .offset = origin }, seconds ) );
}

int field( nb::handle d, const char* name )
{
    return nb::cast< int >( d.attr( name ) );
}

// A datetime: an aware one an instant, UTC's; a naive one's fields read in `scale`.
PyEpoch from_datetime( nb::handle d, Scale scale )
{
    const nb::module_ datetime = nb::module_::import_( "datetime" );
    if ( PyObject_IsInstance( d.ptr(), datetime.attr( "datetime" ).ptr() ) != 1 )
    {
        PyErr_Clear();
        throw nb::type_error( "from_datetime: a datetime.datetime is expected" );
    }
    nb::object fields_of = nb::borrow( d );
    if ( !d.attr( "utcoffset" )().is_none() )
    {
        if ( scale != Scale::UTC )
        {
            throw nb::value_error(
                "from_datetime: a datetime with a time zone is an instant in UTC; leave `scale` out, and convert "
                "the epoch with to()" );
        }
        fields_of = d.attr( "astimezone" )( datetime.attr( "timezone" ).attr( "utc" ) );
    }
    const tf::DateTime f{ .date = { .year = field( fields_of, "year" ),
                                    .month = field( fields_of, "month" ),
                                    .day = field( fields_of, "day" ) },
                          .time = { .hour = field( fields_of, "hour" ),
                                    .minute = field( fields_of, "minute" ),
                                    .second = field( fields_of, "second" ),
                                    .attoseconds =
                                        std::int64_t{ field( fields_of, "microsecond" ) } * 1'000'000'000'000 } };
    if ( scale == Scale::UTC )
    {
        const auto tai = tf::utc_to_tai( f, epoch_impl::leap_seconds() );
        if ( !tai )
        {
            throw nb::value_error( std::format( "from_datetime: {}", tf::describe( tai.error() ) ).c_str() );
        }
        return PyEpoch{ .scale = scale, .offset = tai->offset() };
    }
    return valid( checked( PyEpoch{ .scale = scale, .offset = tf::detail::calendar_offset( f ) } ) );
}

// The instant as an aware datetime in UTC, rounded to the microsecond (ties to the later).
nb::object to_datetime( const PyEpoch& e )
{
    PyEpoch utc = in_scale( e, Scale::UTC );
    utc.offset = tf::detail::round_to_digits( utc.offset, 6 );
    const tf::DateTime f = fields( valid( checked( utc ) ) );
    if ( f.time.second > 59 )
    {
        throw nb::value_error(
            std::format( "{} is inside a leap second, which a datetime cannot hold", epoch_text( utc ) ).c_str() );
    }
    const nb::module_ datetime = nb::module_::import_( "datetime" );
    return datetime.attr( "datetime" )(
        f.date.year, f.date.month, f.date.day, f.time.hour, f.time.minute, f.time.second,
        f.time.attoseconds / 1'000'000'000'000, datetime.attr( "timezone" ).attr( "utc" ) );
}

std::int64_t hash_of( const PyEpoch& e )
{
    const tf::Duration tdb = tdb_offset( e );
    const std::size_t a = std::hash< std::int64_t >{}( tdb.seconds() );
    const std::size_t b = std::hash< std::int64_t >{}( tdb.attoseconds() );
    return static_cast< std::int64_t >( a ^ ( b + 0x9e3779b97f4a7c15ULL + ( a << 6U ) + ( a >> 2U ) ) );
}

} // namespace

void bind_time( nb::module_& m )
{
    nb::class_< PyEpoch > c(
        m, "Epoch",
        "An instant, held exactly (attoseconds) in the time scale it was written in: UTC, TAI, TT, TDB or GPS.\n\n"
        "From text, a calendar date or days from 2000-01-01T00:00:00 of the scale, then the scale:\n"
        "'2026-03-01T12:00:00 UTC', '2026-060T12:00:00 TT', '9556.5 TDB'; '2026-03-01T12:00:00Z' is UTC's too, and "
        "a space may stand in the T's place. Seconds are added and subtracted "
        "(floats), two epochs subtracted (seconds) and compared; to() gives the instant in another scale. "
        "Where a function takes an epoch it takes one of any scale, or its text." );
    c.def(
         "__init__", []( PyEpoch* self, std::string_view text )
         { new ( self ) PyEpoch{ valid( parse_epoch_text( text ) ) }; }, "text"_a )
        .def(
            "__init__", []( PyEpoch* self, const PyEpoch& epoch ) { new ( self ) PyEpoch{ epoch }; }, "epoch"_a,
            "The same epoch (so that Epoch( x ) takes an epoch or its text)." )
        .def(
            "__init__",
            []( PyEpoch* self, nb::handle value )
            {
                const nb::module_ datetime = nb::module_::import_( "datetime" );
                if ( !nb::isinstance( value, datetime.attr( "datetime" ) ) )
                {
                    throw nb::next_overload();
                }
                if ( value.attr( "utcoffset" )().is_none() )
                {
                    throw nb::value_error(
                        "a datetime without a time zone names no instant: give it one (datetime.timezone.utc), or "
                        "say what scale its fields are in, Epoch.from_datetime( value, scale )" );
                }
                new ( self ) PyEpoch{ from_datetime( value, Scale::UTC ) };
            },
            "value"_a, nb::sig( "def __init__(self, value: datetime.datetime) -> None" ),
            "The instant of a datetime.datetime with a time zone, in UTC." )
        .def_static(
            "from_seconds",
            []( double seconds, std::string_view scale ) { return from_seconds( seconds, scale_arg( scale ) ); },
            "seconds"_a, "scale"_a, "The epoch `seconds` [s] after 2000-01-01T00:00:00 of `scale`." )
        .def_static(
            "from_mjd", []( double mjd, std::string_view scale )
            { return from_days( mjd - 51'544.0, scale_arg( scale ) ); }, "mjd"_a, "scale"_a,
            "The epoch of a modified Julian date in `scale` (a float's resolves about a microsecond; in UTC the day's "
            "fraction is of that day's length)." )
        .def_static(
            "from_jd",
            []( double jd, std::string_view scale )
            {
                // The whole days first, so that the fraction keeps its digits.
                const double whole = std::floor( jd - 0.5 );
                return from_days( ( whole - 2'451'544.0 ) + ( jd - 0.5 - whole ), scale_arg( scale ) );
            },
            "jd"_a, "scale"_a, "The epoch of a Julian date in `scale` (a float's resolves about 40 microseconds)." )
        .def_static(
            "from_datetime", []( nb::handle value, std::string_view scale )
            { return from_datetime( value, scale_arg( scale ) ); }, "value"_a, "scale"_a = "UTC",
            nb::sig( "def from_datetime(value: datetime.datetime, scale: str = 'UTC') -> lunorbit._lunorbit.Epoch" ),
            "The epoch of a datetime.datetime: one with a time zone is an instant (UTC's); the fields of one without "
            "are read in `scale`." )
        .def_prop_ro(
            "scale", []( const PyEpoch& e ) { return scale_name( e.scale ); },
            "The time scale's name: 'UTC', 'TAI', 'TT', 'TDB' or 'GPS'." )
        .def(
            "to", []( const PyEpoch& e, std::string_view scale )
            { return valid( checked( in_scale( e, scale_arg( scale ) ) ) ); }, "scale"_a,
            "The same instant in another scale: exact between UTC, TAI, TT and GPS; to TDB by the series the engine "
            "uses (about 10 microseconds, spec 0011 (2)) and from TDB by its inverse, so there and back is the same "
            "epoch." )
        .def(
            "utc", []( const PyEpoch& e ) { return valid( checked( in_scale( e, Scale::UTC ) ) ); },
            "The instant in UTC." )
        .def(
            "tai", []( const PyEpoch& e ) { return in_scale( e, Scale::TAI ); }, "The instant in TAI." )
        .def(
            "tt", []( const PyEpoch& e ) { return in_scale( e, Scale::TT ); }, "The instant in TT." )
        .def(
            "tdb", []( const PyEpoch& e ) { return in_scale( e, Scale::TDB ); }, "The instant in TDB." )
        .def(
            "gps", []( const PyEpoch& e ) { return in_scale( e, Scale::GPS ); }, "The instant in GPS time." )
        .def(
            "__add__", []( const PyEpoch& e, double seconds ) { return valid( shifted( e, seconds ) ); }, "seconds"_a,
            nb::is_operator(), "The epoch `seconds` later, in the same scale." )
        .def(
            "__radd__", []( const PyEpoch& e, double seconds ) { return valid( shifted( e, seconds ) ); }, "seconds"_a,
            nb::is_operator() )
        .def(
            "__sub__", []( const PyEpoch& a, const PyEpoch& b )
            { return ( a.offset - in_scale( b, a.scale ).offset ).to_seconds(); }, "other"_a, nb::is_operator(),
            "The seconds from `other` to this epoch, in this epoch's scale." )
        .def(
            "__sub__", []( const PyEpoch& e, double seconds ) { return valid( shifted( e, -seconds ) ); }, "seconds"_a,
            nb::is_operator(), "The epoch `seconds` earlier, in the same scale." )
        .def(
            "__eq__", []( const PyEpoch& a, const PyEpoch& b ) { return std::is_eq( compare( a, b ) ); },
            nb::is_operator(),
            "The same instant: of one scale exactly; of two exactly on TAI, or in TDB where one of them is TDB's." )
        .def(
            "__lt__", []( const PyEpoch& a, const PyEpoch& b ) { return std::is_lt( compare( a, b ) ); },
            nb::is_operator() )
        .def(
            "__le__", []( const PyEpoch& a, const PyEpoch& b ) { return std::is_lteq( compare( a, b ) ); },
            nb::is_operator() )
        .def(
            "__gt__", []( const PyEpoch& a, const PyEpoch& b ) { return std::is_gt( compare( a, b ) ); },
            nb::is_operator() )
        .def(
            "__ge__", []( const PyEpoch& a, const PyEpoch& b ) { return std::is_gteq( compare( a, b ) ); },
            nb::is_operator() )
        .def( "__hash__", &hash_of )
        .def( "__str__", []( const PyEpoch& e ) { return epoch_text( e ); } )
        .def( "__repr__", []( const PyEpoch& e ) { return std::format( "Epoch('{}')", epoch_text( e ) ); } )
        .def(
            "text", []( const PyEpoch& e, int digits ) { return epoch_text( e, digits ); }, "digits"_a = 3,
            "The text with `digits` decimals of a second (0 to 18), rounded, ties to the later; str() is exact." )
        .def_prop_ro(
            "year", []( const PyEpoch& e ) { return fields( e ).date.year; }, "The calendar year." )
        .def_prop_ro(
            "month", []( const PyEpoch& e ) { return fields( e ).date.month; }, "The month, 1 to 12." )
        .def_prop_ro(
            "day", []( const PyEpoch& e ) { return fields( e ).date.day; }, "The day of the month." )
        .def_prop_ro(
            "day_of_year", []( const PyEpoch& e ) { return tf::day_of_year( fields( e ).date ); },
            "The day of the year, from 1." )
        .def_prop_ro(
            "hour", []( const PyEpoch& e ) { return fields( e ).time.hour; }, "The hour, 0 to 23." )
        .def_prop_ro(
            "minute", []( const PyEpoch& e ) { return fields( e ).time.minute; }, "The minute, 0 to 59." )
        .def_prop_ro(
            "second",
            []( const PyEpoch& e )
            {
                const tf::TimeOfDay t = fields( e ).time;
                return static_cast< double >( t.second ) + static_cast< double >( t.attoseconds ) / 1e18;
            },
            "The second with its fraction [s]: below 60, below 61 inside a leap second of UTC." )
        .def_prop_ro(
            "seconds", &seconds_of,
            "Seconds from 2000-01-01T00:00:00 of the scale [s] (UTC: the seconds that passed since then)." )
        .def_prop_ro(
            "days", &days_of,
            "Days from 2000-01-01T00:00:00 of the scale (UTC: the day's number and the fraction of that day's "
            "length)." )
        .def_prop_ro(
            "mjd", []( const PyEpoch& e ) { return days_of( e ) + 51'544.0; },
            "The modified Julian date in the scale." )
        .def_prop_ro(
            "jd", []( const PyEpoch& e ) { return days_of( e ) + 2'451'544.5; }, "The Julian date in the scale." )
        .def(
            "datetime", &to_datetime, nb::sig( "def datetime(self) -> datetime.datetime" ),
            "The instant as a datetime.datetime in UTC (with its time zone), rounded to the microsecond; inside a "
            "leap second a ValueError." )
        .def( "__copy__", []( const PyEpoch& e ) { return e; } )
        .def(
            "__deepcopy__", []( const PyEpoch& e, const nb::handle& /*memo*/ ) { return e; }, "memo"_a )
        .def(
            "__getstate__", []( const PyEpoch& e )
            { return std::tuple{ std::string{ scale_name( e.scale ) }, e.offset.seconds(), e.offset.attoseconds() }; } )
        .def(
            "__setstate__",
            []( PyEpoch& e, const std::tuple< std::string, std::int64_t, std::int64_t >& state )
            {
                const auto& [scale, seconds, attoseconds] = state;
                new ( &e ) PyEpoch{ valid( checked(
                    PyEpoch{ .scale = scale_arg( scale ),
                             .offset = tf::Duration::from_parts( seconds, attoseconds ) } ) ) };
            } );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_time( nb::module_& m )
{
    lunorbit_unity_id::bind_time( m );
}

} // namespace lunorbit_python
