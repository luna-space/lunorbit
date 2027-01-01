// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Earth orientation on the host (spec 0011), tier H: the IAU 2006/2000A series of the CIP coordinates from the
// IERS tables 5.2a, 5.2b and 5.2d, TDB - TT (USNO Circular 179 eq. 2.6), the IERS finals2000A EOP with 4-point
// Lagrange interpolation, and the build of the tier-K table (earth_orientation.hpp).
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/utc.hpp"

namespace lunorbit::time_frames
{

inline constexpr std::size_t fundamental_arguments = 14; // l, l', F, D, Om, L_Me ... L_Ne, p_A

// One term of an IERS series: (a_s sin ARG + a_c cos ARG) t^j [µas], ARG = sum_k n_k F_k.
struct CipTerm
{
    double sine{ 0.0 };
    double cosine{ 0.0 };
    std::array< std::int8_t, fundamental_arguments > multipliers{};
};

// One of the tables 5.2a (X), 5.2b (Y), 5.2d (s + XY/2): polynomial [µas] and terms by power of t.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct CipTable
{
    std::array< double, 6 > polynomial{};
    std::array< std::vector< CipTerm >, 5 > terms{};
};

struct CipSeries
{
    CipTable x{};
    CipTable y{};
    CipTable s_xy2{}; // s + XY/2
};
// NOLINTEND(readability-redundant-member-init)

struct CipValues
{
    double x{ 0.0 }; // rad
    double y{ 0.0 };
    double s{ 0.0 };
};

namespace detail::earth_orientation_host
{

inline constexpr double arcsec = pi / 648000.0;
inline constexpr double microarcsec = arcsec * 1e-6;
inline constexpr double turn_arcsec = 1296000.0;

inline Error error( std::string message )
{
    return Error{ .component = "time_frames.earth_orientation", .message = std::move( message ) };
}

inline bool parse_double( std::string_view text, double& out )
{
    while ( !text.empty() && text.front() == ' ' )
    {
        text.remove_prefix( 1 );
    }
    while ( !text.empty() && text.back() == ' ' )
    {
        text.remove_suffix( 1 );
    }
    if ( text.starts_with( '+' ) )
    {
        text.remove_prefix( 1 );
    }
    const auto r = std::from_chars( text.data(), text.data() + text.size(), out );
    return r.ec == std::errc{} && r.ptr == text.data() + text.size() && !text.empty();
}

// Whitespace-separated fields of a line.
inline std::vector< std::string_view > fields( std::string_view line )
{
    std::vector< std::string_view > out;
    std::size_t i = 0;
    while ( i < line.size() )
    {
        while ( i < line.size() && ( line[i] == ' ' || line[i] == '\t' || line[i] == '\r' ) )
        {
            ++i;
        }
        const std::size_t start = i;
        while ( i < line.size() && line[i] != ' ' && line[i] != '\t' && line[i] != '\r' )
        {
            ++i;
        }
        if ( i > start )
        {
            out.push_back( line.substr( start, i - start ) );
        }
    }
    return out;
}

// The power of t named by a field ("t" -> 1, "t^k" -> k), or -1 if the field is not one.
inline int power_of_t( std::string_view f )
{
    if ( f == "t" )
    {
        return 1;
    }
    if ( f.size() == 3 && f.starts_with( "t^" ) && f[2] >= '0' && f[2] <= '9' )
    {
        return f[2] - '0';
    }
    return -1;
}

// "- 16617. + 2004191898. t - 429782.9 t^2 ..." -> coefficients by power.
inline bool parse_polynomial( std::string_view line, std::array< double, 6 >& out )
{
    out = {};
    const auto f = fields( line );
    double sign = 1.0;
    for ( std::size_t i = 0; i < f.size(); ++i )
    {
        if ( f[i] == "+" || f[i] == "-" )
        {
            sign = f[i] == "-" ? -1.0 : 1.0;
            continue;
        }
        double value = 0.0;
        if ( !parse_double( f[i], value ) )
        {
            return false;
        }
        int power = 0;
        if ( i + 1 < f.size() && power_of_t( f[i + 1] ) >= 0 )
        {
            power = power_of_t( f[++i] );
        }
        if ( std::cmp_greater_equal( power, out.size() ) )
        {
            return false;
        }
        out[static_cast< std::size_t >( power )] = sign * value;
        sign = 1.0;
    }
    return true;
}

// "j = 2  Number of terms = 36" -> power and count.
inline bool parse_block_header( const std::vector< std::string_view >& f, std::size_t& power, std::size_t& count )
{
    double j = 0.0;
    double n = 0.0;
    if ( f.size() < 7 || f[0] != "j" || f[1] != "=" || !parse_double( f[2], j ) || !parse_double( f.back(), n ) ||
         j < 0.0 || j > 4.0 || n < 0.0 )
    {
        return false;
    }
    power = static_cast< std::size_t >( j );
    count = static_cast< std::size_t >( n );
    return true;
}

// "i  a_s  a_c  n_1 ... n_14" -> a term.
inline bool parse_term( const std::vector< std::string_view >& f, CipTerm& term )
{
    if ( f.size() != 3 + fundamental_arguments || !parse_double( f[1], term.sine ) ||
         !parse_double( f[2], term.cosine ) )
    {
        return false;
    }
    for ( std::size_t k = 0; k < fundamental_arguments; ++k )
    {
        double m = 0.0;
        if ( !parse_double( f[3 + k], m ) || m != std::floor( m ) || std::abs( m ) >= 128.0 )
        {
            return false;
        }
        term.multipliers[k] = static_cast< std::int8_t >( m );
    }
    return true;
}

inline std::expected< CipTable, Error > read_cip_table( const std::filesystem::path& file )
{
    std::ifstream in( file );
    if ( !in )
    {
        return std::unexpected{ error( std::format( "cannot open '{}'", file.string() ) ) };
    }
    const auto bad = [&]( std::size_t line_number, std::string_view what )
    { return std::unexpected{ error( std::format( "{}:{}: bad {}", file.string(), line_number, what ) ) }; };
    CipTable t;
    std::string line;
    bool polynomial_next = false;
    bool have_polynomial = false;
    std::size_t power = 0;
    std::size_t line_number = 0;
    std::array< std::size_t, 5 > declared{};
    while ( std::getline( in, line ) )
    {
        ++line_number;
        const std::string_view l{ line };
        const auto f = fields( l );
        if ( l.contains( "Polynomial part" ) || f.empty() )
        {
            polynomial_next = polynomial_next || !f.empty();
            continue;
        }
        if ( polynomial_next )
        {
            if ( !parse_polynomial( l, t.polynomial ) )
            {
                return bad( line_number, "polynomial" );
            }
            polynomial_next = false;
            have_polynomial = true;
        }
        else if ( f[0] == "j" )
        {
            std::size_t count = 0;
            if ( !parse_block_header( f, power, count ) )
            {
                return bad( line_number, "block header" );
            }
            declared[power] = count;
        }
        else if ( f.size() == 3 + fundamental_arguments && declared[power] > 0 )
        {
            CipTerm term;
            if ( !parse_term( f, term ) )
            {
                return bad( line_number, "term" );
            }
            t.terms[power].push_back( term );
        }
    }
    if ( !have_polynomial )
    {
        return std::unexpected{ error( std::format( "{}: no polynomial part", file.string() ) ) };
    }
    for ( std::size_t j = 0; j < declared.size(); ++j )
    {
        if ( t.terms[j].size() != declared[j] )
        {
            return std::unexpected{ error(
                std::format(
                    "{}: {} terms of power {} read, {} declared", file.string(), t.terms[j].size(), j,
                    declared[j] ) ) };
        }
    }
    return t;
}

// Spec 0011 (8): the 14 fundamental arguments [rad] at t TT centuries.
inline std::array< double, fundamental_arguments > arguments( double t )
{
    const auto delaunay = [&]( std::size_t k )
    {
        const auto& c = delaunay_polynomials[k];
        const double as = c[0] * 3600.0 + t * ( c[1] + t * ( c[2] + t * ( c[3] + t * c[4] ) ) );
        return std::fmod( as, turn_arcsec ) * arcsec;
    };
    return { delaunay( 0 ),
             delaunay( 1 ),
             delaunay( 2 ),
             delaunay( 3 ),
             delaunay( 4 ),
             std::fmod( 4.402608842 + 2608.7903141574 * t, 2.0 * pi ),
             std::fmod( 3.176146697 + 1021.3285546211 * t, 2.0 * pi ),
             std::fmod( 1.753470314 + 628.3075849991 * t, 2.0 * pi ),
             std::fmod( 6.203480913 + 334.0612426700 * t, 2.0 * pi ),
             std::fmod( 0.599546497 + 52.9690962641 * t, 2.0 * pi ),
             std::fmod( 0.874016757 + 21.3299104960 * t, 2.0 * pi ),
             std::fmod( 5.481293872 + 7.4781598567 * t, 2.0 * pi ),
             std::fmod( 5.311886287 + 3.8133035638 * t, 2.0 * pi ),
             ( 0.02438175 + 0.00000538691 * t ) * t };
}

// Spec 0011 (7) for one table [µas]: the terms from the smallest amplitude (the end of each block) upwards.
inline double evaluate( const CipTable& table, double t, const std::array< double, fundamental_arguments >& f )
{
    double tj = 1.0;
    double periodic = 0.0;
    for ( const std::vector< CipTerm >& block : table.terms )
    {
        double sum = 0.0;
        for ( const CipTerm& term : std::views::reverse( block ) )
        {
            double arg = 0.0;
            for ( std::size_t k = 0; k < fundamental_arguments; ++k )
            {
                if ( term.multipliers[k] != 0 )
                {
                    arg += static_cast< double >( term.multipliers[k] ) * f[k];
                }
            }
            sum += term.sine * std::sin( arg ) + term.cosine * std::cos( arg );
        }
        periodic += sum * tj;
        tj *= t;
    }
    const std::array< double, 6 >& p = table.polynomial;
    const double polynomial = p[0] + t * ( p[1] + t * ( p[2] + t * ( p[3] + t * ( p[4] + t * p[5] ) ) ) );
    return polynomial + periodic;
}

// EOP row fields, spec 0011 "EOP".
inline bool field( std::string_view line, std::size_t first, std::size_t last, double& out )
{
    if ( line.size() < last )
    {
        return false;
    }
    return parse_double( line.substr( first - 1, last - first + 1 ), out );
}

} // namespace detail::earth_orientation_host

// The three IERS tables (spec 0011 "The CIO-based transformation").
[[nodiscard]] inline std::expected< CipSeries, Error > read_cip_series(
    const std::filesystem::path& tab5_2a, const std::filesystem::path& tab5_2b, const std::filesystem::path& tab5_2d )
{
    using detail::earth_orientation_host::read_cip_table;
    auto x = read_cip_table( tab5_2a );
    if ( !x )
    {
        return std::unexpected{ x.error() };
    }
    auto y = read_cip_table( tab5_2b );
    if ( !y )
    {
        return std::unexpected{ y.error() };
    }
    auto s = read_cip_table( tab5_2d );
    if ( !s )
    {
        return std::unexpected{ s.error() };
    }
    return CipSeries{ .x = std::move( *x ), .y = std::move( *y ), .s_xy2 = std::move( *s ) };
}

// The 14 fundamental arguments at t TT centuries since J2000.0 [rad] (spec 0011 (8)).
[[nodiscard]] inline std::array< double, fundamental_arguments > nutation_arguments( double t )
{
    return detail::earth_orientation_host::arguments( t );
}

// X, Y and s [rad] at t TT centuries since J2000.0 (spec 0011 (7)), without the EOP offsets.
[[nodiscard]] inline CipValues cip_xys( const CipSeries& series, double t )
{
    using namespace detail::earth_orientation_host;
    const auto f = arguments( t );
    const double x = evaluate( series.x, t, f ) * microarcsec;
    const double y = evaluate( series.y, t, f ) * microarcsec;
    const double s = evaluate( series.s_xy2, t, f ) * microarcsec - 0.5 * x * y;
    return { .x = x, .y = y, .s = s };
}

// Spec 0011 (2): TDB - TT [s] at t TT centuries since J2000.0 (USNO Circular 179 eq. 2.6, about 10 µs).
[[nodiscard]] inline double tdb_minus_tt_series( double t )
{
    return 0.001657 * std::sin( 628.3076 * t + 6.2401 ) + 0.000022 * std::sin( 575.3385 * t + 4.2970 ) +
           0.000014 * std::sin( 1256.6152 * t + 6.1969 ) + 0.000005 * std::sin( 606.9777 * t + 4.0212 ) +
           0.000005 * std::sin( 52.9691 * t + 0.4444 ) + 0.000002 * std::sin( 21.3299 * t + 5.5431 ) +
           0.000010 * t * std::sin( 628.3076 * t + 4.2490 );
}

// Julian centuries since J2000.0 of an epoch in its own scale (spec 0011 (1)).
template< TimeScale S >
[[nodiscard]] double julian_centuries( const Epoch< S >& e )
{
    const SplitSeconds d = e.offset().split();
    return ( ( d.whole - 43200.0 ) + d.fraction ) / ( 36525.0 * 86400.0 );
}

// TDB -> TT and TT -> TDB with eq. (2) (spec 0011 "Time scales"; nearest attosecond).
[[nodiscard]] inline Epoch< TimeScale::TT > tt_from_tdb( const Epoch< TimeScale::TDB >& tdb )
{
    const double q = tdb_minus_tt_series( julian_centuries( tdb ) );
    return Epoch< TimeScale::TT >::from_offset( tdb.offset() - Duration::nearest( q ).value() );
}

[[nodiscard]] inline Epoch< TimeScale::TDB > tdb_from_tt( const Epoch< TimeScale::TT >& tt )
{
    const double q = tdb_minus_tt_series( julian_centuries( tt ) );
    return Epoch< TimeScale::TDB >::from_offset( tt.offset() + Duration::nearest( q ).value() );
}

// One day of the IERS finals2000A file (Bulletin A block): pole [arcsec], UT1 - UTC [s], dX, dY [mas].
struct EopRow
{
    double mjd{ 0.0 };
    double xp{ 0.0 };
    double yp{ 0.0 };
    double ut1_minus_utc{ 0.0 };
    double dx{ 0.0 };
    double dy{ 0.0 };
    bool predicted{ false }; // the UT1 flag is 'P'
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct EopTable
{
    std::string file{};
    std::vector< EopRow > rows{}; // consecutive days
};
// NOLINTEND(readability-redundant-member-init)

// The EOP at an epoch: UT1 - TAI [s] and the pole and celestial pole offsets [rad].
struct EopValues
{
    double ut1_minus_tai{ 0.0 };
    double xp{ 0.0 };
    double yp{ 0.0 };
    double dx{ 0.0 };
    double dy{ 0.0 };
};

[[nodiscard]] inline std::expected< EopTable, Error > read_finals2000a( const std::filesystem::path& file )
{
    using namespace detail::earth_orientation_host;
    std::ifstream in( file );
    if ( !in )
    {
        return std::unexpected{ error( std::format( "cannot open '{}'", file.string() ) ) };
    }
    EopTable t{ .file = file.string() };
    std::string line;
    std::size_t line_number = 0;
    while ( std::getline( in, line ) )
    {
        ++line_number;
        const std::string_view l{ line };
        EopRow r;
        if ( !field( l, 8, 15, r.mjd ) )
        {
            continue; // blank or header line
        }
        if ( !field( l, 19, 27, r.xp ) || !field( l, 38, 46, r.yp ) || !field( l, 59, 68, r.ut1_minus_utc ) )
        {
            continue; // a day without values (beyond the predictions)
        }
        if ( !field( l, 98, 106, r.dx ) )
        {
            r.dx = 0.0;
        }
        if ( !field( l, 117, 125, r.dy ) )
        {
            r.dy = 0.0;
        }
        r.predicted = l.size() >= 58 && l[57] == 'P';
        if ( !t.rows.empty() && r.mjd != t.rows.back().mjd + 1.0 )
        {
            return std::unexpected{ error(
                std::format( "{}:{}: MJD {} does not follow {}", t.file, line_number, r.mjd, t.rows.back().mjd ) ) };
        }
        t.rows.push_back( r );
    }
    if ( t.rows.size() < 4 )
    {
        return std::unexpected{ error( std::format( "{}: fewer than 4 EOP rows", t.file ) ) };
    }
    return t;
}

// Spec 0011 "EOP": 4-point Lagrange interpolation (as the IERS routine interp) at the TAI epoch, on UT1 - TAI.
[[nodiscard]] inline std::expected< EopValues, Error > eop_at(
    const EopTable& table, const Epoch< TimeScale::TAI >& tai, const LeapSecondTable& leap_seconds )
{
    using namespace detail::earth_orientation_host;
    constexpr double mjd_2000 = 51544.0;
    const SplitSeconds d = tai.offset().split();
    const double day_tai = std::floor( d.whole / 86400.0 );
    const auto dat = leap_seconds.tai_minus_utc( static_cast< std::int64_t >( day_tai ) );
    if ( !dat )
    {
        return std::unexpected{ error( describe( dat.error() ) ) };
    }
    // MJD (UTC) of the epoch: exact but within the one second of a leap second.
    const double x =
        mjd_2000 + day_tai + ( ( d.whole - day_tai * 86400.0 - static_cast< double >( *dat ) ) + d.fraction ) / 86400.0;
    const std::vector< EopRow >& rows = table.rows;
    const double first = rows.front().mjd;
    const auto k = static_cast< std::ptrdiff_t >( std::floor( x - first ) );
    if ( k < 1 || k + 2 >= static_cast< std::ptrdiff_t >( rows.size() ) )
    {
        return std::unexpected{ Error{ .component = "time_frames.earth_orientation",
                                       .message = std::format(
                                           "{}: MJD {:.6f} (UTC) outside the EOP rows {} to {} with two rows of margin",
                                           describe( TimeError::OutsideEopTable ), x, first, rows.back().mjd ) } };
    }
    std::array< double, 4 > w{};
    std::array< double, 4 > ut1_tai{};
    for ( std::size_t i = 0; i < 4; ++i )
    {
        const EopRow& r = rows[static_cast< std::size_t >( k - 1 ) + i];
        double wi = 1.0;
        for ( std::size_t j = 0; j < 4; ++j )
        {
            if ( j != i )
            {
                const double xj = rows[static_cast< std::size_t >( k - 1 ) + j].mjd;
                wi *= ( x - xj ) / ( r.mjd - xj );
            }
        }
        w[i] = wi;
        const auto dat_row = leap_seconds.tai_minus_utc( static_cast< std::int64_t >( r.mjd - mjd_2000 ) );
        if ( !dat_row )
        {
            return std::unexpected{ error( describe( dat_row.error() ) ) };
        }
        ut1_tai[i] = r.ut1_minus_utc - static_cast< double >( *dat_row );
    }
    EopValues v;
    for ( std::size_t i = 0; i < 4; ++i )
    {
        const EopRow& r = rows[static_cast< std::size_t >( k - 1 ) + i];
        v.ut1_minus_tai += w[i] * ut1_tai[i];
        v.xp += w[i] * r.xp;
        v.yp += w[i] * r.yp;
        v.dx += w[i] * r.dx;
        v.dy += w[i] * r.dy;
    }
    v.xp *= arcsec;
    v.yp *= arcsec;
    v.dx *= arcsec * 1e-3;
    v.dy *= arcsec * 1e-3;
    return v;
}

// The seven quantities of the table evaluated directly at a TDB epoch (spec 0011, "The table").
[[nodiscard]] inline std::expected< EarthOrientationValues< double >, Error > earth_orientation_direct(
    const CipSeries& series, const EopTable& eop, const LeapSecondTable& leap_seconds,
    const Epoch< TimeScale::TDB >& tdb )
{
    const double q = tdb_minus_tt_series( julian_centuries( tdb ) );
    const Duration tdb_minus_tt = Duration::nearest( q ).value();
    const auto tai =
        Epoch< TimeScale::TAI >::from_offset( tdb.offset() - tdb_minus_tt - Duration::from_milliseconds( 32184 ) );
    const double t = julian_centuries( Epoch< TimeScale::TT >::from_offset( tdb.offset() - tdb_minus_tt ) );
    const CipValues c = cip_xys( series, t );
    const auto e = eop_at( eop, tai, leap_seconds );
    if ( !e )
    {
        return std::unexpected{ e.error() };
    }
    return EarthOrientationValues< double >{ .x = c.x + e->dx,
                                             .y = c.y + e->dy,
                                             .s = c.s,
                                             .ut1_minus_tdb = e->ut1_minus_tai - 32.184 - q,
                                             .xp = e->xp,
                                             .yp = e->yp,
                                             .tdb_minus_tt = q };
}

struct EarthOrientationOptions
{
    std::int64_t interval{ 86400 }; // seconds
    std::size_t degree{ 12 };
};

// Owns the coefficients of a table; view() is the tier-K EarthOrientationTable.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct EarthOrientation
{
    Epoch< TimeScale::TDB > start{};
    std::int64_t interval{ 86400 };
    std::size_t degree{ 0 };
    std::size_t count{ 0 };
    std::vector< double > coefficients{};

    [[nodiscard]] EarthOrientationTable view() const
    {
        return { .start = start, .interval = interval, .degree = degree, .count = count, .coefficients = coefficients };
    }
};
// NOLINTEND(readability-redundant-member-init)

// The TDB epoch of 0h UTC of the UTC day that contains (or ends just before) a TDB epoch: the EOP rows are at 0h
// UTC, so intervals starting there put the joins of the Lagrange pieces on interval boundaries (spec 0011).
[[nodiscard]] inline std::expected< Epoch< TimeScale::TDB >, Error > utc_midnight_at_or_before(
    const Epoch< TimeScale::TDB >& tdb, const LeapSecondTable& leap_seconds )
{
    using detail::earth_orientation_host::error;
    const auto tt_minus_tai = Duration::from_milliseconds( 32184 );
    const auto tai_of = []( const Epoch< TimeScale::TDB >& e, const Duration& tt_minus_tai_ )
    {
        const double q = tdb_minus_tt_series( julian_centuries( e ) );
        return e.offset() - Duration::nearest( q ).value() - tt_minus_tai_;
    };
    const Duration tai = tai_of( tdb, tt_minus_tai );
    const auto day_tai = static_cast< std::int64_t >( std::floor( tai.split().whole / 86400.0 ) );
    for ( std::int64_t day = day_tai + 1; day >= day_tai - 1; --day )
    {
        const auto dat = leap_seconds.tai_minus_utc( day );
        if ( !dat )
        {
            return std::unexpected{ error( describe( dat.error() ) ) };
        }
        const Duration midnight_tai = Duration::from_days( day ) + Duration::from_seconds( *dat );
        if ( !( tai < midnight_tai ) )
        {
            // TDB of that instant: TAI + 32.184 s + (TDB - TT), with TDB - TT at the (nearly equal) TDB epoch.
            const Duration tt = midnight_tai + tt_minus_tai;
            const double q = tdb_minus_tt_series( julian_centuries( Epoch< TimeScale::TT >::from_offset( tt ) ) );
            return Epoch< TimeScale::TDB >::from_offset( tt + Duration::nearest( q ).value() );
        }
    }
    return std::unexpected{ error( "no UTC midnight found" ) };
}

// Spec 0011 "The table": Chebyshev series of degree options.degree per interval, fitted at the Chebyshev nodes,
// from the 0h UTC at or before `start` (utc_midnight_at_or_before) until at least `end`.
[[nodiscard]] inline std::expected< EarthOrientation, Error > build_earth_orientation(
    const CipSeries& series, const EopTable& eop, const LeapSecondTable& leap_seconds,
    const Epoch< TimeScale::TDB >& requested_start, const Epoch< TimeScale::TDB >& end,
    const EarthOrientationOptions& options = {} )
{
    using detail::earth_orientation_host::error;
    if ( !( requested_start < end ) || options.interval <= 0 || options.degree == 0 )
    {
        return std::unexpected{ error( "empty span, or a non-positive interval or degree" ) };
    }
    const auto aligned = utc_midnight_at_or_before( requested_start, leap_seconds );
    if ( !aligned )
    {
        return std::unexpected{ aligned.error() };
    }
    const Epoch< TimeScale::TDB > start = *aligned;
    const double length = ( end - start ).to_seconds();
    const auto h = static_cast< double >( options.interval );
    const auto count = static_cast< std::size_t >( std::ceil( length / h ) );
    const std::size_t n = options.degree + 1;
    EarthOrientation out{ .start = start, .interval = options.interval, .degree = options.degree, .count = count };
    out.coefficients.assign( count * earth_orientation_quantities * n, 0.0 );
    std::vector< std::array< double, earth_orientation_quantities > > f( n );
    for ( std::size_t k = 0; k < count; ++k )
    {
        for ( std::size_t j = 0; j < n; ++j )
        {
            const double tau = std::cos( pi * ( static_cast< double >( j ) + 0.5 ) / static_cast< double >( n ) );
            const double seconds = ( static_cast< double >( k ) + 0.5 * ( tau + 1.0 ) ) * h;
            const auto offset = Duration::nearest( seconds );
            if ( !offset )
            {
                return std::unexpected{ error( describe( offset.error() ) ) };
            }
            const auto v = earth_orientation_direct( series, eop, leap_seconds, start + *offset );
            if ( !v )
            {
                return std::unexpected{ v.error() };
            }
            f[j] = { v->x, v->y, v->s, v->ut1_minus_tdb, v->xp, v->yp, v->tdb_minus_tt };
        }
        for ( std::size_t q = 0; q < earth_orientation_quantities; ++q )
        {
            double* c = out.coefficients.data() + ( k * earth_orientation_quantities + q ) * n;
            for ( std::size_t m = 0; m < n; ++m )
            {
                double sum = 0.0;
                for ( std::size_t j = 0; j < n; ++j )
                {
                    sum += f[j][q] * std::cos(
                                         pi * static_cast< double >( m ) * ( static_cast< double >( j ) + 0.5 ) /
                                         static_cast< double >( n ) );
                }
                c[m] = ( m == 0 ? 1.0 : 2.0 ) * sum / static_cast< double >( n );
            }
        }
    }
    return out;
}

} // namespace lunorbit::time_frames
