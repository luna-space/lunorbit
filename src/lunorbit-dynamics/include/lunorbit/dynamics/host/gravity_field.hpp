// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spherical-harmonic gravity on the host (spec 0012), tier H: the ICGEM .gfc reader and the build of the tier-K
// tables (gravity_field.hpp) for a degree, an order and an epoch.
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/gravity_field.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// One coefficient of a .gfc file (fully normalised): value at its reference epoch, and the drift per year of a
// gfct record (`dot` or `trnd` record), with the reference epoch as days since 2000-01-01.
struct GfcCoefficient
{
    double c{ 0.0 };
    double s{ 0.0 };
    double c_rate{ 0.0 }; // per year (365.25 days)
    double s_rate{ 0.0 };
    double reference_day{ 0.0 };
    bool time_variable{ false };
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct GravityFieldFile
{
    std::string file{};
    std::string model_name{};
    std::string tide_system{};
    double gm{ 0.0 };     // km^3/s^2
    double radius{ 0.0 }; // km
    std::size_t max_degree{ 0 };
    std::vector< GfcCoefficient > coefficients{}; // triangular, n <= max_degree
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::gravity_field_host
{

inline Error error( std::string message )
{
    return Error{ .component = "dynamics.gravity_field", .message = std::move( message ) };
}

inline bool number( std::string_view text, double& out )
{
    std::string t{ text };
    std::ranges::replace( t, 'D', 'E' );
    std::ranges::replace( t, 'd', 'e' );
    if ( t.starts_with( '+' ) )
    {
        t.erase( 0, 1 );
    }
    if ( t.starts_with( '.' ) || t.starts_with( "-." ) )
    {
        t.insert( t.starts_with( '-' ) ? 1 : 0, "0" ); // "-.48e-03" (ICGEM files write no leading zero)
    }
    const auto r = std::from_chars( t.data(), t.data() + t.size(), out );
    return r.ec == std::errc{} && r.ptr == t.data() + t.size() && !t.empty();
}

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

// "20041001" -> days since 2000-01-01.
inline bool reference_day( std::string_view text, double& out )
{
    if ( text.size() < 8 )
    {
        return false;
    }
    int y = 0;
    int m = 0;
    int d = 0;
    const auto p = [&]( std::size_t first, std::size_t length, int& value )
    {
        const auto r = std::from_chars( text.data() + first, text.data() + first + length, value );
        return r.ec == std::errc{} && r.ptr == text.data() + first + length;
    };
    if ( !p( 0, 4, y ) || !p( 4, 2, m ) || !p( 6, 2, d ) )
    {
        return false;
    }
    out = static_cast< double >( time_frames::days_from_civil( { .year = y, .month = m, .day = d } ) );
    return true;
}

struct Header
{
    double gm{ 0.0 };
    double radius{ 0.0 };
    double max_degree{ -1.0 };
    std::string name;
    std::string norm{ "fully_normalized" };
    std::string tide;
};

inline bool header_line( const std::vector< std::string_view >& f, Header& h )
{
    if ( f.size() < 2 )
    {
        return true;
    }
    if ( f[0] == "earth_gravity_constant" )
    {
        return number( f[1], h.gm );
    }
    if ( f[0] == "radius" )
    {
        return number( f[1], h.radius );
    }
    if ( f[0] == "max_degree" )
    {
        return number( f[1], h.max_degree );
    }
    if ( f[0] == "modelname" )
    {
        h.name = f[1];
    }
    else if ( f[0] == "norm" )
    {
        h.norm = f[1];
    }
    else if ( f[0] == "tide_system" )
    {
        h.tide = f[1];
    }
    return true;
}

// A data record: gfc, gfct, dot / trnd. Others (acos, asin) are errors.
inline std::expected< void, std::string > data_line(
    const std::vector< std::string_view >& f, GravityFieldFile& out, std::size_t& last )
{
    const std::string_view key = f[0];
    if ( key != "gfc" && key != "gfct" && key != "dot" && key != "trnd" )
    {
        return std::unexpected{ std::format( "unsupported record '{}'", key ) };
    }
    double n = 0.0;
    double m = 0.0;
    double c = 0.0;
    double s = 0.0;
    if ( f.size() < 5 || !number( f[1], n ) || !number( f[2], m ) || !number( f[3], c ) || !number( f[4], s ) ||
         n < 0.0 || m < 0.0 || m > n || n != std::floor( n ) || m != std::floor( m ) )
    {
        return std::unexpected{ "bad record" };
    }
    const auto nn = static_cast< std::size_t >( n );
    const auto mm = static_cast< std::size_t >( m );
    if ( nn > out.max_degree )
    {
        return {}; // beyond the header's max_degree: ignored
    }
    const std::size_t i = triangle_index( nn, mm );
    GfcCoefficient& k = out.coefficients[i];
    if ( key == "dot" || key == "trnd" )
    {
        if ( !k.time_variable || i != last )
        {
            return std::unexpected{ "drift record without a preceding gfct record of the same degree and order" };
        }
        k.c_rate = c;
        k.s_rate = s;
        return {};
    }
    k.c = c;
    k.s = s;
    last = i;
    // gfct, or a gfc record with a reference epoch (as EIGEN-5C writes C21, S21): time-variable.
    const bool has_epoch = f.size() >= 8 && reference_day( f[7], k.reference_day );
    if ( key == "gfct" && !has_epoch )
    {
        return std::unexpected{ "gfct record without a reference epoch (yyyymmdd)" };
    }
    k.time_variable = has_epoch;
    return {};
}

// Spec 0012 "Evaluation": the per-term products (term_products in gravity_field.hpp).
template< class Field >
void products( Field& f )
{
    const std::size_t terms = field_terms( f.degree, f.order );
    f.acceleration.assign( terms * acceleration_term_size, 0.0 );
    f.gradient.assign( terms * gradient_term_size, 0.0 );
    term_products( f.degree, f.order, f.c, f.s, f.dz, f.dp, f.dq, f.acceleration, f.gradient );
}

} // namespace detail::gravity_field_host

// Reads an ICGEM .gfc file (spec 0012, "ICGEM reader"). GM and the radius are converted to km^3/s^2 and km.
[[nodiscard]] inline std::expected< GravityFieldFile, Error > read_icgem( const std::filesystem::path& file )
{
    using namespace detail::gravity_field_host;
    std::ifstream in( file );
    if ( !in )
    {
        return std::unexpected{ error( std::format( "cannot open '{}'", file.string() ) ) };
    }
    Header h;
    GravityFieldFile out{ .file = file.string() };
    std::string line;
    std::size_t line_number = 0;
    bool in_header = true;
    std::size_t last = 0;
    while ( std::getline( in, line ) )
    {
        ++line_number;
        const auto f = fields( line );
        if ( f.empty() )
        {
            continue;
        }
        if ( in_header )
        {
            if ( f[0] == "end_of_head" )
            {
                in_header = false;
                if ( h.gm <= 0.0 || h.radius <= 0.0 || h.max_degree < 2.0 || h.norm != "fully_normalized" )
                {
                    return std::unexpected{ error(
                        std::format(
                            "{}: header needs earth_gravity_constant, radius, max_degree >= 2 and norm "
                            "fully_normalized",
                            out.file ) ) };
                }
                out.model_name = h.name;
                out.tide_system = h.tide;
                out.gm = h.gm * 1e-9;
                out.radius = h.radius * 1e-3;
                out.max_degree = static_cast< std::size_t >( h.max_degree );
                out.coefficients.assign( triangle_index( out.max_degree, out.max_degree ) + 1, GfcCoefficient{} );
            }
            else if ( !header_line( f, h ) )
            {
                return std::unexpected{ error( std::format( "{}:{}: bad header value", out.file, line_number ) ) };
            }
            continue;
        }
        const auto r = data_line( f, out, last );
        if ( !r )
        {
            return std::unexpected{ error( std::format( "{}:{}: {}", out.file, line_number, r.error() ) ) };
        }
    }
    if ( in_header )
    {
        return std::unexpected{ error( std::format( "{}: no end_of_head", out.file ) ) };
    }
    return out;
}

namespace detail::gravity_field_host
{

// A SHADR line's comma-separated fields, blanks and the line's end trimmed (spec 0035 section 2).
inline std::vector< std::string_view > comma_fields( std::string_view line )
{
    std::vector< std::string_view > out;
    std::size_t start = 0;
    while ( start <= line.size() )
    {
        std::size_t end = line.find( ',', start );
        if ( end == std::string_view::npos )
        {
            end = line.size();
        }
        std::string_view f = line.substr( start, end - start );
        while ( !f.empty() && ( f.front() == ' ' || f.front() == '\t' ) )
        {
            f.remove_prefix( 1 );
        }
        while ( !f.empty() && ( f.back() == ' ' || f.back() == '\t' || f.back() == '\r' ) )
        {
            f.remove_suffix( 1 );
        }
        out.push_back( f );
        start = end + 1;
    }
    return out;
}

// A whole number in a SHADR field (I5), or none.
inline std::optional< std::size_t > whole( std::string_view text )
{
    std::size_t v = 0;
    const auto r = std::from_chars( text.data(), text.data() + text.size(), v );
    return r.ec == std::errc{} && r.ptr == text.data() + text.size() && !text.empty() ? std::optional{ v }
                                                                                      : std::nullopt;
}

// The SHADR header line: radius, GM, sigma GM, degree, order, normalisation state, reference longitude and latitude.
struct ShadrHeader
{
    double radius{ 0.0 };
    double gm{ 0.0 };
    std::size_t degree{ 0 };
    std::size_t order{ 0 };
    std::size_t state{ 0 };
    double longitude{ 0.0 };
    double latitude{ 0.0 };
};

inline std::expected< ShadrHeader, std::string > shadr_header( std::string_view line )
{
    const auto f = comma_fields( line );
    double sigma = 0.0;
    ShadrHeader h;
    const auto degree = f.size() < 8 ? std::nullopt : whole( f[3] );
    const auto order = f.size() < 8 ? std::nullopt : whole( f[4] );
    const auto state = f.size() < 8 ? std::nullopt : whole( f[5] );
    if ( !degree || !order || !state || !number( f[0], h.radius ) || !number( f[1], h.gm ) || !number( f[2], sigma ) ||
         !number( f[6], h.longitude ) || !number( f[7], h.latitude ) )
    {
        return std::unexpected{ "the header line needs the radius, GM, its sigma, the degree, the order, the "
                                "normalisation state and the reference longitude and latitude" };
    }
    h.degree = *degree;
    h.order = *order;
    h.state = *state;
    if ( h.radius <= 0.0 || h.gm <= 0.0 || h.degree < 2 || h.order > h.degree )
    {
        return std::unexpected{ "the header's radius and GM must be positive, its degree at least 2 and its order at "
                                "most its degree" };
    }
    if ( h.state != 1 )
    {
        return std::unexpected{ std::format( "normalisation state {}: only fully normalised fields (1)", h.state ) };
    }
    if ( h.longitude != 0.0 || h.latitude != 0.0 )
    {
        return std::unexpected{ "a reference longitude or latitude other than 0" };
    }
    return h;
}

// A coefficient line of degree n and order m: n, m, C, S, sigma C, sigma S.
inline std::expected< void, std::string > shadr_line(
    std::string_view line, std::size_t n, std::size_t m, GfcCoefficient& out )
{
    const auto f = comma_fields( line );
    double sc = 0.0;
    double ss = 0.0;
    if ( f.size() < 6 || !number( f[2], out.c ) || !number( f[3], out.s ) || !number( f[4], sc ) ||
         !number( f[5], ss ) )
    {
        return std::unexpected{ "bad record" };
    }
    const auto nn = whole( f[0] );
    const auto mm = whole( f[1] );
    if ( nn != n || mm != m )
    {
        return std::unexpected{ std::format(
            "degree {} order {} where degree {} order {} comes next", f[0], f[1], n, m ) };
    }
    return {};
}

} // namespace detail::gravity_field_host

// Reads a PDS SHADR table (spec 0035 section 2) to `max_degree` (none: the header's degree), from degree 1 in order
// of degree, then order: GM [km^3/s^2] and the radius [km] from the header line; the result's max_degree the degree
// read. The model name is the file's stem; the tide system is not in the table.
[[nodiscard]] inline std::expected< GravityFieldFile, Error > read_shadr(
    const std::filesystem::path& file, std::optional< std::size_t > max_degree = std::nullopt )
{
    using namespace detail::gravity_field_host;
    std::ifstream in( file );
    if ( !in )
    {
        return std::unexpected{ error( std::format( "cannot open '{}'", file.string() ) ) };
    }
    GravityFieldFile out{ .file = file.string(), .model_name = file.stem().string() };
    std::string line;
    if ( !std::getline( in, line ) )
    {
        return std::unexpected{ error( std::format( "{}: empty", out.file ) ) };
    }
    const auto h = shadr_header( line );
    if ( !h )
    {
        return std::unexpected{ error( std::format( "{}:1: {}", out.file, h.error() ) ) };
    }
    const std::size_t degree = max_degree.value_or( h->degree );
    if ( degree > h->degree || degree < 2 )
    {
        return std::unexpected{ error(
            std::format( "{}: degree {} asked of a table of degree {} (at least 2)", out.file, degree, h->degree ) ) };
    }
    out.gm = h->gm;
    out.radius = h->radius;
    out.max_degree = degree;
    out.coefficients.assign( triangle_index( degree, degree ) + 1, GfcCoefficient{} );
    std::size_t line_number = 1;
    for ( std::size_t n = 1; n <= degree; ++n )
    {
        for ( std::size_t m = 0; m <= n; ++m )
        {
            ++line_number;
            if ( !std::getline( in, line ) )
            {
                return std::unexpected{ error(
                    std::format(
                        "{}: the table ends before degree {} order {} (degree {} asked)", out.file, n, m, degree ) ) };
            }
            if ( const auto r = shadr_line( line, n, m, out.coefficients[triangle_index( n, m )] ); !r )
            {
                return std::unexpected{ error( std::format( "{}:{}: {}", out.file, line_number, r.error() ) ) };
            }
        }
    }
    return out;
}

// A field file of either kind (spec 0035 section 2): a SHADR table, whose first line is eight comma-separated
// values, read to `max_degree`; else an ICGEM file, read whole.
[[nodiscard]] inline std::expected< GravityFieldFile, Error > read_field(
    const std::filesystem::path& file, std::optional< std::size_t > max_degree = std::nullopt )
{
    std::ifstream in( file );
    if ( !in )
    {
        return std::unexpected{ detail::gravity_field_host::error( std::format( "cannot open '{}'", file.string() ) ) };
    }
    std::string first;
    std::getline( in, first );
    const auto f = detail::gravity_field_host::comma_fields( first );
    double radius = 0.0;
    if ( f.size() >= 8 && detail::gravity_field_host::number( f[0], radius ) )
    {
        return read_shadr( file, max_degree );
    }
    return read_icgem( file );
}

// The tables of a field (spec 0012), owning the arrays of a GravityFieldView.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct GravityField
{
    std::string name{};
    std::string tide_system{}; // the file's (tide_free, zero_tide, mean_tide; empty: not given)
    double gm{ 0.0 };
    double radius{ 0.0 };
    std::size_t degree{ 0 };
    std::size_t order{ 0 };
    std::vector< double > c{};
    std::vector< double > s{};
    std::vector< double > alpha{};
    std::vector< double > beta{};
    std::vector< double > dz{}; // z_nm, p_nm, q_nm of eqs. (4)-(6), n <= N + 1, triangular
    std::vector< double > dp{};
    std::vector< double > dq{};
    std::vector< double > acceleration{}; // the products of the view, in evaluation order
    std::vector< double > gradient{};
    // The yearly rates where they are followed in time (follow_rates), from `epoch`; rate_degree 0: none, or held.
    std::size_t rate_degree{ 0 };
    std::size_t rate_order{ 0 };
    std::vector< double > rate_acceleration{};
    std::vector< double > rate_gradient{};
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{};

    [[nodiscard]] GravityFieldView view() const
    {
        return { .gm = gm,
                 .radius = radius,
                 .degree = degree,
                 .order = order,
                 .alpha = alpha,
                 .beta = beta,
                 .acceleration = acceleration,
                 .gradient = gradient,
                 .rate_degree = rate_degree,
                 .rate_order = rate_order,
                 .rate_acceleration = rate_acceleration,
                 .rate_gradient = rate_gradient,
                 .epoch = epoch };
    }
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::gravity_field_host
{

// The coefficients of degree 2 .. N and order <= M, with their drifts at `day` (days since 2000-01-01).
template< class Field >
void truncate( const GravityFieldFile& file, Field& f, std::optional< double > day )
{
    f.c.assign( triangle_index( f.degree, f.degree ) + 1, 0.0 );
    f.s.assign( f.c.size(), 0.0 );
    for ( std::size_t n = 2; n <= f.degree; ++n )
    {
        for ( std::size_t m = 0; m <= std::min( n, f.order ); ++m )
        {
            const GfcCoefficient& k = file.coefficients[triangle_index( n, m )];
            const double years = ( k.time_variable && day ) ? ( *day - k.reference_day ) / 365.25 : 0.0;
            f.c[triangle_index( n, m )] = k.c + k.c_rate * years;
            f.s[triangle_index( n, m )] = k.s + k.s_rate * years;
        }
    }
}

// Eq. (3): alpha_nm, beta_nm for n <= N + 2 (recursion_coefficients in gravity_field.hpp).
template< class Field >
void recursion_coefficients( Field& f )
{
    const std::size_t n2 = f.degree + 2;
    f.alpha.assign( triangle_index( n2, n2 ) + 1, 0.0 );
    f.beta.assign( f.alpha.size(), 0.0 );
    dynamics::recursion_coefficients( n2, f.alpha, f.beta );
}

// Eqs. (4)-(6): z_nm, p_nm, q_nm for n <= N + 1 (derivative_factors in gravity_field.hpp).
template< class Field >
void derivative_factors( Field& f )
{
    const std::size_t n1 = f.degree + 1;
    f.dz.assign( triangle_index( n1, n1 ) + 1, 0.0 );
    f.dp.assign( f.dz.size(), 0.0 );
    f.dq.assign( f.dz.size(), 0.0 );
    dynamics::derivative_factors( n1, f.dz, f.dp, f.dq );
}

} // namespace detail::gravity_field_host

// Truncates a field to degree x order and evaluates its drifts at `day` (days since 2000-01-01; none: the
// reference epochs), then computes the recursion and derivative coefficients and the per-term products
// (spec 0012 (3)-(6), "Evaluation").
[[nodiscard]] inline std::expected< GravityField, Error > build_gravity_field(
    const GravityFieldFile& file, std::size_t degree, std::size_t order, std::optional< double > day = std::nullopt )
{
    using namespace detail::gravity_field_host;
    if ( degree < 2 || degree > file.max_degree || degree > max_field_degree || order > degree )
    {
        return std::unexpected{ error(
            std::format(
                "{}: degree {} and order {} need 2 <= degree <= {} (the file's maximum; at most {}) and order <= "
                "degree",
                file.file, degree, order, file.max_degree, max_field_degree ) ) };
    }
    GravityField f{ .name = file.model_name,
                    .tide_system = file.tide_system,
                    .gm = file.gm,
                    .radius = file.radius,
                    .degree = degree,
                    .order = order };
    truncate( file, f, day );
    recursion_coefficients( f );
    derivative_factors( f );
    products( f );
    return f;
}

// Spec 0012 (13): the field with its coefficients at `epoch` and their yearly rates followed in time from there; a file
// without rates, or none within the degree and the order, gives build_gravity_field's.
[[nodiscard]] inline std::expected< GravityField, Error > build_gravity_field_in_time(
    const GravityFieldFile& file, std::size_t degree, std::size_t order,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& epoch )
{
    auto f = build_gravity_field( file, degree, order, epoch.offset().to_seconds() / 86400.0 );
    if ( !f )
    {
        return f;
    }
    f->epoch = epoch;
    std::vector< double > c( f->c.size(), 0.0 );
    std::vector< double > s( f->c.size(), 0.0 );
    for ( std::size_t n = 2; n <= degree; ++n )
    {
        for ( std::size_t m = 0; m <= std::min( n, order ); ++m )
        {
            const std::size_t i = triangle_index( n, m );
            const GfcCoefficient& k = file.coefficients[i];
            if ( !k.time_variable || ( k.c_rate == 0.0 && k.s_rate == 0.0 ) )
            {
                continue;
            }
            c[i] = k.c_rate;
            s[i] = k.s_rate;
            f->rate_degree = n;
            f->rate_order = std::max( f->rate_order, m );
        }
    }
    if ( f->rate_degree == 0 )
    {
        return f;
    }
    const std::size_t terms = field_terms( f->rate_degree, f->rate_order );
    f->rate_acceleration.assign( terms * acceleration_term_size, 0.0 );
    f->rate_gradient.assign( terms * gradient_term_size, 0.0 );
    term_products( f->rate_degree, f->rate_order, c, s, f->dz, f->dp, f->dq, f->rate_acceleration, f->rate_gradient );
    return f;
}

} // namespace lunorbit::dynamics
