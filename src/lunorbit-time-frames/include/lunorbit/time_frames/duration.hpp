// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Exact durations: int64 seconds plus int64 attoseconds in [0, 10^18) (spec 0006, eqs. (1), (3)-(6)).
// Tier K (ADR-0025): integer arithmetic only, the same bits on every target (ADR-0019).

#include <array>
#include <bit>
#include <compare>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>

#include "lunorbit/config.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::time_frames
{

// A duration as whole seconds and a fraction in doubles (spec 0006 eq. (5)): whole is exact, fraction in
// [0, 1] within 1.2e-16 s.
struct SplitSeconds
{
    double whole{};
    double fraction{};
};

namespace detail
{

inline constexpr std::int64_t atto_per_second{ 1'000'000'000'000'000'000 };
inline constexpr std::int64_t atto_per_nano{ 1'000'000'000 };

// Floor division and the matching non-negative remainder, for y > 0.
[[nodiscard]] LUNORBIT_HD constexpr std::int64_t floor_div( std::int64_t x, std::int64_t y ) noexcept
{
    const std::int64_t q{ x / y };
    return ( x % y != 0 && x < 0 ) ? q - 1 : q;
}

[[nodiscard]] LUNORBIT_HD constexpr std::int64_t floor_mod( std::int64_t x, std::int64_t y ) noexcept
{
    return x - floor_div( x, y ) * y;
}

// Unsigned 128-bit value in two words: the exact product of eq. (6) without __int128, which 32-bit
// targets lack (ADR-0014).
struct U128
{
    std::uint64_t hi{};
    std::uint64_t lo{};
};

[[nodiscard]] LUNORBIT_HD constexpr U128 multiply( std::uint64_t a, std::uint64_t b ) noexcept
{
    constexpr std::uint64_t mask{ 0xFFFF'FFFFU };
    const std::uint64_t a0{ a & mask };
    const std::uint64_t a1{ a >> 32U };
    const std::uint64_t b0{ b & mask };
    const std::uint64_t b1{ b >> 32U };
    const std::uint64_t p00{ a0 * b0 };
    const std::uint64_t p01{ a0 * b1 };
    const std::uint64_t p10{ a1 * b0 };
    const std::uint64_t mid{ ( p00 >> 32U ) + ( p01 & mask ) + ( p10 & mask ) };
    return { .hi = ( a1 * b1 ) + ( p01 >> 32U ) + ( p10 >> 32U ) + ( mid >> 32U ),
             .lo = ( mid << 32U ) | ( p00 & mask ) };
}

[[nodiscard]] LUNORBIT_HD constexpr bool bit_at( const U128& x, unsigned i ) noexcept // i < 128
{
    return ( i >= 64U ? ( x.hi >> ( i - 64U ) ) : ( x.lo >> i ) ) % 2U != 0;
}

// Whether any bit below position i (i <= 128) is set.
[[nodiscard]] LUNORBIT_HD constexpr bool any_below( const U128& x, unsigned i ) noexcept
{
    const auto low_bits = []( std::uint64_t w, unsigned n ) // n <= 64
    { return n == 64U ? w : ( w & ( ( std::uint64_t{ 1 } << n ) - 1U ) ); };
    if ( i <= 64U )
    {
        return low_bits( x.lo, i ) != 0;
    }
    return x.lo != 0 || low_bits( x.hi, i - 64U ) != 0;
}

// x / 2^j rounded to nearest, ties to even, for 1 <= j <= 127 and a quotient below 2^64.
[[nodiscard]] LUNORBIT_HD constexpr std::uint64_t shift_round( const U128& x, unsigned j ) noexcept
{
    const std::uint64_t q{ j >= 64U ? ( x.hi >> ( j - 64U ) ) : ( ( x.lo >> j ) | ( x.hi << ( 64U - j ) ) ) };
    const bool round_up{ bit_at( x, j - 1U ) && ( any_below( x, j - 1U ) || q % 2U != 0 ) };
    return q + ( round_up ? 1U : 0U );
}

} // namespace detail

class Duration
{
public:
    // Defaulted members are constexpr, hence usable in device code (--expt-relaxed-constexpr).
    constexpr Duration() noexcept = default;

    // ---- exact construction from integers --------------------------------------------------------------

    // Any seconds and attoseconds; normalised so that 0 <= attoseconds < 10^18 (eq. (1)).
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_parts(
        std::int64_t seconds, std::int64_t attoseconds ) noexcept
    {
        return Duration{ seconds + detail::floor_div( attoseconds, detail::atto_per_second ),
                         detail::floor_mod( attoseconds, detail::atto_per_second ) };
    }

    // Integer factories; real numbers of seconds go through nearest() (eq. (6)), so a double argument
    // does not compile here.
    template< std::integral I >
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_seconds( I seconds ) noexcept
    {
        return Duration{ static_cast< std::int64_t >( seconds ), 0 };
    }

    template< std::integral I >
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_minutes( I minutes ) noexcept
    {
        return from_seconds( static_cast< std::int64_t >( minutes ) * 60 );
    }

    template< std::integral I >
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_hours( I hours ) noexcept
    {
        return from_seconds( static_cast< std::int64_t >( hours ) * 3'600 );
    }

    // Days of 86 400 s.
    template< std::integral I >
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_days( I days ) noexcept
    {
        return from_seconds( static_cast< std::int64_t >( days ) * 86'400 );
    }

    template< std::integral I >
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_milliseconds( I milliseconds ) noexcept
    {
        return from_subunits( static_cast< std::int64_t >( milliseconds ), 1'000, 1'000'000'000'000'000 );
    }

    template< std::integral I >
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_microseconds( I microseconds ) noexcept
    {
        return from_subunits( static_cast< std::int64_t >( microseconds ), 1'000'000, 1'000'000'000'000 );
    }

    template< std::integral I >
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_nanoseconds( I nanoseconds ) noexcept
    {
        return from_subunits( static_cast< std::int64_t >( nanoseconds ), 1'000'000'000, detail::atto_per_nano );
    }

    template< std::integral I >
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_attoseconds( I attoseconds ) noexcept
    {
        return from_parts( 0, static_cast< std::int64_t >( attoseconds ) );
    }

    // ---- real numbers (spec 0006, "Conversion to and from real numbers") ---------------------------------

    // Eq. (6): the duration nearest to x seconds, ties to an even number of attoseconds. Exact integer
    // arithmetic on the binary representation of x (no FMA).
    [[nodiscard]] LUNORBIT_HD static constexpr Expected< Duration, TimeError > nearest( double x ) noexcept
    {
        static_assert( std::numeric_limits< double >::is_iec559 );
        const auto bits{ std::bit_cast< std::uint64_t >( x ) };
        const bool negative{ ( bits >> 63U ) != 0 };
        const auto biased{ static_cast< int >( ( bits >> 52U ) & 0x7FFU ) };
        const std::uint64_t stored{ bits & ( ( std::uint64_t{ 1 } << 52U ) - 1U ) };
        if ( biased == 0x7FF )
        {
            return Unexpected{ TimeError::NotFinite };
        }
        // |x| = m * 2^e
        const std::uint64_t m{ biased == 0 ? stored : ( stored | ( std::uint64_t{ 1 } << 52U ) ) };
        const int e{ biased == 0 ? -1074 : biased - 1075 };
        if ( m != 0 && e >= 11 )
        {
            return Unexpected{ TimeError::OutOfRange }; // |x| >= 2^63 s
        }
        const Duration magnitude{ nearest_magnitude( m, e ) };
        return negative ? -magnitude : magnitude;
    }

    // Eq. (4): within 2 ulp; small negative durations do not cancel.
    [[nodiscard]] LUNORBIT_HD constexpr double to_seconds() const noexcept
    {
        if ( a_ == 0 )
        {
            return static_cast< double >( s_ );
        }
        if ( s_ >= 0 )
        {
            return static_cast< double >( s_ ) + static_cast< double >( a_ ) / 1e18;
        }
        const std::int64_t s{ -( s_ + 1 ) }; // magnitude: s + ( 10^18 - a ) 10^-18
        return -( static_cast< double >( s ) + static_cast< double >( detail::atto_per_second - a_ ) / 1e18 );
    }

    // Eq. (5).
    [[nodiscard]] LUNORBIT_HD constexpr SplitSeconds split() const noexcept
    {
        return { .whole = static_cast< double >( s_ ), .fraction = static_cast< double >( a_ ) / 1e18 };
    }

    // ---- representation ------------------------------------------------------------------------------------

    [[nodiscard]] LUNORBIT_HD constexpr std::int64_t seconds() const noexcept { return s_; } // floor

    [[nodiscard]] LUNORBIT_HD constexpr std::int64_t attoseconds() const noexcept { return a_; } // [0, 10^18)

    // ---- exact arithmetic ----------------------------------------------------------------------------------

    LUNORBIT_HD constexpr Duration& operator+=( const Duration& other ) noexcept
    {
        s_ += other.s_;
        a_ += other.a_; // < 2 10^18
        if ( a_ >= detail::atto_per_second )
        {
            a_ -= detail::atto_per_second;
            ++s_;
        }
        return *this;
    }

    LUNORBIT_HD constexpr Duration& operator-=( const Duration& other ) noexcept
    {
        s_ -= other.s_;
        a_ -= other.a_; // > -10^18
        if ( a_ < 0 )
        {
            a_ += detail::atto_per_second;
            --s_;
        }
        return *this;
    }

    [[nodiscard]] LUNORBIT_HD constexpr Duration operator-() const noexcept
    {
        return a_ == 0 ? Duration{ -s_, 0 } : Duration{ -s_ - 1, detail::atto_per_second - a_ };
    }

    [[nodiscard]] LUNORBIT_HD friend constexpr Duration operator+( Duration a, const Duration& b ) noexcept
    {
        a += b;
        return a;
    }

    [[nodiscard]] LUNORBIT_HD friend constexpr Duration operator-( Duration a, const Duration& b ) noexcept
    {
        a -= b;
        return a;
    }

    // Eq. (3): exact for |n| < 2^31; each partial product stays below 2.2 10^18.
    [[nodiscard]] LUNORBIT_HD friend constexpr Duration operator*( const Duration& d, std::int32_t n ) noexcept
    {
        const std::int64_t k{ n };
        const std::int64_t x{ k * ( d.a_ / detail::atto_per_nano ) }; // n a1, in units of 10^-9 s
        const std::int64_t y{ k * ( d.a_ % detail::atto_per_nano ) }; // n a0, in attoseconds
        return from_parts(
            d.s_ * k + detail::floor_div( x, detail::atto_per_nano ),
            detail::floor_mod( x, detail::atto_per_nano ) * detail::atto_per_nano + y );
    }

    [[nodiscard]] LUNORBIT_HD friend constexpr Duration operator*( std::int32_t n, const Duration& d ) noexcept
    {
        return d * n;
    }

    // Scaling by a real number is not exact; convert with to_seconds() and work in T (ADR-0014).
    template< std::floating_point F >
    friend Duration operator*( const Duration&, F ) = delete;

    template< std::floating_point F >
    friend Duration operator*( F, const Duration& ) = delete;

    // Lexicographic on ( seconds, attoseconds ), which is the order of eq. (1).
    [[nodiscard]] constexpr bool operator==( const Duration& ) const noexcept = default;
    [[nodiscard]] constexpr auto operator<=>( const Duration& ) const noexcept = default;

private:
    LUNORBIT_HD constexpr Duration( std::int64_t seconds, std::int64_t attoseconds ) noexcept
        : s_{ seconds }
        , a_{ attoseconds }
    {
    }

    // value / per_second units, with atto_per_unit attoseconds per unit.
    [[nodiscard]] LUNORBIT_HD static constexpr Duration from_subunits(
        std::int64_t value, std::int64_t per_second, std::int64_t atto_per_unit ) noexcept
    {
        return Duration{ detail::floor_div( value, per_second ),
                         detail::floor_mod( value, per_second ) * atto_per_unit };
    }

    // m 2^e (m < 2^53, e <= 10) rounded to attoseconds: integer part, then the attoseconds of the
    // fraction f / 2^k as round( f 5^18 / 2^(k - 18) ) (eq. (6)).
    [[nodiscard]] LUNORBIT_HD static constexpr Duration nearest_magnitude( std::uint64_t m, int e ) noexcept
    {
        if ( e >= 0 )
        {
            return Duration{ static_cast< std::int64_t >( m << static_cast< unsigned >( e ) ), 0 };
        }
        const auto k{ static_cast< unsigned >( -e ) }; // fraction bits, 1 .. 1074
        std::uint64_t whole{ 0 };
        std::uint64_t f{ m };
        if ( k < 64U )
        {
            whole = m >> k;
            f = m & ( ( std::uint64_t{ 1 } << k ) - 1U );
        }
        constexpr std::uint64_t five_18{ 3'814'697'265'625 };
        const detail::U128 p{ detail::multiply( f, five_18 ) }; // < 2^95
        std::uint64_t atto{ 0 };
        if ( k <= 18U )
        {
            atto = p.lo << ( 18U - k ); // exact, f 10^18 / 2^k < 10^18
        }
        else if ( k - 18U <= 96U ) // beyond, p / 2^(k - 18) < 1/2
        {
            atto = detail::shift_round( p, k - 18U );
        }
        if ( atto == static_cast< std::uint64_t >( detail::atto_per_second ) )
        {
            ++whole;
            atto = 0;
        }
        return Duration{ static_cast< std::int64_t >( whole ), static_cast< std::int64_t >( atto ) };
    }

    std::int64_t s_{ 0 };
    std::int64_t a_{ 0 };
};

// ---- literals (spec 0006, "Literals") ----------------------------------------------------------------------

namespace detail
{

enum class LiteralStatus : std::uint8_t
{
    Ok,
    NotDecimal, // a hexadecimal, octal or binary literal, or a stray character
    TooPrecise, // finer than one attosecond
    OutOfRange, // 2^63 s or more
};

struct LiteralValue
{
    LiteralStatus status{ LiteralStatus::Ok };
    std::int64_t seconds{ 0 };
    std::int64_t attoseconds{ 0 };
};

[[nodiscard]] consteval std::uint64_t power_of_ten( int k ) noexcept
{
    std::uint64_t p = 1;
    for ( int i = 0; i < k; ++i )
    {
        p *= 10U;
    }
    return p;
}

// A decimal literal split into its significant digits, the number of digits before the point, and the
// exponent.
struct DecimalLiteral
{
    static constexpr int max_digits = 64;
    std::array< int, max_digits > digits{};
    int count{ 0 };  // significant digits read
    int point{ -1 }; // digits before the decimal point; -1: no point
    int exponent{ 0 };
    bool has_exponent{ false };
    LiteralStatus status{ LiteralStatus::Ok };
};

// Mantissa: digits, digit separators and one point; returns the index after it (at 'e', 'E' or the end).
template< std::size_t L >
[[nodiscard]] consteval std::size_t scan_mantissa( const std::array< char, L >& text, DecimalLiteral& d ) noexcept
{
    std::size_t i = 0;
    for ( ; text[i] != '\0' && text[i] != 'e' && text[i] != 'E'; ++i )
    {
        const char c = text[i];
        if ( c >= '0' && c <= '9' )
        {
            if ( d.count == DecimalLiteral::max_digits )
            {
                d.status = LiteralStatus::TooPrecise;
                return i;
            }
            d.digits[static_cast< std::size_t >( d.count++ )] = c - '0';
        }
        else if ( c == '.' && d.point < 0 )
        {
            d.point = d.count;
        }
        else if ( c != '\'' )
        {
            d.status = LiteralStatus::NotDecimal;
            return i;
        }
    }
    return i;
}

// Exponent after 'e' or 'E': optional sign and digits.
template< std::size_t L >
consteval void scan_exponent( const std::array< char, L >& text, std::size_t i, DecimalLiteral& d ) noexcept
{
    int sign = 1;
    if ( text[i] == '+' || text[i] == '-' )
    {
        sign = text[i] == '-' ? -1 : 1;
        ++i;
    }
    int e = 0;
    for ( ; text[i] != '\0'; ++i )
    {
        if ( text[i] < '0' || text[i] > '9' )
        {
            d.status = LiteralStatus::NotDecimal;
            return;
        }
        e = e * 10 + ( text[i] - '0' );
        if ( e > 400 )
        {
            d.status = sign > 0 ? LiteralStatus::OutOfRange : LiteralStatus::TooPrecise;
            return;
        }
    }
    d.exponent = sign * e;
}

template< char... C >
[[nodiscard]] consteval DecimalLiteral parse_decimal() noexcept
{
    constexpr std::array< char, sizeof...( C ) + 1 > text{ C..., '\0' };
    DecimalLiteral d{};
    const std::size_t i = scan_mantissa( text, d );
    if ( d.status == LiteralStatus::Ok && text[i] != '\0' )
    {
        d.has_exponent = true;
        scan_exponent( text, i + 1, d );
    }
    if ( d.status == LiteralStatus::Ok && d.point < 0 )
    {
        if ( !d.has_exponent && d.count > 1 && d.digits[0] == 0 )
        {
            d.status = LiteralStatus::NotDecimal; // 010 is octal in C++
        }
        d.point = d.count;
    }
    return d;
}

// Whole seconds and attoseconds of the digits when the decimal point is after `pos` of them (digit j has the
// power of ten pos - 1 - j).
[[nodiscard]] consteval LiteralValue place_digits( const DecimalLiteral& d, int pos ) noexcept
{
    constexpr std::uint64_t limit = std::uint64_t{ 1 } << 63U;
    std::uint64_t whole = 0;
    for ( int j = 0; j < pos; ++j )
    {
        const auto digit = static_cast< std::uint64_t >( j < d.count ? d.digits[static_cast< std::size_t >( j )] : 0 );
        if ( whole > ( limit - 1U - digit ) / 10U )
        {
            return { .status = LiteralStatus::OutOfRange };
        }
        whole = whole * 10U + digit;
    }
    std::uint64_t atto = 0;
    for ( int j = pos < 0 ? 0 : pos; j < d.count; ++j )
    {
        const int place = j - pos + 1; // 10^-place s
        const auto digit = static_cast< std::uint64_t >( d.digits[static_cast< std::size_t >( j )] );
        if ( place <= 18 )
        {
            atto += digit * power_of_ten( 18 - place );
        }
        else if ( digit != 0 )
        {
            return { .status = LiteralStatus::TooPrecise };
        }
    }
    return { .status = LiteralStatus::Ok,
             .seconds = static_cast< std::int64_t >( whole ),
             .attoseconds = static_cast< std::int64_t >( atto ) };
}

// v times a whole number of seconds, with the attoseconds split at 10^9 so that no product overflows.
[[nodiscard]] consteval LiteralValue scale( const LiteralValue& v, std::uint64_t unit_seconds ) noexcept
{
    constexpr std::uint64_t limit = std::uint64_t{ 1 } << 63U;
    constexpr std::uint64_t e9 = 1'000'000'000U;
    constexpr std::uint64_t e18 = e9 * e9;
    const auto whole = static_cast< std::uint64_t >( v.seconds );
    const auto atto = static_cast< std::uint64_t >( v.attoseconds );
    if ( whole > ( limit - 1U ) / unit_seconds )
    {
        return { .status = LiteralStatus::OutOfRange };
    }
    const std::uint64_t p1 = ( atto / e9 ) * unit_seconds;
    const std::uint64_t p0 = ( atto % e9 ) * unit_seconds;
    const std::uint64_t lo = ( p1 % e9 ) * e9 + p0;
    const std::uint64_t carry = p1 / e9 + lo / e18;
    const std::uint64_t seconds = whole * unit_seconds;
    if ( seconds > limit - 1U - carry )
    {
        return { .status = LiteralStatus::OutOfRange };
    }
    return { .status = LiteralStatus::Ok,
             .seconds = static_cast< std::int64_t >( seconds + carry ),
             .attoseconds = static_cast< std::int64_t >( lo % e18 ) };
}

// The decimal literal C... (digits, digit separators, an optional point and exponent) times
// unit_seconds 10^unit_exponent seconds, exactly: the digits are placed at their powers of ten, so no binary
// rounding happens.
template< char... C >
[[nodiscard]] consteval LiteralValue duration_literal_value( std::uint64_t unit_seconds, int unit_exponent ) noexcept
{
    const DecimalLiteral d = parse_decimal< C... >();
    if ( d.status != LiteralStatus::Ok )
    {
        return { .status = d.status };
    }
    const LiteralValue v = place_digits( d, d.point + d.exponent + unit_exponent );
    return v.status == LiteralStatus::Ok ? scale( v, unit_seconds ) : v;
}

template< std::uint64_t UnitSeconds, int UnitExponent, char... C >
[[nodiscard]] consteval Duration duration_literal() noexcept
{
    constexpr LiteralValue v = duration_literal_value< C... >( UnitSeconds, UnitExponent );
    static_assert( v.status != LiteralStatus::NotDecimal, "duration literal: decimal digits only" );
    static_assert( v.status != LiteralStatus::TooPrecise, "duration literal: finer than one attosecond" );
    static_assert( v.status != LiteralStatus::OutOfRange, "duration literal: out of range (2^63 s)" );
    return Duration::from_parts( v.seconds, v.attoseconds );
}

} // namespace detail

// Exact duration literals: 30_s, 250_ms, 90_min, 1.5_h, 1_day, 0.1_s (exactly 10^17 as). Decimal literals are
// exact; a literal finer than one attosecond or out of range does not compile. A day is 86 400 s.
namespace literals
{

template< char... C >
[[nodiscard]] consteval Duration operator""_s() noexcept
{
    return detail::duration_literal< 1, 0, C... >();
}

template< char... C >
[[nodiscard]] consteval Duration operator""_ms() noexcept
{
    return detail::duration_literal< 1, -3, C... >();
}

template< char... C >
[[nodiscard]] consteval Duration operator""_us() noexcept
{
    return detail::duration_literal< 1, -6, C... >();
}

template< char... C >
[[nodiscard]] consteval Duration operator""_ns() noexcept
{
    return detail::duration_literal< 1, -9, C... >();
}

template< char... C >
[[nodiscard]] consteval Duration operator""_min() noexcept
{
    return detail::duration_literal< 60, 0, C... >();
}

template< char... C >
[[nodiscard]] consteval Duration operator""_h() noexcept
{
    return detail::duration_literal< 3'600, 0, C... >();
}

template< char... C >
[[nodiscard]] consteval Duration operator""_day() noexcept
{
    return detail::duration_literal< 86'400, 0, C... >();
}

} // namespace literals

} // namespace lunorbit::time_frames
