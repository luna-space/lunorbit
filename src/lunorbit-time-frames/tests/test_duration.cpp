// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Duration: normalisation, exact arithmetic and real conversions (spec 0006, eqs. (1), (3)-(6); acceptance
// tests 1 and 2) against an exact __int128 reference (64-bit hosts only; not used by the library).
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>

#include <catch2/catch_test_macros.hpp>

#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit_unity_id
{

using lunorbit::time_frames::Duration;
using lunorbit::time_frames::TimeError;

namespace
{

constexpr std::int64_t atto{ 1'000'000'000'000'000'000 };

// The type of a Duration expression must not be constructible from a double factory (spec 0006: real
// numbers go through nearest()).
template< class T >
concept SecondsFromDouble = requires( T x ) { Duration::from_seconds( x ); };
static_assert( SecondsFromDouble< std::int64_t > && !SecondsFromDouble< double > );

template< class T >
concept ScalesBy = requires( Duration d, T x ) { d * x; };
static_assert( ScalesBy< int > && !ScalesBy< double > );

} // namespace

TEST_CASE( "Duration normalisation and integer factories (spec 0006 eq. (1))", "[time]" )
{
    CHECK( Duration{}.seconds() == 0 );
    CHECK( Duration{}.attoseconds() == 0 );
    const Duration minus_one{ Duration::from_parts( 0, -1 ) };
    CHECK( minus_one.seconds() == -1 );
    CHECK( minus_one.attoseconds() == atto - 1 );
    const Duration carry{ Duration::from_parts( 5, 2 * atto + 3 ) };
    CHECK( carry.seconds() == 7 );
    CHECK( carry.attoseconds() == 3 );
    CHECK( Duration::from_nanoseconds( -1 ) == Duration::from_parts( -1, atto - 1'000'000'000 ) );
    CHECK( Duration::from_milliseconds( -1 ) == Duration::from_parts( -1, 999'000'000'000'000'000 ) );
    CHECK( Duration::from_microseconds( 1'500'000 ) == Duration::from_parts( 1, 500'000'000'000'000'000 ) );
    CHECK( Duration::from_milliseconds( 32'184 ) == Duration::from_parts( 32, 184'000'000'000'000'000 ) );
    CHECK( Duration::from_minutes( 2 ) == Duration::from_seconds( 120 ) );
    CHECK( Duration::from_hours( -1 ) == Duration::from_seconds( -3'600 ) );
    CHECK( Duration::from_days( 1 ) == Duration::from_seconds( 86'400 ) );
    CHECK( -Duration::from_nanoseconds( 1 ) == Duration::from_nanoseconds( -1 ) );
    CHECK( -Duration{} == Duration{} );
    CHECK( Duration::from_attoseconds( -1 ) < Duration{} );
    CHECK( Duration::from_parts( -1, atto - 1 ) < Duration::from_parts( 0, 0 ) );
    // Small negative durations do not cancel in to_seconds (eq. (4)).
    CHECK( Duration::from_nanoseconds( -1 ).to_seconds() == -1e-9 );
    CHECK( Duration::from_attoseconds( -3 ).to_seconds() == -3e-18 );
}

#ifdef __SIZEOF_INT128__

namespace
{

__extension__ typedef __int128 I128; // NOLINT(modernize-use-using): __extension__ needs the typedef form

I128 total( const Duration& d )
{
    return I128{ d.seconds() } * atto + d.attoseconds();
}

Duration from_total( I128 t )
{
    I128 s{ t / atto };
    I128 a{ t % atto };
    if ( a < 0 )
    {
        a += atto;
        --s;
    }
    return Duration::from_parts( static_cast< std::int64_t >( s ), static_cast< std::int64_t >( a ) );
}

// Durations over all magnitudes: seconds within +-2^bits, random attoseconds.
Duration random_duration( std::mt19937_64& rng, int max_bits )
{
    std::uniform_int_distribution< int > bits{ 0, max_bits };
    const int b{ bits( rng ) };
    const std::int64_t limit{ b == 0 ? 0 : ( std::int64_t{ 1 } << b ) - 1 };
    std::uniform_int_distribution< std::int64_t > s{ -limit, limit };
    std::uniform_int_distribution< std::int64_t > a{ 0, atto - 1 };
    std::uniform_int_distribution< int > kind{ 0, 9 };
    // Some exact seconds and near-carry attoseconds.
    std::int64_t frac{ a( rng ) };
    if ( const int k{ kind( rng ) }; k == 0 )
    {
        frac = 0;
    }
    else if ( k == 1 )
    {
        frac = atto - 1;
    }
    return Duration::from_parts( s( rng ), frac );
}

// |x - d| <= tol_ulp ulp(x), exactly: x = M 2^E, compared in units of 2^E * 10^-18 s.
bool within_ulps( double x, const Duration& d, int tol_ulp )
{
    if ( x == 0.0 )
    {
        return total( d ) == 0;
    }
    int exp{};
    const double mant{ std::frexp( x, &exp ) };
    const auto m{ static_cast< I128 >( std::ldexp( mant, 53 ) ) }; // |m| in [2^52, 2^53)
    const int e{ exp - 53 };
    I128 diff{};
    I128 ulp{};
    if ( e >= 0 )
    {
        diff = ( m << e ) * atto - total( d );
        ulp = ( I128{ 1 } << e ) * atto;
    }
    else
    {
        diff = m * atto - ( total( d ) << -e );
        ulp = atto;
    }
    return ( diff < 0 ? -diff : diff ) <= tol_ulp * ulp;
}

// Exact eq. (6): the attoseconds nearest to x, ties to even.
I128 nearest_reference( double x )
{
    int exp{};
    const double mant{ std::frexp( x, &exp ) };
    const auto m{ static_cast< I128 >( std::ldexp( std::fabs( mant ), 53 ) ) };
    const int e{ exp - 53 };
    I128 r{};
    if ( e >= 0 )
    {
        r = ( m << e ) * atto;
    }
    else if ( -e > 114 )
    {
        r = 0; // m 10^18 < 2^113
    }
    else
    {
        const I128 p{ m * atto };
        const int k{ -e };
        const I128 q{ p >> k };
        const I128 rem{ p - ( q << k ) };
        const I128 half{ I128{ 1 } << ( k - 1 ) };
        r = q + ( ( rem > half || ( rem == half && q % 2 != 0 ) ) ? 1 : 0 );
    }
    return std::signbit( x ) ? -r : r;
}

} // namespace

TEST_CASE( "Duration arithmetic equals the int128 reference (spec 0006 test 1)", "[time]" )
{
    std::mt19937_64 rng{ 1 };
    std::uniform_int_distribution< std::int32_t > n{ std::numeric_limits< std::int32_t >::min() + 1,
                                                     std::numeric_limits< std::int32_t >::max() };
    int failures{ 0 };
    for ( int i{ 0 }; i < 100'000; ++i )
    {
        const Duration a{ random_duration( rng, 61 ) };
        const Duration b{ random_duration( rng, 61 ) };
        const Duration c{ random_duration( rng, 31 ) }; // |c n| < 2^62 s
        const std::int32_t k{ n( rng ) };
        const bool ok{ total( a + b ) == total( a ) + total( b ) && total( a - b ) == total( a ) - total( b ) &&
                       total( -a ) == -total( a ) && ( a < b ) == ( total( a ) < total( b ) ) &&
                       ( a == b ) == ( total( a ) == total( b ) ) && total( c * k ) == total( c ) * k &&
                       c * k == k * c && from_total( total( a ) ) == a };
        failures += ok ? 0 : 1;
    }
    CHECK( failures == 0 );
    // Carry boundaries of eq. (3).
    const Duration almost{ Duration::from_parts( 0, atto - 1 ) };
    CHECK(
        total( almost * std::numeric_limits< std::int32_t >::max() ) ==
        total( almost ) * std::numeric_limits< std::int32_t >::max() );
    CHECK(
        total( almost * -std::numeric_limits< std::int32_t >::max() ) ==
        -total( almost ) * std::numeric_limits< std::int32_t >::max() );
    CHECK( almost * 0 == Duration{} );
}

TEST_CASE( "to_seconds and split are within their bounds (spec 0006 test 2, eqs. (4), (5))", "[time]" )
{
    std::mt19937_64 rng{ 2 };
    int failures{ 0 };
    for ( int i{ 0 }; i < 100'000; ++i )
    {
        const Duration d{ random_duration( rng, 62 ) };
        const auto sp{ d.split() };
        // |F - a 10^-18| <= 1.2e-16 s = 120 as, exactly: F = M 2^E with E < 0.
        bool split_ok{ sp.whole == static_cast< double >( d.seconds() ) };
        if ( sp.fraction != 0.0 )
        {
            int exp{};
            const double mant{ std::frexp( sp.fraction, &exp ) };
            const auto m{ static_cast< I128 >( std::ldexp( mant, 53 ) ) };
            const int k{ 53 - exp };
            const I128 diff{ m * atto - ( I128{ d.attoseconds() } << k ) };
            split_ok = split_ok && ( diff < 0 ? -diff : diff ) <= ( I128{ 120 } << k );
        }
        else
        {
            split_ok = split_ok && d.attoseconds() <= 120;
        }
        failures += ( within_ulps( d.to_seconds(), d, 2 ) && split_ok ) ? 0 : 1;
    }
    CHECK( failures == 0 );
}

TEST_CASE( "nearest equals the exact rounding (spec 0006 test 2, eq. (6))", "[time]" )
{
    std::mt19937_64 rng{ 3 };
    std::uniform_int_distribution< int > binade{ -80, 62 };
    std::uniform_int_distribution< std::uint64_t > mantissa{ 0, ( std::uint64_t{ 1 } << 52 ) - 1 };
    std::uniform_int_distribution< int > sign{ 0, 1 };
    int failures{ 0 };
    const auto check = [&]( double x )
    {
        const auto d{ Duration::nearest( x ) };
        failures += ( d && total( *d ) == nearest_reference( x ) ) ? 0 : 1;
    };
    for ( int i{ 0 }; i < 100'000; ++i )
    {
        const double m{ 1.0 + std::ldexp( static_cast< double >( mantissa( rng ) ), -52 ) };
        const double x{ std::ldexp( m, binade( rng ) ) };
        check( sign( rng ) == 0 ? x : -x );
    }
    // Ties: (2j + 1) 2^-19 s is (2j + 1) 5^18 / 2 attoseconds.
    for ( int j{ 0 }; j < 2'000; ++j )
    {
        check( std::ldexp( 2.0 * j + 1.0, -19 ) );
        check( -std::ldexp( 2.0 * j + 1.0, -19 ) );
        check( 12345.0 + std::ldexp( 2.0 * j + 1.0, -19 ) );
    }
    for ( const double x : { 0.0, -0.0, 5e-324, -5e-324, 1e-18, 5e-19, 1.5e-18, 0.1, -0.1, 32.184, 1e9 + 0.5,
                             std::ldexp( 1.0, 63 ) - 1024.0, -( std::ldexp( 1.0, 63 ) - 1024.0 ) } )
    {
        check( x );
    }
    CHECK( failures == 0 );

    CHECK( Duration::nearest( std::ldexp( 1.0, 63 ) ).error() == TimeError::OutOfRange );
    CHECK( Duration::nearest( -std::ldexp( 1.0, 63 ) ).error() == TimeError::OutOfRange );
    CHECK( Duration::nearest( std::numeric_limits< double >::infinity() ).error() == TimeError::NotFinite );
    CHECK( Duration::nearest( std::numeric_limits< double >::quiet_NaN() ).error() == TimeError::NotFinite );
    CHECK( *Duration::nearest( 0.5 ) == Duration::from_milliseconds( 500 ) );
    CHECK( *Duration::nearest( -1.25 ) == Duration::from_milliseconds( -1'250 ) );
}

#endif // __SIZEOF_INT128__

TEST_CASE( "split( nearest( x ) ) returns floor and fraction of x bitwise (spec 0006 eq. (6))", "[time]" )
{
    std::mt19937_64 rng{ 4 };
    std::uniform_int_distribution< std::int64_t > whole{ -1'600'000'000, 1'600'000'000 };
    std::uniform_int_distribution< int > bits{ 0, 18 };
    int failures{ 0 };
    for ( int i{ 0 }; i < 100'000; ++i )
    {
        const int m{ bits( rng ) };
        const std::int64_t limit{ std::int64_t{ 1 } << ( m < 11 ? m : 11 ) };
        std::uniform_int_distribution< std::int64_t > kd{ 0, limit - 1 };
        const double f{ std::ldexp( static_cast< double >( kd( rng ) ), -m ) }; // k 2^-m, k < 2^11
        const double x{ static_cast< double >( whole( rng ) ) + f };
        const auto d{ Duration::nearest( x ) };
        const auto sp{ d->split() };
        failures += ( sp.whole == std::floor( x ) && sp.fraction == x - std::floor( x ) ) ? 0 : 1;
    }
    CHECK( failures == 0 );
}

TEST_CASE( "Duration literals are exact decimal values (spec 0006, Literals)", "[duration]" )
{
    using namespace lunorbit::time_frames::literals;
    using lunorbit::time_frames::detail::duration_literal_value;
    using lunorbit::time_frames::detail::LiteralStatus;

    // Decimal fractions are exact, unlike nearest( 0.1 ).
    static_assert( 0.1_s == Duration::from_attoseconds( 100'000'000'000'000'000 ) );
    static_assert( 0.000000000000000001_s == Duration::from_attoseconds( 1 ) );
    static_assert( 1.5_h == Duration::from_minutes( 90 ) );
    static_assert( 90_min == Duration::from_seconds( 5'400 ) );
    static_assert( 1_day == Duration::from_days( 1 ) && 1.0_day == 86'400_s );
    static_assert( 250_ms == Duration::from_milliseconds( 250 ) );
    static_assert( 2.5_us == Duration::from_nanoseconds( 2'500 ) );
    static_assert( 7_ns == Duration::from_nanoseconds( 7 ) );
    static_assert( 1e-3_s == 1_ms && 2.5e3_ms == 2.5_s && 1E+2_s == 100_s );
    static_assert( 1'000'000_s == Duration::from_seconds( 1'000'000 ) );
    static_assert( -1.25_s == Duration::from_parts( -2, 750'000'000'000'000'000 ) );
    static_assert( 0.1_day == Duration::from_seconds( 8'640 ) );
    static_assert( 0.123456789123456789_min == Duration::from_parts( 7, 407'407'347'407'407'340 ) );
    static_assert( 0_s == Duration{} );

    // Not representable: rejected at compile time (here through the parser itself).
    static_assert( duration_literal_value< '1', 'e', '-', '1', '9' >( 1, 0 ).status == LiteralStatus::TooPrecise );
    static_assert( duration_literal_value< '0', '.', '1' >( 1, -18 ).status == LiteralStatus::TooPrecise );
    static_assert( duration_literal_value< '1', 'e', '1', '9' >( 1, 0 ).status == LiteralStatus::OutOfRange );
    static_assert( duration_literal_value< '9', 'e', '1', '8' >( 1, 0 ).status == LiteralStatus::Ok );
    static_assert( duration_literal_value< '2', 'e', '1', '7' >( 86'400, 0 ).status == LiteralStatus::OutOfRange );
    static_assert( duration_literal_value< '0', 'x', '1', '0' >( 1, 0 ).status == LiteralStatus::NotDecimal );
    static_assert( duration_literal_value< '0', '1', '0' >( 1, 0 ).status == LiteralStatus::NotDecimal );
    SUCCEED();
}

} // namespace lunorbit_unity_id
