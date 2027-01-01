// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A complex-step scalar for derivative checks (spec 0001 acceptance test 3): f'(x) = Im f( x + i h ) / h for
// analytic f, exact to rounding with h = 1e-200. Wraps std::complex< double > to satisfy the Real concept
// (comparisons on real parts) and Eigen's NumTraits. Test support only; valid for analytic model code (no
// abs or branches on the perturbed variable).
#include <complex>
#include <concepts>

#include <Eigen/Core>

#include "lunorbit/math/real.hpp"

namespace lunorbit::dynamics::test
{

struct CStep
{
    std::complex< double > z{};

    constexpr CStep() = default;

    // NOLINTNEXTLINE(google-explicit-constructor,hicpp-explicit-conversions): exact, like Dual from double
    constexpr CStep( double x )
        : z{ x }
    {
    }

    explicit constexpr CStep( std::complex< double > w )
        : z{ w }
    {
    }

    template< std::integral I >
    explicit constexpr CStep( I i )
        : z{ static_cast< double >( i ) }
    {
    }

    friend CStep operator-( const CStep& a ) { return CStep{ -a.z }; }
    friend CStep operator+( const CStep& a, const CStep& b ) { return CStep{ a.z + b.z }; }
    friend CStep operator-( const CStep& a, const CStep& b ) { return CStep{ a.z - b.z }; }
    friend CStep operator*( const CStep& a, const CStep& b ) { return CStep{ a.z * b.z }; }
    friend CStep operator/( const CStep& a, const CStep& b ) { return CStep{ a.z / b.z }; }
    CStep& operator+=( const CStep& b ) { return *this = *this + b; }
    CStep& operator-=( const CStep& b ) { return *this = *this - b; }
    CStep& operator*=( const CStep& b ) { return *this = *this * b; }
    CStep& operator/=( const CStep& b ) { return *this = *this / b; }
    friend bool operator<( const CStep& a, const CStep& b ) { return a.z.real() < b.z.real(); }
    friend bool operator<=( const CStep& a, const CStep& b ) { return a.z.real() <= b.z.real(); }
    friend bool operator>( const CStep& a, const CStep& b ) { return a.z.real() > b.z.real(); }
    friend bool operator>=( const CStep& a, const CStep& b ) { return a.z.real() >= b.z.real(); }
    friend bool operator==( const CStep& a, const CStep& b ) { return a.z == b.z; }
};

} // namespace lunorbit::dynamics::test

template<>
struct lunorbit::math::RealTraits< lunorbit::dynamics::test::CStep >
{
    using C = lunorbit::dynamics::test::CStep;
    static constexpr bool is_real = true;
    using Primal = double;
    using Mask = bool;

    static double primal( const C& x ) noexcept { return x.z.real(); }
    static C select( bool m, const C& a, const C& b ) noexcept { return m ? a : b; }
    static C square( const C& x ) noexcept { return x * x; }
    static C cube( const C& x ) noexcept { return x * x * x; }
    static C sqrt( const C& x ) noexcept { return C{ std::sqrt( x.z ) }; }
    static C cbrt( const C& x ) noexcept { return C{ std::pow( x.z, 1.0 / 3.0 ) }; }
    static C sin( const C& x ) noexcept { return C{ std::sin( x.z ) }; }
    static C cos( const C& x ) noexcept { return C{ std::cos( x.z ) }; }
    static C tan( const C& x ) noexcept { return C{ std::tan( x.z ) }; }
    static C asin( const C& x ) noexcept { return C{ std::asin( x.z ) }; }
    static C acos( const C& x ) noexcept { return C{ std::acos( x.z ) }; }
    static C atan( const C& x ) noexcept { return C{ std::atan( x.z ) }; }
    static C exp( const C& x ) noexcept { return C{ std::exp( x.z ) }; }
    static C log( const C& x ) noexcept { return C{ std::log( x.z ) }; }
    static C abs( const C& x ) noexcept { return x.z.real() < 0.0 ? -x : x; }
    static C atan2( const C& y, const C& x ) noexcept { return C{ std::atan( y.z / x.z ) }; } // right half-plane
    static C pow( const C& x, double p ) noexcept { return C{ std::pow( x.z, p ) }; }
};

template<>
struct Eigen::NumTraits< lunorbit::dynamics::test::CStep > : Eigen::NumTraits< double >
{
    using Real = lunorbit::dynamics::test::CStep;
    using NonInteger = Real;
    using Nested = Real;
    using Literal = Real;

    enum // NOLINT(cppcoreguidelines-use-enum-class,performance-enum-size): Eigen requires an unscoped int enum
    {
        IsComplex = 0,
        IsInteger = 0,
        IsSigned = 1,
        RequireInitialization = 1,
        ReadCost = 2,
        AddCost = 2,
        MulCost = 6
    };
};

static_assert( lunorbit::math::Real< lunorbit::dynamics::test::CStep > );
