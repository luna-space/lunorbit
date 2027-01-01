// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Minimal value-or-error type for tier K (ADR-0008): a subset of the std::expected interface that works
// without exceptions, without allocation and in device code (std::expected does not, ADR-0025).
// Tier K (ADR-0025).
//
// Simplification against std::expected: both the value and the error are stored (no union), so T and E
// must be default-constructible. Tier-K values are small (states, counts, indices), so the extra
// storage is irrelevant. Accessing value() of an error, or error() of a value, is a precondition
// violation (unchecked for now; LUNORBIT_EXPECTS later, ADR-0008 item 4).
//
// Status-only results are [[nodiscard]] error enums with an `ok` enumerator.

#include <type_traits>
#include <utility>

#include "lunorbit/config.hpp"

namespace lunorbit
{

template< class E >
struct Unexpected
{
    E error;
};

template< class E >
Unexpected( E ) -> Unexpected< E >;

// (A static_assert rather than a requires-clause: Expected< C, E > may be named inside class C, where C
// is still incomplete, e.g. as the return type of a static factory.)
template< class T, class E >
class [[nodiscard]] Expected
{
    static_assert( std::is_default_constructible_v< T > && std::is_default_constructible_v< E > );

public:
    using value_type = T;
    using error_type = E;

    // Implicit, like std::expected: `return value;` and `return Unexpected{ error };`.
    // NOLINTNEXTLINE(google-explicit-constructor,hicpp-explicit-conversions)
    LUNORBIT_HD constexpr Expected( T value ) noexcept( std::is_nothrow_move_constructible_v< T > )
        : value_{ std::move( value ) }
        , has_value_{ true }
    {
    }

    // NOLINTNEXTLINE(google-explicit-constructor,hicpp-explicit-conversions)
    LUNORBIT_HD constexpr Expected( Unexpected< E > unexpected ) noexcept
        : error_{ std::move( unexpected.error ) }
    {
    }

    [[nodiscard]] LUNORBIT_HD constexpr bool has_value() const noexcept { return has_value_; }

    LUNORBIT_HD constexpr explicit operator bool() const noexcept { return has_value_; }

    [[nodiscard]] LUNORBIT_HD constexpr T& value() & noexcept { return value_; }

    [[nodiscard]] LUNORBIT_HD constexpr const T& value() const& noexcept { return value_; }

    [[nodiscard]] LUNORBIT_HD constexpr T&& value() && noexcept { return std::move( value_ ); }

    [[nodiscard]] LUNORBIT_HD constexpr const E& error() const noexcept { return error_; }

    LUNORBIT_HD constexpr T& operator*() & noexcept { return value_; }

    LUNORBIT_HD constexpr const T& operator*() const& noexcept { return value_; }

    LUNORBIT_HD constexpr T* operator->() noexcept { return &value_; }

    LUNORBIT_HD constexpr const T* operator->() const noexcept { return &value_; }

private:
    T value_{};
    E error_{};
    bool has_value_{ false };
};

} // namespace lunorbit
