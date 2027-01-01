// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// std::format support for lunorbit-dynamics types (tier H).
//
//   std::println( "{}", IntegrationStatus::TooManySteps );   // maximum number of steps exceeded
//   std::println( "{}", r.error() );                        // the dynamics failed: no segment covers the epoch
#include <format>
#include <string>
#include <string_view>

#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/model.hpp"

template<>
struct std::formatter< lunorbit::dynamics::IntegrationStatus, char > : std::formatter< std::string_view, char >
{
    auto format( lunorbit::dynamics::IntegrationStatus s, std::format_context& ctx ) const
    {
        return std::formatter< std::string_view, char >::format( describe( s ), ctx );
    }
};

template<>
struct std::formatter< lunorbit::dynamics::ModelError, char > : std::formatter< std::string_view, char >
{
    auto format( const lunorbit::dynamics::ModelError& e, std::format_context& ctx ) const
    {
        return std::formatter< std::string_view, char >::format( describe( e ), ctx );
    }
};

// The status, and the dynamics' own error when the dynamics failed (its describe() is found by
// argument-dependent lookup, as in to_error).
template< class E >
// NOLINTNEXTLINE(bugprone-std-namespace-modification): allowed for program-defined types ([format.formatter.spec])
struct std::formatter< lunorbit::dynamics::IntegrationError< E >, char > : std::formatter< std::string_view, char >
{
    auto format( const lunorbit::dynamics::IntegrationError< E >& e, std::format_context& ctx ) const
    {
        std::string text{ describe( e.status ) };
        if ( e.status == lunorbit::dynamics::IntegrationStatus::DynamicsFailed )
        {
            text += ": ";
            text += describe( e.dynamics );
        }
        return std::formatter< std::string_view, char >::format( text, ctx );
    }
};
