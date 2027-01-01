// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Tier-H error type (ADR-0008): returned as std::expected< T, lunorbit::Error > by host-side functions.
// Carries flight-dynamics context as text (component, file, body, epoch), and for errors about a
// description, the entry and its place in a file (spec 0007, "Files and API parity").

#include <format>
#include <string>
#include <string_view>

namespace lunorbit
{

// Explicit {} so that designated initialisers may omit the optional members.
// NOLINTBEGIN(readability-redundant-member-init)
struct Error
{
    std::string component; // e.g. "time_frames.spk"
    std::string message;   // what failed, with context (file, bodies, epoch)
    std::string path{};    // the description entry, e.g. "dynamics.forces[2].body"; empty: none
    std::string source{};  // where that entry is in a file, "model.yaml:41:13"; empty: not from a file
};
// NOLINTEND(readability-redundant-member-init)

} // namespace lunorbit

// "[source: ]component: [path: ]message"; width and alignment as for strings ({:<40}).
template<>
struct std::formatter< lunorbit::Error, char > : std::formatter< std::string_view, char >
{
    auto format( const lunorbit::Error& e, std::format_context& ctx ) const
    {
        std::string text;
        if ( !e.source.empty() )
        {
            text += e.source + ": ";
        }
        text += e.component + ": ";
        if ( !e.path.empty() )
        {
            text += e.path + ": ";
        }
        text += e.message;
        return std::formatter< std::string_view, char >::format( text, ctx );
    }
};
