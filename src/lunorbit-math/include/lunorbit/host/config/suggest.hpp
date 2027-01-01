// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// "Did you mean" for configuration files (spec 0032 increment 1.4), tier H: the candidate nearest to a word that is
// not known, for the messages of unknown keys, types, choices and names.
#include <algorithm>
#include <cstddef>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace lunorbit::config
{

// The optimal string alignment distance: insertions, deletions, substitutions and transpositions of neighbours,
// each 1 (Damerau-Levenshtein without edits of a substring twice).
[[nodiscard]] inline std::size_t edit_distance( std::string_view a, std::string_view b )
{
    const std::size_t n = a.size();
    const std::size_t m = b.size();
    // Three rows: two before and this one.
    std::vector< std::size_t > before( m + 1 );
    std::vector< std::size_t > last( m + 1 );
    std::vector< std::size_t > row( m + 1 );
    for ( std::size_t j = 0; j <= m; ++j )
    {
        last[j] = j;
    }
    for ( std::size_t i = 1; i <= n; ++i )
    {
        row[0] = i;
        for ( std::size_t j = 1; j <= m; ++j )
        {
            const std::size_t cost = a[i - 1] == b[j - 1] ? 0 : 1;
            row[j] = std::min( { last[j] + 1, row[j - 1] + 1, last[j - 1] + cost } );
            if ( i > 1 && j > 1 && a[i - 1] == b[j - 2] && a[i - 2] == b[j - 1] )
            {
                row[j] = std::min( row[j], before[j - 2] + 1 );
            }
        }
        before.swap( last );
        last.swap( row );
    }
    return last[m];
}

// The candidate nearest to word, if one is near: at a distance of at most 2 and less than half the word's length
// (so that short words are not "corrected" into others). The first of equally near ones.
template< class Range >
[[nodiscard]] std::optional< std::string > nearest( std::string_view word, const Range& candidates )
{
    std::optional< std::string > best;
    std::size_t best_distance = 3;
    for ( const auto& candidate : candidates )
    {
        const std::string_view c{ candidate };
        const std::size_t d = edit_distance( word, c );
        if ( d > 0 && d < best_distance && 2 * d < word.size() )
        {
            best = std::string{ c };
            best_distance = d;
        }
    }
    return best;
}

// "; did you mean 'x'?" or nothing, to end a message.
template< class Range >
[[nodiscard]] std::string did_you_mean( std::string_view word, const Range& candidates )
{
    const auto n = nearest( word, candidates );
    return n ? std::format( "; did you mean '{}'?", *n ) : std::string{};
}

} // namespace lunorbit::config
