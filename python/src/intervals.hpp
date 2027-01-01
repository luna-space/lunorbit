// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// An interval set of epochs for Python (spec 0042 section 4.3, part 2): intervals in time order, none touching
// another, each longer than nothing. Its ends are the epochs given, each in its own scale: the operations choose
// among them and compare them as two Epochs compare (epoch.hpp's `compare`), so they are exact where those are.
// intervals.cpp binds the class; the flight's `intervals` and `span` give one (scenario.cpp).
#pragma once

#include <algorithm>
#include <compare>
#include <cstddef>
#include <iterator>
#include <utility>
#include <vector>

#include "lunorbit/time_frames/epoch.hpp"

#include "epoch.hpp"

namespace lunorbit_python
{

struct PyIntervals
{
    using Interval = std::pair< PyEpoch, PyEpoch >;

    std::vector< Interval > intervals{}; // NOLINT(readability-redundant-member-init)
};

[[nodiscard]] inline bool before( const PyEpoch& a, const PyEpoch& b )
{
    return std::is_lt( compare( a, b ) );
}

// From pairs in any order: one that ends where it starts or before left out, those that overlap or touch joined.
[[nodiscard]] inline PyIntervals intervals_of( std::vector< PyIntervals::Interval > pairs )
{
    using Interval = PyIntervals::Interval;
    std::erase_if( pairs, []( const Interval& p ) { return !before( p.first, p.second ); } );
    std::ranges::stable_sort(
        pairs, []( const Interval& a, const Interval& b ) { return before( a.first, b.first ); } );
    PyIntervals out;
    for ( const Interval& p : pairs )
    {
        if ( out.intervals.empty() || before( out.intervals.back().second, p.first ) )
        {
            out.intervals.push_back( p );
        }
        else if ( before( out.intervals.back().second, p.second ) )
        {
            out.intervals.back().second = p.second;
        }
    }
    return out;
}

// The engine's intervals (TDB), already in order and apart.
template< class Found >
[[nodiscard]] PyIntervals engine_intervals( const Found& found )
{
    PyIntervals out;
    out.intervals.reserve( found.size() );
    for ( const auto& i : found )
    {
        out.intervals.emplace_back( python_epoch( i.start ), python_epoch( i.end ) );
    }
    return out;
}

// The epochs in either.
[[nodiscard]] inline PyIntervals either( const PyIntervals& a, const PyIntervals& b )
{
    std::vector< PyIntervals::Interval > all = a.intervals;
    all.insert( all.end(), b.intervals.begin(), b.intervals.end() );
    return intervals_of( std::move( all ) );
}

// The epochs in both; a single epoch in common is no interval.
[[nodiscard]] inline PyIntervals both( const PyIntervals& a, const PyIntervals& b )
{
    PyIntervals out;
    std::size_t i = 0;
    std::size_t j = 0;
    while ( i < a.intervals.size() && j < b.intervals.size() )
    {
        const PyIntervals::Interval& x = a.intervals[i];
        const PyIntervals::Interval& y = b.intervals[j];
        const PyEpoch& from = before( x.first, y.first ) ? y.first : x.first;
        const PyEpoch& to = before( y.second, x.second ) ? y.second : x.second;
        if ( before( from, to ) )
        {
            out.intervals.emplace_back( from, to );
        }
        ( before( x.second, y.second ) ? i : j ) += 1;
    }
    return out;
}

// The epochs in `a` and not in `b`; a single epoch left is no interval.
[[nodiscard]] inline PyIntervals without( const PyIntervals& a, const PyIntervals& b )
{
    PyIntervals out;
    std::size_t j = 0;
    for ( const PyIntervals::Interval& x : a.intervals )
    {
        // What ends at or before x's start takes nothing of it, nor of a later one.
        while ( j < b.intervals.size() && !before( x.first, b.intervals[j].second ) )
        {
            ++j;
        }
        PyEpoch from = x.first;
        for ( std::size_t k = j; k < b.intervals.size() && before( b.intervals[k].first, x.second ); ++k )
        {
            if ( before( from, b.intervals[k].first ) )
            {
                out.intervals.emplace_back( from, b.intervals[k].first );
            }
            if ( before( from, b.intervals[k].second ) )
            {
                from = b.intervals[k].second;
            }
        }
        if ( before( from, x.second ) )
        {
            out.intervals.emplace_back( from, x.second );
        }
    }
    return out;
}

// Whether an epoch is in the set: an interval's two ends are.
[[nodiscard]] inline bool holds( const PyIntervals& s, const PyEpoch& t )
{
    // The first interval that starts after the epoch: the one before it is the only one that can hold it.
    const auto after = std::ranges::upper_bound( s.intervals, t, before, &PyIntervals::Interval::first );
    return after != s.intervals.begin() && !before( std::prev( after )->second, t );
}

// An interval's length [s], in its end's scale (as the difference of two Epochs).
[[nodiscard]] inline double length( const PyIntervals::Interval& i )
{
    return ( i.second.offset - in_scale( i.first, i.second.scale ).offset ).to_seconds();
}

[[nodiscard]] inline bool same( const PyIntervals& a, const PyIntervals& b )
{
    return std::ranges::equal(
        a.intervals, b.intervals, []( const PyIntervals::Interval& x, const PyIntervals::Interval& y )
        { return std::is_eq( compare( x.first, y.first ) ) && std::is_eq( compare( x.second, y.second ) ); } );
}

} // namespace lunorbit_python
