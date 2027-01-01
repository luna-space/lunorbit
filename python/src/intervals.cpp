// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python's interval sets (spec 0042 section 4.3, part 2): the class `Intervals` of intervals.hpp, in the native
// module `lunorbit.trajectory` beside the flight that gives them; `lunorbit.events` shows it.
#include "intervals.hpp"

#include <cstddef>
#include <format>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <nanobind/eigen/dense.h>
#include <nanobind/make_iterator.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "common.hpp"
#include "epoch.hpp"

namespace lunorbit_python
{
// The file's own names in a namespace of their own: in a unity build (LUNORBIT_UNITY_BUILD) lunorbit_unity_id is a name
// of this file's, so that the bindings' helpers do not meet; the module's entry points forward to them below.
namespace lunorbit_unity_id
{
namespace
{

using namespace nb::literals;
using Interval = PyIntervals::Interval;
using TdbEpochs = EpochList< lunorbit::time_frames::TimeScale::TDB >;

// An end as it is given: an Epoch, kept in its scale, or its text.
[[nodiscard]] PyEpoch end_of( nb::handle given )
{
    if ( nb::isinstance< PyEpoch >( given ) )
    {
        return nb::cast< PyEpoch >( given );
    }
    if ( nb::isinstance< nb::str >( given ) )
    {
        const auto e = parse_epoch_text( nb::cast< std::string >( given ) );
        if ( !e )
        {
            throw nb::value_error( e.error().c_str() );
        }
        return *e;
    }
    throw nb::type_error( "an interval's end is an Epoch or its text" );
}

[[nodiscard]] PyIntervals from_pairs( nb::handle pairs )
{
    if ( nb::isinstance< PyIntervals >( pairs ) )
    {
        return nb::cast< PyIntervals >( pairs );
    }
    std::vector< Interval > given;
    for ( const nb::handle pair : nb::iter( pairs ) )
    {
        if ( nb::isinstance< nb::str >( pair ) || !nb::hasattr( pair, "__len__" ) || nb::len( pair ) != 2 )
        {
            throw nb::type_error( "an interval is a (start, end) pair of epochs" );
        }
        Interval i{ end_of( pair[0] ), end_of( pair[1] ) };
        if ( before( i.second, i.first ) )
        {
            throw nb::value_error(
                std::format(
                    "an interval ends before it starts: {} to {}", epoch_text( i.first ), epoch_text( i.second ) )
                    .c_str() );
        }
        given.push_back( std::move( i ) );
    }
    return intervals_of( std::move( given ) );
}

[[nodiscard]] std::string described( const PyIntervals& s )
{
    constexpr std::size_t shown = 4;
    std::string out = "Intervals([";
    for ( std::size_t k = 0; k < s.intervals.size() && k < shown; ++k )
    {
        out += std::format(
            "{}('{}', '{}')", k == 0 ? "" : ", ", brief_text( s.intervals[k].first ),
            brief_text( s.intervals[k].second ) );
    }
    if ( s.intervals.size() > shown )
    {
        out += std::format( ", ... {} in all", s.intervals.size() );
    }
    return out + "])";
}

void bind_intervals( nb::module_& m )
{
    nb::class_< PyIntervals >(
        m, "Intervals",
        "A set of epochs as intervals in time order, none touching another, each longer than nothing (spec 0042 "
        "section 4.3): when a flight is in sunlight, in a station's view, within a range. An interval is a (start, "
        "end) pair of Epochs, both in the set; `a | b`, `a & b` and `a - b` are the epochs in either, in both, and in "
        "`a` and not in `b` (a single epoch left over is no interval). The ends are the epochs given, compared as "
        "Epochs are." )
        .def(
            "__init__", []( PyIntervals* self, nb::handle pairs ) { new ( self ) PyIntervals{ from_pairs( pairs ) }; },
            "pairs"_a = nb::tuple(),
            nb::sig(
                "def __init__(self, pairs: collections.abc.Iterable[tuple[lunorbit._lunorbit.Epoch | str, "
                "lunorbit._lunorbit.Epoch | str]] = ()) -> None" ),
            "From (start, end) pairs of epochs or their texts, the pairs in any order: those that overlap or touch "
            "are joined, one that ends where it starts is left out, one that ends before it starts is an error." )
        .def( "__len__", []( const PyIntervals& s ) { return s.intervals.size(); } )
        .def(
            "__getitem__",
            []( const PyIntervals& s, std::ptrdiff_t k )
            {
                const auto n = static_cast< std::ptrdiff_t >( s.intervals.size() );
                if ( k < -n || k >= n )
                {
                    throw nb::index_error( std::format( "interval {} of {}", k, n ).c_str() );
                }
                return s.intervals[static_cast< std::size_t >( k < 0 ? k + n : k )];
            },
            "index"_a, "Interval `index` in time order: its (start, end)." )
        .def(
            "__iter__",
            []( const PyIntervals& s )
            {
                return nb::make_iterator(
                    nb::type< PyIntervals >(), "iterator", s.intervals.begin(), s.intervals.end() );
            },
            nb::keep_alive< 0, 1 >() )
        .def(
            "__or__", []( const PyIntervals& a, const PyIntervals& b ) { return either( a, b ); }, "other"_a,
            nb::is_operator(), "The epochs in either." )
        .def(
            "__and__", []( const PyIntervals& a, const PyIntervals& b ) { return both( a, b ); }, "other"_a,
            nb::is_operator(), "The epochs in both." )
        .def(
            "__sub__", []( const PyIntervals& a, const PyIntervals& b ) { return without( a, b ); }, "other"_a,
            nb::is_operator(), "The epochs in this set and not in the other." )
        .def(
            "__eq__", []( const PyIntervals& a, const PyIntervals& b ) { return same( a, b ); }, "other"_a,
            nb::is_operator(), "The same intervals: each end the same instant." )
        .def(
            "__contains__", []( const PyIntervals& s, nb::handle epoch ) { return holds( s, end_of( epoch ) ); },
            "epoch"_a, nb::sig( "def __contains__(self, epoch: lunorbit._lunorbit.Epoch | str) -> bool" ),
            "Whether an epoch is in the set (an interval's ends are)." )
        .def(
            "contains",
            []( const PyIntervals& s, const TdbEpochs& epochs )
            {
                Eigen::Array< bool, Eigen::Dynamic, 1 > out( static_cast< Eigen::Index >( epochs.epochs.size() ) );
                for ( std::size_t k = 0; k < epochs.epochs.size(); ++k )
                {
                    out( static_cast< Eigen::Index >( k ) ) = holds( s, python_epoch( epochs.epochs[k] ) );
                }
                return out;
            },
            "epochs"_a, "Whether each of many epochs (a list, or a grid) is in the set: an array of booleans." )
        .def(
            "durations",
            []( const PyIntervals& s )
            {
                Eigen::VectorXd out( static_cast< Eigen::Index >( s.intervals.size() ) );
                for ( std::size_t k = 0; k < s.intervals.size(); ++k )
                {
                    out( static_cast< Eigen::Index >( k ) ) = length( s.intervals[k] );
                }
                return out;
            },
            "Each interval's length [s], an array." )
        .def(
            "total",
            []( const PyIntervals& s )
            {
                double sum = 0.0;
                for ( const Interval& i : s.intervals )
                {
                    sum += length( i );
                }
                return sum;
            },
            "The intervals' lengths together [s]." )
        .def(
            "lasting",
            []( const PyIntervals& s, double seconds )
            {
                PyIntervals out;
                for ( const Interval& i : s.intervals )
                {
                    if ( length( i ) >= seconds )
                    {
                        out.intervals.push_back( i );
                    }
                }
                return out;
            },
            "seconds"_a, "Those of its intervals at least `seconds` long." )
        .def( "__repr__", &described );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_intervals( nb::module_& m )
{
    lunorbit_unity_id::bind_intervals( m );
}

} // namespace lunorbit_python
