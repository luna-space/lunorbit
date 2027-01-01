// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Mean elements by numerical averaging (spec 0021 (3), (4)), tier H: the osculating elements of a stored solution
// averaged over one nodal period, from an ascending node to the next. The average removes the short-period terms
// of every force in the solution's model and needs no theory. The node and the argument of latitude run on during
// the period: their averages are the values, at the middle of the period, of the straight lines fitted to them.
//
// With a solution in dual numbers the averages carry the partials of the whole definition: the integrand's, and
// those of the two node epochs, which move with the variables (t_node' = -z' / vz at z = 0):
//
//   mean = ( F + f( t2 ) d2 - f( t1 ) d1 ) / ( T + d2 - d1 ),   F = int f dt over [ t1, t2 ] held fixed,
//
// d1, d2 the node epochs' derivative parts (value 0) and T = t2 - t1.
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

struct MeanOptions
{
    int panels{ 96 };               // Gauss-Legendre panels of 8 nodes over the period
    double event_tolerance{ 1e-9 }; // accuracy of the node epochs [s]
};

// Spec 0021 (3), (4).
template< math::Real T, time_frames::TimeScale S >
struct MeanElements
{
    Elements< T > elements;        // the averages; raan and u belong to `epoch`, u counted from the first node
    time_frames::Epoch< S > epoch; // the middle of the period
    time_frames::Epoch< S > start; // the ascending node the period starts at
    time_frames::Epoch< S > end;   // the next ascending node
    T period{};                    // the nodal period [s]
};

namespace detail::mean_elements_impl
{

// The 8-point Gauss-Legendre rule on [ -1, 1 ] (exact to degree 15): the positive nodes and their weights.
inline constexpr std::array< double, 4 > gauss_nodes{ 0.18343464249564978, 0.525532409916329, 0.7966664774136267,
                                                      0.9602898564975362 };
inline constexpr std::array< double, 4 > gauss_weights{ 0.36268378337836166, 0.3137066458778869, 0.22238103445337443,
                                                        0.10122853629037706 };

inline constexpr std::size_t element_count = 6;

// The elements as an array, with the node within half a turn of `raan_near` and the argument of latitude in
// [ 0, 2 pi ) (the choices are by value: tier H).
template< math::Real T >
[[nodiscard]] std::array< T, element_count > unwrapped( const Elements< T >& el, double raan_near )
{
    constexpr double two_pi = 2.0 * std::numbers::pi;
    const double turns = std::round( ( math::primal( el.raan ) - raan_near ) / two_pi );
    const double u_shift = math::primal( el.u ) < 0.0 ? two_pi : 0.0;
    return { el.a, el.ex, el.ey, el.i, el.raan - turns * two_pi, el.u + u_shift };
}

[[nodiscard]] inline Error failed( std::string message )
{
    return Error{ .component = "dynamics.mean_elements", .message = std::move( message ) };
}

// The first two ascending nodes of the solution at or after an epoch.
template< math::Real T, time_frames::TimeScale S >
[[nodiscard]] std::expected< std::array< Found< S >, 2 >, Error > period_nodes(
    const Solution< T, 6, S >& sol, const time_frames::Epoch< S >& after, double tolerance )
{
    const auto height = []( const auto& x ) { return x[2]; };
    const auto found = find_events( sol, height, Crossing::Rising, tolerance );
    if ( !found )
    {
        return std::unexpected{ found.error() };
    }
    std::vector< Found< S > > nodes;
    for ( const auto& node : *found )
    {
        if ( !( node.t < after ) )
        {
            nodes.push_back( node );
        }
    }
    if ( nodes.size() < 2 )
    {
        return std::unexpected{ failed( "the solution holds no full nodal period from the epoch on" ) };
    }
    return std::array< Found< S >, 2 >{ nodes[0], nodes[1] };
}

// The integrals of the unwrapped elements over [ t1, t1 + period ] (seconds since the solution's origin), by
// `panels` Gauss-Legendre panels on the dense output. `like` gives the sums their shape.
template< math::Real T, time_frames::TimeScale S >
[[nodiscard]] std::expected< std::array< T, element_count >, Error > integrals(
    const Solution< T, 6, S >& sol, double mu, double t1, double period, int panels, double raan_near,
    const std::array< T, element_count >& like )
{
    const double width = period / panels;
    std::array< T, element_count > sums = like;
    for ( auto& sum : sums )
    {
        sum = sum * 0.0;
    }
    for ( int panel = 0; panel < panels; ++panel )
    {
        const double middle = t1 + ( panel + 0.5 ) * width;
        for ( std::size_t j = 0; j < 2 * gauss_nodes.size(); ++j )
        {
            const double node = ( j % 2 == 0 ? -1.0 : 1.0 ) * gauss_nodes[j / 2];
            const auto x = sol.state( middle + node * 0.5 * width );
            if ( !x )
            {
                return std::unexpected{ x.error() };
            }
            const auto values = unwrapped( elements( *x, mu ), raan_near );
            for ( std::size_t k = 0; k < element_count; ++k )
            {
                sums[k] += values[k] * ( gauss_weights[j / 2] * 0.5 * width );
            }
        }
    }
    return sums;
}

} // namespace detail::mean_elements_impl

// Spec 0021 (3), (4): the mean elements over the first nodal period of the solution that starts at or after
// `after`, for the gravitational parameter mu. The solution must hold two ascending nodes from there on.
template< math::Real T, time_frames::TimeScale S >
[[nodiscard]] std::expected< MeanElements< T, S >, Error > mean_elements(
    const Solution< T, 6, S >& sol, double mu, const time_frames::Epoch< S >& after, const MeanOptions& options = {} )
{
    namespace impl = detail::mean_elements_impl;
    if ( options.panels < 1 )
    {
        return std::unexpected{ impl::failed( "panels must be at least 1" ) };
    }
    const auto nodes = impl::period_nodes( sol, after, options.event_tolerance );
    if ( !nodes )
    {
        return std::unexpected{ nodes.error() };
    }
    const double period = ( *nodes )[1].time - ( *nodes )[0].time;
    const auto x1 = sol.state( ( *nodes )[0].t );
    const auto x2 = sol.state( ( *nodes )[1].t );
    const auto half = time_frames::Duration::nearest( 0.5 * period );
    if ( !x1 || !x2 || !half )
    {
        return std::unexpected{ impl::failed( "the nodes' states cannot be read from the solution" ) };
    }
    const Elements< T > at1 = elements( *x1, mu );
    const Elements< T > at2 = elements( *x2, mu );
    const double raan_near = math::primal( at1.raan );
    // The ends: u is 0 at the first node and a full turn at the second, whatever sign rounding leaves it.
    std::array< T, impl::element_count > start = impl::unwrapped( at1, raan_near );
    std::array< T, impl::element_count > last = impl::unwrapped( at2, raan_near );
    start[5] = at1.u;
    last[5] = at2.u + 2.0 * std::numbers::pi;
    const auto sums = impl::integrals( sol, mu, ( *nodes )[0].time, period, options.panels, raan_near, start );
    if ( !sums )
    {
        return std::unexpected{ sums.error() };
    }
    // The node epochs' derivative parts: z( t_node ) = 0 gives t_node' = -z' / vz.
    const T d1 = ( ( *x1 )[2] - math::primal( ( *x1 )[2] ) ) / ( -math::primal( ( *x1 )[5] ) );
    const T d2 = ( ( *x2 )[2] - math::primal( ( *x2 )[2] ) ) / ( -math::primal( ( *x2 )[5] ) );
    const T length = period + d2 - d1;
    std::array< T, impl::element_count > mean = *sums;
    for ( std::size_t k = 0; k < impl::element_count; ++k )
    {
        mean[k] = ( ( *sums )[k] + last[k] * d2 - start[k] * d1 ) / length;
    }
    return MeanElements< T, S >{
        .elements =
            Elements< T >{ .a = mean[0], .ex = mean[1], .ey = mean[2], .i = mean[3], .raan = mean[4], .u = mean[5] },
        .epoch = ( *nodes )[0].t + *half,
        .start = ( *nodes )[0].t,
        .end = ( *nodes )[1].t,
        .period = length,
    };
}

// The mean elements over the solution's first nodal period.
template< math::Real T, time_frames::TimeScale S >
[[nodiscard]] std::expected< MeanElements< T, S >, Error > mean_elements(
    const Solution< T, 6, S >& sol, double mu, const MeanOptions& options = {} )
{
    return mean_elements( sol, mu, sol.origin, options );
}

} // namespace lunorbit::dynamics
