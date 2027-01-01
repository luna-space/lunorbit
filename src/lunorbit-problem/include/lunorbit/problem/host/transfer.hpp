// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The fastest low-thrust transfer on the averaged dynamics (spec 0028 increment 2, (12) to (14)), tier H: the averaged
// state propagated in normalised time s = ( t - t0 ) / T, so that the duration T is a parameter of the rates; the
// costates at K nodes uniform in s, linear between them, the costate of ln p fixed (the gauge); the unknowns the other
// four costates at each node and T, the constraints the final mean a, f, g and tan^2( i / 2 ) (the node and the phase
// free), the objective T. Solved by spec 0021's SQP with the partials by dual numbers through the propagation.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/eckstein_ustinov.hpp"
#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/averaged.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/steered.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/problem/host/dense.hpp"
#include "lunorbit/problem/host/sqp.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// The target's mean elements (spec 0028 (14), (25)): the semi-major axis [km], the eccentricity and the inclination
// [rad], each with its tolerance; the argument of perigee and the node [rad] where given, else free (NaN). The phase is
// free. An equatorial target ( i = 0 ) has no node: its argument of perigee is the longitude of perigee. The node and
// the argument of perigee are the target's at the start; they drift at node_rate and perigee_rate [rad/s] (spec 0028
// (39): its J2 rates, `j2_rates`; zero: a fixed plane). Spec 0028 (58): a, e and i each given, free (NaN, no range) or
// within a range (NaN, its min and max given: the collocation's only); a boundary of either end (the start's too).
struct TransferTarget
{
    double a{ 0.0 };
    double e{ 0.0 };
    double i{ 0.0 };
    double aop{ std::numeric_limits< double >::quiet_NaN() };
    double raan{ std::numeric_limits< double >::quiet_NaN() };
    double tolerance_a{ 1e-3 }; // km: 1 m
    double tolerance_e{ 1e-6 };
    double tolerance_i{ 1e-6 }; // rad
    double node_rate{ 0.0 };    // rad/s
    double perigee_rate{ 0.0 }; // rad/s
    double a_min{ std::numeric_limits< double >::quiet_NaN() };
    double a_max{ std::numeric_limits< double >::quiet_NaN() };
    double e_min{ std::numeric_limits< double >::quiet_NaN() };
    double e_max{ std::numeric_limits< double >::quiet_NaN() };
    double i_min{ std::numeric_limits< double >::quiet_NaN() };
    double i_max{ std::numeric_limits< double >::quiet_NaN() };
};

// Spec 0028 (58): a row of a boundary that is a range: its function equals a slack unknown within [ lower, upper ],
// of the scale that makes the slack's column like the row's others (a's in km; tan^2( i / 2 ) and e^2 of 1: with the
// range's own size, 0.0025 for e at most 0.05, the slack's column was 400 times weaker and GTO to GEO stalled).
struct BoundaryRange
{
    std::size_t row{ 0 };
    double lower{ 0.0 };
    double upper{ 0.0 };
    double scale{ 1.0 };
};

// Spec 0028 (82): the functions a path constraint bounds at every point of the transfer.
enum class PathFunction : std::uint8_t
{
    PerigeeRadius, // p / ( 1 + e ) [km], e smoothed at the circle
    ApogeeRadius,  // p / ( 1 - e ) [km], e smoothed at the circle
    SemiMajorAxis, // p / ( 1 - f^2 - g^2 ) [km]
    Eccentricity,  // its row e^2 = f^2 + g^2
    Inclination,   // its row tan^2( i / 2 ) = h^2 + k^2
    SunAngle,      // (88) to (90): the thrust's line at least `min` [rad] off the Sun's over each point's revolution;
                   // its row the aggregate of cos^2 of the angle (not a function of the state alone)
};

// Spec 0028 (82): a path constraint, its function within [ min, max ] at every point (NaN: that side open; the radii
// and a in km, the eccentricity as it is, the inclination in rad). (91), revision 31: or at places of its own, shares
// of the transfer's normalised time in [ 0, 1 ] (none: every point, and for SunAngle (90)'s six a interval too).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct PathConstraint
{
    PathFunction function{ PathFunction::PerigeeRadius };
    double min{ std::numeric_limits< double >::quiet_NaN() };
    double max{ std::numeric_limits< double >::quiet_NaN() };
    double margin{ 2.0 * std::numbers::pi / 180.0 }; // (89): SunAngle's margin mu [rad] (its aggregate's sharpness)
    std::vector< double > places{};
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0028 (82): a path constraint's name, its rows' family in the problem ("path.<name>[k]").
[[nodiscard]] constexpr std::string_view path_name( PathFunction f ) noexcept
{
    switch ( f )
    {
    case PathFunction::PerigeeRadius:
        return "perigee_radius";
    case PathFunction::ApogeeRadius:
        return "apogee_radius";
    case PathFunction::SemiMajorAxis:
        return "a";
    case PathFunction::Eccentricity:
        return "e2";
    case PathFunction::Inclination:
        return "tan2_half_i";
    case PathFunction::SunAngle:
        return "sun_angle";
    }
    return "unknown";
}

// Spec 0028 (36): the thrust's fraction of each revolution: the model's (Given), one unknown for the transfer (One),
// or one per costate node (PerNode).
enum class FractionForm : std::uint8_t
{
    Given,
    One,
    PerNode
};

// A transfer: the fastest (duration 0: free, the fraction the model's), or the least propellant for a given duration
// [s] with the fraction free within its bounds (spec 0028 (36) to (38)).
struct TransferSetup
{
    dynamics::AveragedModel model{};
    dynamics::AveragedState< double > x0{ dynamics::AveragedState< double >::Zero() }; // mean elements and the mass
    TransferTarget target{};
    // Spec 0028 (56): the start given by its elements as a target is (a, e, i, the argument of perigee, the node; any
    // free where NaN; no drift), its mass x0's; none: x0 itself, fixed. The collocation's only (the other methods
    // refuse it); x0 is then its first guess's start, turned about the pole onto the target's plane where the node is
    // free.
    std::optional< TransferTarget > start{};
    std::size_t nodes{ 10 };
    double gauge{ 1.0 }; // the costate of ln p at every node: +1 raises the orbit, -1 lowers it
    dynamics::Options integration{ .rtol = 1e-10, .atol = 1e-10 };
    double duration{ 0.0 }; // s; 0: free
    FractionForm fraction{ FractionForm::Given };
    double fraction_min{ 0.05 };
    double fraction_max{ 0.95 };
    // Spec 0028 (82): constraints held at every point of the collocation's mesh; the collocation's only (the other
    // methods refuse them).
    std::vector< PathConstraint > path{};
};

// Spec 0028 (11), (39): the secular rates [rad/s] of the node and of the argument of perigee of the mean orbit a [km],
// e, i [rad] under the model's J2.
struct J2Rates
{
    double node{ 0.0 };
    double perigee{ 0.0 };
};

[[nodiscard]] inline J2Rates j2_rates( const dynamics::AveragedModel& model, double a, double e, double i ) noexcept
{
    const double p = a * ( 1.0 - e * e );
    const double n = std::sqrt( model.mu / ( a * a * a ) );
    const double factor = n * model.j2 * ( model.radius / p ) * ( model.radius / p );
    const double c = std::cos( i );
    return J2Rates{ .node = -1.5 * factor * c, .perigee = 0.75 * factor * ( 5.0 * c * c - 1.0 ) };
}

// What a transfer reached: the duration [s], the final averaged state, the propellant [kg] and the Δv [km/s].
struct TransferOutcome
{
    double duration{ 0.0 };
    dynamics::AveragedState< double > end{ dynamics::AveragedState< double >::Zero() };
    double propellant{ 0.0 };
    double delta_v{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::transfer_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.transfer", .message = std::move( message ) };
}

// The value of T as the scalar S: itself, or its value where the integrator asks in doubles.
template< class S, class T >
[[nodiscard]] S as( const T& v )
{
    if constexpr ( std::is_same_v< S, T > )
    {
        return v;
    }
    else
    {
        return S{ math::primal( v ) };
    }
}

// (12), (13): the averaged rates in normalised time on one piece between nodes `a` and `b` (s from s_a to s_b).
template< class T >
struct Piece
{
    const dynamics::AveragedModel* model{ nullptr };
    dynamics::Costates< T > a;
    dynamics::Costates< T > b;
    double s_a{ 0.0 };
    double s_b{ 1.0 };
    T duration;
    bool switched{ false }; // (36): the fraction linear from fraction_a to fraction_b; else the model's
    double fraction_a{ 1.0 };
    double fraction_b{ 1.0 };
    double start{ 0.0 }; // (72): the time of s = 0 [s since the model's epoch] (a phase: the earlier ones' durations)

    template< math::Real S >
    [[nodiscard]] dynamics::AveragedState< S > operator()( double s, const dynamics::AveragedState< S >& x ) const
    {
        const double w = ( s - s_a ) / ( s_b - s_a );
        dynamics::Costates< S > lambda;
        for ( int j = 0; j < 5; ++j )
        {
            lambda[j] = as< S >( a[j] ) + w * ( as< S >( b[j] ) - as< S >( a[j] ) );
        }
        const dynamics::At< S > time{ S{ start } + s * as< S >( duration ) };
        if ( switched )
        {
            const S fraction{ fraction_a + w * ( fraction_b - fraction_a ) };
            return dynamics::averaged_rates( x, lambda, *model, fraction, time ) * as< S >( duration );
        }
        return dynamics::averaged_rates( x, lambda, *model, time ) * as< S >( duration );
    }
};

// The costates at node j from z: the gauge for ln p, then four unknowns.
template< class T >
[[nodiscard]] dynamics::Costates< T > node_of( const TransferSetup& s, const std::vector< T >& z, std::size_t j )
{
    dynamics::Costates< T > out;
    out[0] = T{ s.gauge };
    for ( std::size_t c = 0; c < 4; ++c )
    {
        out[static_cast< Eigen::Index >( c + 1 )] = z[4 * j + c];
    }
    return out;
}

// The width of the duals the Jacobian is taken with, a chunk of columns at a time: duals of a fixed size never
// allocate, and the propagation runs once per chunk (dynamic duals allocated on every operation: minutes a plan).
inline constexpr int chunk = 8;
using ChunkDual = math::Dual< double, math::Static< chunk > >;

} // namespace detail::transfer_impl

// (12), (13): the final averaged state for the unknowns z (T = double, or dual numbers for the partials).
template< class T >
[[nodiscard]] std::expected< dynamics::AveragedState< T >, Error > transfer_end(
    const TransferSetup& s, const std::vector< T >& z );

template< class T >
[[nodiscard]] std::vector< T > transfer_targets(
    const TransferTarget& target, const dynamics::AveragedState< T >& x, const T& duration );

[[nodiscard]] inline std::vector< Constraint > target_constraints( const TransferTarget& t );

namespace detail::transfer_impl
{

// g( z ) and its Jacobian, the columns a chunk at a time.
[[nodiscard]] inline std::expected< Evaluation, Error > evaluate( const TransferSetup& s, const Eigen::VectorXd& z )
{
    const auto n = z.size();
    const auto m = static_cast< Eigen::Index >( target_constraints( s.target ).size() );
    Evaluation out{ .g = Eigen::VectorXd( m ), .jacobian = Eigen::MatrixXd( m, n ) };
    for ( Eigen::Index first = 0; first < n; first += chunk )
    {
        std::vector< ChunkDual > zd;
        zd.reserve( static_cast< std::size_t >( n ) );
        for ( Eigen::Index j = 0; j < n; ++j )
        {
            ChunkDual v{ z[j] };
            if ( j >= first && j < first + chunk )
            {
                v.d[static_cast< std::size_t >( j - first )] = 1.0;
            }
            zd.push_back( v );
        }
        const auto end = transfer_end( s, zd );
        if ( !end )
        {
            return std::unexpected{ end.error() };
        }
        const auto g = transfer_targets( s.target, *end, zd.back() );
        for ( Eigen::Index i = 0; i < m; ++i )
        {
            const ChunkDual& gi = g[static_cast< std::size_t >( i )];
            out.g[i] = gi.v;
            for ( Eigen::Index j = first; j < std::min( first + chunk, n ); ++j )
            {
                out.jacobian( i, j ) = gi.d[static_cast< std::size_t >( j - first )];
            }
        }
    }
    return out;
}

} // namespace detail::transfer_impl

// The number of unknowns: four costates per node and the duration (the last).
[[nodiscard]] inline std::size_t transfer_unknowns( const TransferSetup& s ) noexcept
{
    return 4 * s.nodes + 1;
}

// (12), (13): the final averaged state for the unknowns z (T = double, or dual numbers for the partials).
template< class T >
[[nodiscard]] std::expected< dynamics::AveragedState< T >, Error > transfer_end(
    const TransferSetup& s, const std::vector< T >& z )
{
    namespace impl = detail::transfer_impl;
    if ( s.nodes < 2 || z.size() != transfer_unknowns( s ) || !( math::primal( z.back() ) > 0.0 ) )
    {
        return std::unexpected{ impl::error(
            "a transfer needs at least two nodes, its unknowns and a positive duration" ) };
    }
    dynamics::AveragedState< T > x;
    for ( int c = 0; c < 6; ++c )
    {
        x[c] = T{ s.x0[c] };
    }
    const auto last = static_cast< double >( s.nodes - 1 );
    for ( std::size_t j = 0; j + 1 < s.nodes; ++j )
    {
        const impl::Piece< T > piece{ .model = &s.model,
                                      .a = impl::node_of( s, z, j ),
                                      .b = impl::node_of( s, z, j + 1 ),
                                      .s_a = static_cast< double >( j ) / last,
                                      .s_b = static_cast< double >( j + 1 ) / last,
                                      .duration = z.back() };
        auto arc = dynamics::integrate( piece, piece.s_a, x, piece.s_b, s.integration );
        if ( !arc )
        {
            return std::unexpected{ arc.error() };
        }
        x = arc->end.x;
    }
    return x;
}

namespace detail::transfer_impl
{

// (25): how the target's plane and eccentricity are constrained.
enum class EccentricityForm : std::uint8_t
{
    Circular, // f = g = 0
    Size,     // f^2 + g^2 = e^2: the perigee's direction free
    Vector,   // f, g: the longitude of perigee given (the node given, or an equatorial target)
    Rotated,  // ( f, g ) turned back by the free node: e cos( omega ), e sin( omega )
};

// (58): an element of a boundary: given, free, or within a range.
enum class ElementForm : std::uint8_t
{
    Given,
    Free,
    Ranged
};

[[nodiscard]] inline ElementForm element_form( double value, double lower, double upper ) noexcept
{
    if ( !std::isnan( value ) )
    {
        return ElementForm::Given;
    }
    return std::isnan( lower ) && std::isnan( upper ) ? ElementForm::Free : ElementForm::Ranged;
}

struct TargetForm
{
    bool plane_given; // h, k: i and the node given, or an equatorial target; else tan^2( i / 2 )
    EccentricityForm eccentricity;
    double node; // the node where the plane is given (0 for an equatorial target)
    ElementForm a{ ElementForm::Given };
    ElementForm i{ ElementForm::Given };
    ElementForm e{ ElementForm::Given };
    bool node_given{ false };     // the node's own row (its direction) where i is not given
    bool perigee_given{ false };  // the perigee's own row (its direction) where e is not given
    bool perigee_turned{ false }; // that direction the vector turned back by the node (the node free)
};

[[nodiscard]] inline TargetForm form_of( const TransferTarget& t ) noexcept
{
    const ElementForm i = element_form( t.i, t.i_min, t.i_max );
    const bool equatorial = i == ElementForm::Given && t.i == 0.0;
    const bool node_given = !std::isnan( t.raan );
    TargetForm out{ .plane_given = i == ElementForm::Given && ( equatorial || node_given ),
                    .eccentricity = EccentricityForm::Circular,
                    .node = node_given ? t.raan : 0.0,
                    .a = element_form( t.a, t.a_min, t.a_max ),
                    .i = i,
                    .e = element_form( t.e, t.e_min, t.e_max ),
                    .node_given = node_given && i != ElementForm::Given,
                    .perigee_given = false,
                    .perigee_turned = false };
    if ( out.e != ElementForm::Given )
    {
        out.perigee_given = !std::isnan( t.aop );
        out.perigee_turned = !( equatorial || node_given );
    }
    else if ( t.e > 0.0 )
    {
        if ( std::isnan( t.aop ) )
        {
            out.eccentricity = EccentricityForm::Size;
        }
        else
        {
            out.eccentricity = out.plane_given ? EccentricityForm::Vector : EccentricityForm::Rotated;
        }
    }
    return out;
}

} // namespace detail::transfer_impl

namespace detail::transfer_impl
{

// The vector ( c, s ) turned by the angle -turn.
template< class T >
[[nodiscard]] std::pair< T, T > turned_back( const T& c, const T& s, const T& turn )
{
    const T cos_t = cos( turn );
    const T sin_t = sin( turn );
    return { c * cos_t + s * sin_t, s * cos_t - c * sin_t };
}

} // namespace detail::transfer_impl

// (14), (25), (40): the constraint functions of the final state after the duration, in the order of
// `target_constraints`: a; the plane (tan^2( i / 2 ) = h^2 + k^2, or h and k turned back by the node's drift); the
// eccentricity (f and g, turned back by the longitude of perigee's drift; or f^2 + g^2; or the vector turned back by
// the node, ( f h + g k ) / t and ( g h - f k ) / t with t = sqrt( h^2 + k^2 ), turned back by the perigee's drift).
template< class T >
[[nodiscard]] std::vector< T > transfer_targets(
    const TransferTarget& target, const dynamics::AveragedState< T >& x, const T& duration )
{
    using detail::transfer_impl::EccentricityForm;
    using detail::transfer_impl::ElementForm;
    using detail::transfer_impl::turned_back;
    const auto form = detail::transfer_impl::form_of( target );
    const T node_turn = target.node_rate * duration;
    const T perigee_turn = target.perigee_rate * duration;
    const auto [h, k] = turned_back( x[3], x[4], node_turn );
    // The perigee's direction where e is not given: the longitude of perigee's (the node given), or the argument's.
    const bool absolute = form.perigee_given && !form.perigee_turned;
    const auto [f, g] = form.eccentricity == EccentricityForm::Vector || absolute
                            ? turned_back( x[1], x[2], node_turn + perigee_turn )
                            : std::pair< T, T >{ x[1], x[2] };
    const T e2 = f * f + g * g;
    std::vector< T > out;
    if ( form.a != ElementForm::Free )
    {
        out.push_back( x[0] / ( 1.0 - e2 ) );
    }
    if ( form.plane_given )
    {
        out.push_back( h );
        out.push_back( k );
    }
    else if ( form.i != ElementForm::Free )
    {
        out.push_back( h * h + k * k );
    }
    if ( form.node_given ) // (58): the node's direction, i not given: k cos( node ) - h sin( node )
    {
        out.push_back( k * std::cos( form.node ) - h * std::sin( form.node ) );
    }
    if ( form.e != ElementForm::Given )
    {
        if ( form.e == ElementForm::Ranged )
        {
            out.push_back( e2 );
        }
        if ( form.perigee_given ) // (58): the perigee's direction, e not given
        {
            if ( form.perigee_turned )
            {
                const T t = sqrt( h * h + k * k );
                const auto [c, s] = turned_back( ( f * h + g * k ) / t, ( g * h - f * k ) / t, perigee_turn );
                out.push_back( s * std::cos( target.aop ) - c * std::sin( target.aop ) );
            }
            else
            {
                const double perigee = target.aop + form.node;
                out.push_back( g * std::cos( perigee ) - f * std::sin( perigee ) );
            }
        }
        return out;
    }
    switch ( form.eccentricity )
    {
    case EccentricityForm::Circular:
    case EccentricityForm::Vector:
        out.push_back( f );
        out.push_back( g );
        break;
    case EccentricityForm::Size:
        out.push_back( e2 );
        break;
    case EccentricityForm::Rotated:
    {
        const T t = sqrt( h * h + k * k );
        const auto [c, s] = turned_back( ( f * h + g * k ) / t, ( g * h - f * k ) / t, perigee_turn );
        out.push_back( c );
        out.push_back( s );
        break;
    }
    }
    return out;
}

// (58): the rows of `target_constraints` that are ranges, with their bounds in the rows' own functions (a; tan^2( i /
// 2 ); e^2).
[[nodiscard]] inline std::vector< BoundaryRange > boundary_ranges( const TransferTarget& t )
{
    using detail::transfer_impl::ElementForm;
    const auto form = detail::transfer_impl::form_of( t );
    std::vector< BoundaryRange > out;
    std::size_t row = 0;
    const auto bound = []( double v, double fallback ) { return std::isnan( v ) ? fallback : v; };
    const double infinity = std::numeric_limits< double >::infinity();
    if ( form.a == ElementForm::Ranged )
    {
        out.push_back(
            BoundaryRange{ .row = row,
                           .lower = bound( t.a_min, 0.0 ),
                           .upper = bound( t.a_max, infinity ),
                           .scale = std::isnan( t.a_max ) ? t.a_min : t.a_max } );
    }
    row += form.a == ElementForm::Free ? 0 : 1;
    if ( form.i == ElementForm::Ranged )
    {
        const auto tan2 = []( double i ) { return std::tan( i / 2.0 ) * std::tan( i / 2.0 ); };
        out.push_back(
            BoundaryRange{ .row = row,
                           .lower = tan2( bound( t.i_min, 0.0 ) ),
                           .upper = std::isnan( t.i_max ) ? infinity : tan2( t.i_max ) } );
    }
    if ( form.plane_given )
    {
        row += 2;
    }
    else if ( form.i != ElementForm::Free )
    {
        row += 1;
    }
    row += form.node_given ? 1 : 0;
    if ( form.e == ElementForm::Ranged )
    {
        const double lower = bound( t.e_min, 0.0 );
        out.push_back(
            BoundaryRange{
                .row = row, .lower = lower * lower, .upper = bound( t.e_max, 1.0 ) * bound( t.e_max, 1.0 ) } );
    }
    return out;
}

// (58): whether a boundary has a range (the collocation's only).
[[nodiscard]] inline bool has_ranges( const TransferTarget& t )
{
    return !boundary_ranges( t ).empty();
}

namespace detail::transfer_impl
{
// (82): ε, e smoothed at the circle: sqrt( e^2 + ε^2 ), above e (the radii's bounds held with a margin: p ε at the
// circle, below 1e-9 p from e = 1e-3).
inline constexpr double path_smoothing = 1e-6;
} // namespace detail::transfer_impl

// (82): a path constraint's function of a state ( p [km], f, g, h, k, m ), in its row's units (km; e^2; tan^2( i / 2
// )).
template< class T >
[[nodiscard]] T path_value( PathFunction function, const dynamics::AveragedState< T >& x )
{
    constexpr double epsilon = detail::transfer_impl::path_smoothing;
    const T e2 = x[1] * x[1] + x[2] * x[2];
    switch ( function )
    {
    case PathFunction::PerigeeRadius:
        return x[0] / ( T{ 1.0 } + sqrt( e2 + epsilon * epsilon ) );
    case PathFunction::ApogeeRadius:
        return x[0] / ( T{ 1.0 } - sqrt( e2 + epsilon * epsilon ) );
    case PathFunction::SemiMajorAxis:
        return x[0] / ( T{ 1.0 } - e2 );
    case PathFunction::Eccentricity:
        return e2;
    case PathFunction::Inclination:
        return x[3] * x[3] + x[4] * x[4];
    case PathFunction::SunAngle: // (88): of the point's law and time too, the collocation's own (sun_alignment)
        return T{ 0.0 };
    }
    return e2;
}

// (82): a row's value in the constraint's own units (km; e; rad).
[[nodiscard]] inline double path_quantity( PathFunction function, double row ) noexcept
{
    switch ( function )
    {
    case PathFunction::Eccentricity:
        return std::sqrt( std::max( row, 0.0 ) );
    case PathFunction::Inclination:
        return 2.0 * std::atan( std::sqrt( std::max( row, 0.0 ) ) );
    case PathFunction::SunAngle: // the least angle the aggregate allows
        return std::acos( std::sqrt( std::clamp( row, 0.0, 1.0 ) ) );
    default:
        return row;
    }
}

namespace detail::transfer_impl
{
// (82): whether each bound given (NaN: not given) lies in [ low, high ).
[[nodiscard]] inline bool bounds_within( const PathConstraint& c, double low, double high ) noexcept
{
    const auto inside = [&]( double v ) { return std::isnan( v ) || ( v >= low && v < high ); };
    return inside( c.min ) && inside( c.max );
}
} // namespace detail::transfer_impl

// (82): a path constraint's row bounds (in its row's units) and its slack's scale (p0 for the radii and a; row: 0, the
// caller's); an error where it bounds nothing or its bounds are not ones its function can take.
[[nodiscard]] inline std::expected< BoundaryRange, Error > path_range( const PathConstraint& c, double p0 )
{
    using detail::transfer_impl::bounds_within;
    const double infinity = std::numeric_limits< double >::infinity();
    const auto refused = [&]( std::string_view why )
    {
        return std::unexpected{ Error{
            .component = "problem.transfer",
            .message = std::format( "the path constraint {}: {} (spec 0028 (82))", path_name( c.function ), why ) } };
    };
    if ( std::isnan( c.min ) && std::isnan( c.max ) )
    {
        return refused( "a min, a max or both" );
    }
    if ( c.min > c.max )
    {
        return refused( std::format( "its min {} above its max {}", c.min, c.max ) );
    }
    const double lower = std::isnan( c.min ) ? 0.0 : c.min;
    const double upper = std::isnan( c.max ) ? infinity : c.max;
    switch ( c.function )
    {
    case PathFunction::PerigeeRadius:
    case PathFunction::ApogeeRadius:
    case PathFunction::SemiMajorAxis:
        if ( !bounds_within( c, std::numeric_limits< double >::min(), infinity ) )
        {
            return refused( "radii and a positive, in km" );
        }
        return BoundaryRange{ .lower = lower, .upper = upper, .scale = p0 };
    case PathFunction::Eccentricity:
        if ( !bounds_within( c, 0.0, 1.0 ) )
        {
            return refused( "an eccentricity from 0 to below 1" );
        }
        return BoundaryRange{ .lower = lower * lower, .upper = upper * upper };
    case PathFunction::Inclination:
    {
        if ( !bounds_within( c, 0.0, std::numbers::pi ) )
        {
            return refused( "an inclination from 0 to below pi, in rad" );
        }
        const auto tan2 = []( double i ) { return std::tan( i / 2.0 ) * std::tan( i / 2.0 ); };
        return BoundaryRange{ .lower = tan2( lower ), .upper = std::isnan( c.max ) ? infinity : tan2( upper ) };
    }
    case PathFunction::SunAngle: // (90): the aggregate of cos^2 below cos^2 of the least angle
    {
        const bool angle = c.min > 0.0 && c.min < 0.5 * std::numbers::pi;
        const bool margin = c.margin > 0.0 && c.min + c.margin < 0.5 * std::numbers::pi;
        if ( !angle || !margin || !std::isnan( c.max ) )
        {
            return refused( "a min alone, from 0 to pi / 2 (rad), and a positive margin within it" );
        }
        return BoundaryRange{ .lower = 0.0, .upper = std::cos( c.min ) * std::cos( c.min ) };
    }
    }
    return refused( "an unknown function" );
}

// (82): a path row's tolerance: 1 m for the radii and a, 1e-8 for e^2 and tan^2( i / 2 ).
[[nodiscard]] constexpr double path_tolerance( PathFunction f ) noexcept
{
    switch ( f )
    {
    case PathFunction::PerigeeRadius:
    case PathFunction::ApogeeRadius:
    case PathFunction::SemiMajorAxis:
        return 1e-3;
    default:
        return 1e-8;
    }
}

// (14), (25): the constraint functions of the final state of a fixed target.
template< class T >
[[nodiscard]] std::vector< T > transfer_targets( const TransferTarget& target, const dynamics::AveragedState< T >& x )
{
    return transfer_targets( target, x, T{ 0.0 } );
}

// The target's constraints in the order of `transfer_targets`: names, targets and tolerances (the inclination's
// tolerance carried to tan^2( i / 2 ) or to h and k, the eccentricity's to e^2).
[[nodiscard]] inline std::vector< Constraint > target_constraints( const TransferTarget& t )
{
    using detail::transfer_impl::EccentricityForm;
    using detail::transfer_impl::ElementForm;
    const auto form = detail::transfer_impl::form_of( t );
    // A range's row equals its slack: its target 0 (the slack's bounds carry the range, `boundary_ranges`).
    const double i_top = form.i == ElementForm::Given ? t.i : std::max( t.i_max, 0.0 );
    const double half = std::tan( i_top / 2.0 );
    std::vector< Constraint > out;
    if ( form.a != ElementForm::Free )
    {
        out.push_back(
            Constraint{ .name = "a", .target = form.a == ElementForm::Given ? t.a : 0.0, .tolerance = t.tolerance_a } );
    }
    if ( form.plane_given )
    {
        const double tolerance = 0.5 * ( 1.0 + half * half ) * t.tolerance_i;
        out.push_back( Constraint{ .name = "h", .target = half * std::cos( form.node ), .tolerance = tolerance } );
        out.push_back( Constraint{ .name = "k", .target = half * std::sin( form.node ), .tolerance = tolerance } );
    }
    else if ( form.i != ElementForm::Free )
    {
        const double tolerance =
            std::max( half * ( 1.0 + half * half ) * t.tolerance_i, 0.25 * t.tolerance_i * t.tolerance_i );
        out.push_back(
            Constraint{ .name = "tan2_half_i",
                        .target = form.i == ElementForm::Given ? half * half : 0.0,
                        .tolerance = tolerance } );
    }
    if ( form.node_given )
    {
        out.push_back( Constraint{ .name = "node", .target = 0.0, .tolerance = 0.5 * t.tolerance_i } );
    }
    if ( form.e != ElementForm::Given )
    {
        if ( form.e == ElementForm::Ranged )
        {
            const double top = std::max( t.e_max, 1e-3 );
            out.push_back( Constraint{ .name = "e2", .target = 0.0, .tolerance = 2.0 * top * t.tolerance_e } );
        }
        if ( form.perigee_given )
        {
            out.push_back( Constraint{ .name = "perigee", .target = 0.0, .tolerance = t.tolerance_e } );
        }
        return out;
    }
    switch ( form.eccentricity )
    {
    case EccentricityForm::Circular:
        out.push_back( Constraint{ .name = "f", .target = 0.0, .tolerance = t.tolerance_e } );
        out.push_back( Constraint{ .name = "g", .target = 0.0, .tolerance = t.tolerance_e } );
        break;
    case EccentricityForm::Vector:
    {
        const double perigee = t.aop + form.node; // the longitude of perigee
        out.push_back( Constraint{ .name = "f", .target = t.e * std::cos( perigee ), .tolerance = t.tolerance_e } );
        out.push_back( Constraint{ .name = "g", .target = t.e * std::sin( perigee ), .tolerance = t.tolerance_e } );
        break;
    }
    case EccentricityForm::Size:
        out.push_back( Constraint{ .name = "e2", .target = t.e * t.e, .tolerance = 2.0 * t.e * t.tolerance_e } );
        break;
    case EccentricityForm::Rotated:
        out.push_back(
            Constraint{ .name = "e_cos_aop", .target = t.e * std::cos( t.aop ), .tolerance = t.tolerance_e } );
        out.push_back(
            Constraint{ .name = "e_sin_aop", .target = t.e * std::sin( t.aop ), .tolerance = t.tolerance_e } );
        break;
    }
    return out;
}

// (14) as a dense problem: the unknowns with their scales (the costates 1, the duration a day) and bounds (the duration
// positive), the constraints with their tolerances (tan^2( i / 2 )'s from the inclination's).
[[nodiscard]] inline DenseProblem transfer_problem( const TransferSetup& s )
{
    DenseProblem p;
    for ( std::size_t j = 0; j < s.nodes; ++j )
    {
        for ( const char* name : { "lambda_f", "lambda_g", "lambda_h", "lambda_k" } )
        {
            p.variables.push_back( Variable{ .name = std::format( "{}[{}]", name, j ), .scale = 1.0 } );
        }
    }
    p.variables.push_back( Variable{ .name = "duration", .scale = 86400.0, .lower = 3600.0 } );
    p.constraints = target_constraints( s.target );
    p.evaluate = [s]( const Eigen::VectorXd& z ) { return detail::transfer_impl::evaluate( s, z ); };
    return p;
}

// Edelbaum's Δv between circular orbits of radii a0 and a1 with a plane change di, and his first yaw angle
// ( tan b0 = sin( pi/2 di ) / ( v0 / v1 - cos( pi/2 di ) ) ).
struct Edelbaum
{
    double delta_v{ 0.0 }; // km/s
    double yaw{ 0.0 };     // rad, at the start
};

[[nodiscard]] inline Edelbaum edelbaum( double mu, double a0, double a1, double di ) noexcept
{
    const double v0 = std::sqrt( mu / a0 );
    const double v1 = std::sqrt( mu / a1 );
    const double c = std::cos( std::numbers::pi / 2.0 * di );
    return Edelbaum{ .delta_v = std::sqrt( v0 * v0 + v1 * v1 - 2.0 * v0 * v1 * c ),
                     .yaw = std::atan2( std::sin( std::numbers::pi / 2.0 * di ), v0 / v1 - c ) };
}

namespace detail::transfer_impl
{

// (58): the target the first guess aims at: a free element the start's, a range's the start's within the range.
[[nodiscard]] inline TransferSetup aimed( const TransferSetup& given )
{
    TransferSetup s = given;
    TransferTarget& t = s.target;
    const double e2 = s.x0[1] * s.x0[1] + s.x0[2] * s.x0[2];
    // The start's value within the range's given ends (one end given alone: std::clamp( start, start, upper ) was
    // undefined where the start is above it, found by the Debug build's assertions; the release's answer, upper, kept).
    const auto settle = []( double& value, double lower, double upper, double start )
    {
        if ( std::isnan( value ) )
        {
            value = start;
            if ( !std::isnan( lower ) )
            {
                value = std::max( value, lower );
            }
            if ( !std::isnan( upper ) )
            {
                value = std::min( value, upper );
            }
        }
    };
    settle( t.a, t.a_min, t.a_max, s.x0[0] / ( 1.0 - e2 ) );
    settle( t.e, t.e_min, t.e_max, std::sqrt( e2 ) );
    settle( t.i, t.i_min, t.i_max, 2.0 * std::atan( std::hypot( s.x0[3], s.x0[4] ) ) );
    if ( t.e == 0.0 )
    {
        t.aop = std::numeric_limits< double >::quiet_NaN();
    }
    return s;
}

// Spec 0041 (15): a law of one node yaw that lowers throughout, tan γ = T cos u from the anti-velocity, from the circle
// of speed v0 to that of v1 > v0 turning the plane from i0 by di. The costates hold λ_h, λ_k, so the node yaw grows as
// s^2 = 1 + tan^2( i / 2 ): T( i ) = T0 s^2( i ) / s^2( i0 ). The flight in ln v by RK4 (di / d ln v = A / B, dΔv / d
// ln v = v / B, the averages A and B over a revolution by the trapezoid rule), T0 by bisection so that i ends at i0 +
// di (the end's i rises with T0). T0 carries di's sign.
struct OneYaw
{
    double tan_yaw{ 0.0 };
    double delta_v{ 0.0 }; // km/s
};

[[nodiscard]] inline OneYaw lowering_yaw( double mu, double a0, double a1, double i0, double di )
{
    const double v0 = std::sqrt( mu / a0 );
    const double v1 = std::sqrt( mu / a1 );
    const auto averages = []( double t )
    {
        constexpr int points = 256;
        double a = 0.0;
        double b = 0.0;
        for ( int k = 0; k < points; ++k )
        {
            const double c = std::cos( 2.0 * std::numbers::pi * k / points );
            const double r = std::sqrt( 1.0 + t * t * c * c );
            a += t * c * c / r;
            b += 1.0 / r;
        }
        return std::pair{ a / points, b / points };
    };
    const double sign = di < 0.0 ? -1.0 : 1.0;
    const double s0 = 1.0 + std::tan( i0 / 2.0 ) * std::tan( i0 / 2.0 );
    // i and Δv at v1 for the node yaw t at the start.
    const auto flight = [&]( double t )
    {
        const auto rates = [&]( double x, double i )
        {
            const double turn = std::tan( i / 2.0 );
            const auto [a, b] = averages( t * ( 1.0 + turn * turn ) / s0 );
            return std::pair{ sign * a / b, std::exp( x ) / b };
        };
        constexpr int steps = 64;
        const double h = std::log( v1 / v0 ) / steps;
        double x = std::log( v0 );
        double i = i0;
        double dv = 0.0;
        for ( int k = 0; k < steps; ++k )
        {
            const auto k1 = rates( x, i );
            const auto k2 = rates( x + h / 2.0, i + h / 2.0 * k1.first );
            const auto k3 = rates( x + h / 2.0, i + h / 2.0 * k2.first );
            const auto k4 = rates( x + h, i + h * k3.first );
            i += h / 6.0 * ( k1.first + 2.0 * k2.first + 2.0 * k3.first + k4.first );
            dv += h / 6.0 * ( k1.second + 2.0 * k2.second + 2.0 * k3.second + k4.second );
            x += h;
        }
        return std::pair{ i, dv };
    };
    const double wanted = i0 + di;
    const auto short_of = [&]( double t ) { return sign * ( flight( t ).first - wanted ) < 0.0; };
    double low = 0.0;
    double high = 1.0;
    while ( short_of( high ) && high < 1e6 )
    {
        low = high;
        high *= 2.0;
    }
    for ( int k = 0; k < 100 && high - low > 1e-10 * high; ++k )
    {
        const double middle = 0.5 * ( low + high );
        ( short_of( middle ) ? low : high ) = middle;
    }
    const double t = 0.5 * ( low + high );
    return OneYaw{ .tan_yaw = sign * t, .delta_v = flight( t ).second };
}

// Spec 0028 (77): the start's share of each revolution in the light, for the first guess's duration (1 without
// eclipses; the thrust on throughout, floored at a quarter).
[[nodiscard]] inline double light_share( const TransferSetup& s )
{
    if ( !s.model.eclipses || !( s.model.thrust > 0.0 ) )
    {
        return 1.0;
    }
    dynamics::AveragedModel on = s.model;
    on.fraction = 1.0;
    const dynamics::Costates< double > lambda{ 1.0, 0.0, 0.0, 0.0, 0.0 };
    const auto rates = dynamics::averaged_rates( s.x0, lambda, on );
    return std::clamp( -rates[5] * on.exhaust / on.thrust, 0.25, 1.0 );
}

} // namespace detail::transfer_impl

// The first guess from Edelbaum's transfer between the circular orbits of the start's and the target's mean a and i:
// at every node the costates of h and k along the node's direction, sized so that the law's yaw at the nodes is his
// first yaw (on a circular orbit tan yaw = ( s^2 / 4 ) ( lambda_h cos L + lambda_k sin L ) with lambda_ln p = 1), the
// others zero; and the duration the rocket equation gives for his Δv, over the thrust fraction and, with eclipses, the
// start's share in the light (77). Spec 0028 (58): a free element of the target aims at the start's, a range at the
// start's within it.
[[nodiscard]] inline Eigen::VectorXd transfer_guess( const TransferSetup& given )
{
    const TransferSetup s = detail::transfer_impl::aimed( given );
    Eigen::VectorXd z = Eigen::VectorXd::Zero( static_cast< Eigen::Index >( transfer_unknowns( s ) ) );
    const double e2 = s.x0[1] * s.x0[1] + s.x0[2] * s.x0[2];
    const double a0 = s.x0[0] / ( 1.0 - e2 );
    const double t = std::hypot( s.x0[3], s.x0[4] );
    const double i0 = 2.0 * std::atan( t );
    const double di = s.target.i - i0;
    auto e = edelbaum( s.model.mu, a0, s.target.a, di );
    double size = 4.0 * std::tan( e.yaw ) / ( 1.0 + t * t ) * s.gauge;
    // Spec 0041 (16): a lowering whose Edelbaum path climbs first takes (15)'s law, which lowers throughout as the
    // gauge holds it; everywhere else his to the bit.
    if ( s.gauge < 0.0 && di != 0.0 && s.target.a < a0 && std::abs( e.yaw ) <= std::numbers::pi / 2.0 )
    {
        const auto one = detail::transfer_impl::lowering_yaw( s.model.mu, a0, s.target.a, i0, di );
        size = 4.0 * one.tan_yaw / ( 1.0 + t * t );
        e.delta_v = one.delta_v;
    }
    const double node = std::atan2( s.x0[4], s.x0[3] );
    // (26): the eccentricity's part. The change of ( f, g ) the target asks for (the target's longitude of perigee
    // taken with the start's node where the node is free; along the start's vector, or the node, where only e's size
    // is given), and its Δv on a near-circular orbit with the perigee steered best, about 0.65 v Δe.
    const Eigen::Vector2d from{ s.x0[1], s.x0[2] };
    Eigen::Vector2d to = Eigen::Vector2d::Zero();
    if ( s.target.e > 0.0 )
    {
        double perigee = node;
        if ( !std::isnan( s.target.aop ) )
        {
            perigee = s.target.aop + ( std::isnan( s.target.raan ) ? node : s.target.raan );
        }
        else if ( std::sqrt( e2 ) > 0.0 )
        {
            perigee = std::atan2( s.x0[2], s.x0[1] );
        }
        to = s.target.e * Eigen::Vector2d{ std::cos( perigee ), std::sin( perigee ) };
    }
    const Eigen::Vector2d change = to - from;
    const double speed = std::sqrt( s.model.mu / ( 0.5 * ( a0 + s.target.a ) ) );
    const double eccentricity_dv = 0.65 * speed * change.norm();
    const double raise_dv = std::abs( std::sqrt( s.model.mu / a0 ) - std::sqrt( s.model.mu / s.target.a ) );
    const Eigen::Vector2d lambda_e =
        change.norm() > 0.0
            ? Eigen::Vector2d{ change.normalized() * eccentricity_dv / std::max( raise_dv, 0.1 * eccentricity_dv ) }
            : Eigen::Vector2d::Zero();
    for ( std::size_t j = 0; j < s.nodes; ++j )
    {
        z[static_cast< Eigen::Index >( 4 * j )] = lambda_e[0];
        z[static_cast< Eigen::Index >( 4 * j + 1 )] = lambda_e[1];
        z[static_cast< Eigen::Index >( 4 * j + 2 )] = size * std::cos( node );
        z[static_cast< Eigen::Index >( 4 * j + 3 )] = size * std::sin( node );
    }
    const double c = s.model.exhaust;
    const double delta_v = std::hypot( e.delta_v, eccentricity_dv );
    const double thrusting = s.x0[5] * c * ( 1.0 - std::exp( -delta_v / c ) ) / s.model.thrust;
    z[z.size() - 1] =
        s.duration > 0.0
            ? s.duration
            : thrusting / ( std::min( s.model.fraction, 1.0 ) * detail::transfer_impl::light_share( given ) );
    return z;
}

// What the unknowns z reach.
[[nodiscard]] inline std::expected< TransferOutcome, Error > transfer_outcome(
    const TransferSetup& s, const Eigen::VectorXd& z )
{
    const std::vector< double > values( z.data(), z.data() + z.size() );
    const auto end = transfer_end( s, values );
    if ( !end )
    {
        return std::unexpected{ end.error() };
    }
    const double propellant = s.x0[5] - ( *end )[5];
    return TransferOutcome{ .duration = values.back(),
                            .end = *end,
                            .propellant = propellant,
                            .delta_v = s.model.exhaust * std::log( s.x0[5] / ( *end )[5] ) };
}

// (14) minimised from the first guess: the SQP's result and what it reached.
struct TransferResult
{
    SqpResult sqp;
    TransferOutcome outcome;
};

[[nodiscard]] inline std::expected< TransferResult, Error > fastest_transfer(
    const TransferSetup& s, const SqpOptions& options = { .optimality = 1e-5, .negligible = 1e-9 } )
{
    if ( s.start || has_ranges( s.target ) || !s.path.empty() || dynamics::detail::averaged_impl::timed( s.model ) )
    {
        return std::unexpected{ Error{ .component = "problem.transfer",
                                       .message = "a start given by its elements, a range at the target, path "
                                                  "constraints, the Sun, the Moon or eclipses: the collocation's (spec "
                                                  "0028 (56), (58), (82), (72), (74))" } };
    }
    const DenseProblem p = transfer_problem( s );
    Eigen::VectorXd objective = Eigen::VectorXd::Zero( static_cast< Eigen::Index >( transfer_unknowns( s ) ) );
    objective[objective.size() - 1] = 1.0;
    auto sqp = minimise( p, linear_objective( objective ), transfer_guess( s ), options );
    if ( !sqp )
    {
        return std::unexpected{ sqp.error() };
    }
    auto outcome = transfer_outcome( s, sqp->z );
    if ( !outcome )
    {
        return std::unexpected{ outcome.error() };
    }
    return TransferResult{ .sqp = std::move( *sqp ), .outcome = *outcome };
}

// Spec 0028 increment 3: the transfer flown in the full dynamics.
using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

// Spec 0028 (18): the axes of the Earth's equator at t0, the transfer's frame: z the celestial intermediate pole (the
// field's axis over a day; revision 32: ITRF's z turns about it daily by the polar motion), x the ICRF x axis projected
// onto the equator; rows in ICRF. The pole moves by about 20" a year.
[[nodiscard]] inline std::expected< Mat3d, Error > equator_axes(
    const time_frames::EarthOrientationTable& table, const Tdb& t0 )
{
    const auto pole = time_frames::celestial_pole( table, t0, 0.0 );
    if ( !pole )
    {
        return std::unexpected{ detail::transfer_impl::error( "the Earth's orientation at the transfer's start" ) };
    }
    return dynamics::equator_rows( Vec3d{ *pole } );
}

// Spec 0028 (17): the averaged start of the osculating state x0 with the mass: its analytical mean elements (J2's
// first-order theory, spec 0021 (5), as the averaged model's J2 rates (11)) as equinoctial elements.
[[nodiscard]] inline dynamics::AveragedState< double > averaged_start(
    const Vec6d& x0, double mass, const dynamics::AveragedModel& model )
{
    const auto mean = dynamics::analytical_mean_elements(
        x0, model.mu, dynamics::ZonalJ2Field{ .j2 = model.j2, .radius = model.radius } );
    const double e2 = mean.ex * mean.ex + mean.ey * mean.ey;
    const double t = std::tan( mean.i / 2.0 );
    const double c = std::cos( mean.raan );
    const double s = std::sin( mean.raan );
    dynamics::AveragedState< double > x;
    x << mean.a * ( 1.0 - e2 ), mean.ex * c - mean.ey * s, mean.ex * s + mean.ey * c, t * c, t * s, mass;
    return x;
}

// Spec 0028 (16): the unknowns z's law in time from t0: the nodes at t0 + T s_j.
[[nodiscard]] inline std::expected< dynamics::AdjointNodes< double >, Error > transfer_law(
    const TransferSetup& s, const Eigen::VectorXd& z, const Tdb& t0 )
{
    if ( s.nodes < 2 || z.size() != static_cast< Eigen::Index >( transfer_unknowns( s ) ) )
    {
        return std::unexpected{ detail::transfer_impl::error( "a law needs at least two nodes and its unknowns" ) };
    }
    const std::vector< double > values( z.data(), z.data() + z.size() );
    const auto last = static_cast< double >( s.nodes - 1 );
    dynamics::AdjointNodes< double > law;
    for ( std::size_t j = 0; j < s.nodes; ++j )
    {
        const auto offset = time_frames::Duration::nearest( values.back() * static_cast< double >( j ) / last );
        if ( !offset )
        {
            return std::unexpected{ detail::transfer_impl::error( "a transfer's duration out of range" ) };
        }
        law.epochs.push_back( t0 + *offset );
        law.values.push_back( detail::transfer_impl::node_of( s, values, j ) );
    }
    return law;
}

// Spec 0028 (17): the averaged arc of the unknowns z from t0 (E1's propagation with the law in time).
[[nodiscard]] inline std::expected< dynamics::AveragedArc< double >, Error > transfer_arc(
    const TransferSetup& s, const Eigen::VectorXd& z, const Tdb& t0 )
{
    const auto law = transfer_law( s, z, t0 );
    if ( !law )
    {
        return std::unexpected{ law.error() };
    }
    return dynamics::propagate_averaged( s.model, *law, t0, s.x0, law->epochs.back(), s.integration );
}

namespace detail::transfer_impl
{

// Spec 0028 (35): the design's switch for a flight of the law from t0, where the model's fraction is below one or it
// has eclipses (76): the averaged arc tabulated every half revolution of the start (none for the thrust on throughout).
[[nodiscard]] inline std::expected< std::optional< dynamics::SwitchTable >, Error > flight_switch(
    const TransferSetup& s, const dynamics::AdjointNodes< double >& law, const Tdb& t0 )
{
    if ( !( s.model.fraction < 1.0 ) && law.fractions.empty() && !s.model.eclipses )
    {
        return std::optional< dynamics::SwitchTable >{};
    }
    const Tdb end = law.epochs.back();
    const auto arc = dynamics::propagate_averaged( s.model, law, t0, s.x0, end, s.integration );
    if ( !arc )
    {
        return std::unexpected{ arc.error() };
    }
    const double a = s.x0[0] / ( 1.0 - s.x0[1] * s.x0[1] - s.x0[2] * s.x0[2] );
    const double revolution = 2.0 * std::numbers::pi * std::sqrt( a * a * a / s.model.mu );
    auto table = dynamics::switch_table( s.model, law, *arc, t0, end, 0.5 * revolution );
    if ( !table )
    {
        return std::unexpected{ table.error() };
    }
    return std::optional< dynamics::SwitchTable >{ std::move( *table ) };
}

// Spec 0028 (76): a design with eclipses flies in dynamics with the body's shadow (a radiation pressure term with
// occulters, whose shadow factor the flight's thrust takes); (87): a design with the zone about the Sun's line is not
// flown in dynamics (the thrust term against the Sun's direction, not built).
template< class F >
[[nodiscard]] std::optional< Error > shadow_refused( const F& f, const TransferSetup& s )
{
    if ( s.model.sun_exclusion > 0.0 )
    {
        return error(
            "a design with the zone about the Sun's line flown in dynamics: not built (spec 0028 (87)); the law flown "
            "in the average has it" );
    }
    if ( !s.model.eclipses )
    {
        return std::nullopt;
    }
    bool shaded = false;
    if constexpr ( requires( const Tdb& t, const Vec6d& x ) { f.shadow( t, 0.0, x ); } )
    {
        shaded = f.has_contacts();
    }
    if ( shaded )
    {
        return std::nullopt;
    }
    return error(
        "a design with eclipses flown in dynamics without the body's shadow (a radiation pressure term with "
        "occulters, spec 0028 (76))" );
}

} // namespace detail::transfer_impl

// Spec 0028 (16): the unknowns z's law flown in the model's dynamics f (a switched model, as `Model::dynamics()`)
// from the osculating state x0 at t0, whose averaged start the transfer took, to the transfer's end; thrust on
// throughout, or switched by the design's switch (35) where the model's fraction is below one.
template< class F >
[[nodiscard]] auto fly_transfer(
    const F& f, const TransferSetup& s, const Eigen::VectorXd& z, const Tdb& t0, const Vec6d& x0,
    const dynamics::Options& options ) -> decltype( dynamics::integrate( f, t0, x0, t0, options ) )
{
    if ( const auto refused = detail::transfer_impl::shadow_refused( f, s ) )
    {
        return std::unexpected{ *refused };
    }
    const auto law = transfer_law( s, z, t0 );
    if ( !law )
    {
        return std::unexpected{ law.error() };
    }
    const auto coasting = detail::transfer_impl::flight_switch( s, *law, t0 );
    if ( !coasting )
    {
        return std::unexpected{ coasting.error() };
    }
    const dynamics::Steered< F > steered{ .f = &f,
                                          .law = &*law,
                                          .mu = s.model.mu,
                                          .thrust = s.model.thrust,
                                          .flow = s.model.thrust / s.model.exhaust,
                                          .mass = s.x0[5],
                                          .start = t0,
                                          .coasting = *coasting ? &**coasting : nullptr,
                                          .model = &s.model };
    return dynamics::integrate( steered, t0, x0, law->epochs.back(), options );
}

// Spec 0028 (29), (36): the law of the collocation's nodes (unit costates at s_j = j / ( K - 1 ), linear between them)
// in time from t0 over the duration T [s]: the nodes at t0 + T s_j; with the fractions (one for the transfer, or one
// per node; none: the model's).
[[nodiscard]] inline std::expected< dynamics::AdjointNodes< double >, Error > law_in_time(
    const std::vector< dynamics::Costates< double > >& nodes, double duration, const Tdb& t0,
    const std::vector< double >& fractions = {} )
{
    if ( nodes.size() < 2 || !( duration > 0.0 ) || ( fractions.size() > 1 && fractions.size() != nodes.size() ) )
    {
        return std::unexpected{ detail::transfer_impl::error(
            "a law needs at least two nodes, a duration, and one fraction or one per node" ) };
    }
    const auto last = static_cast< double >( nodes.size() - 1 );
    dynamics::AdjointNodes< double > law;
    for ( std::size_t j = 0; j < nodes.size(); ++j )
    {
        const auto offset = time_frames::Duration::nearest( duration * static_cast< double >( j ) / last );
        if ( !offset )
        {
            return std::unexpected{ detail::transfer_impl::error( "a transfer's duration out of range" ) };
        }
        law.epochs.push_back( t0 + *offset );
        law.values.push_back( nodes[j] );
        if ( !fractions.empty() )
        {
            law.fractions.push_back( fractions.size() == 1 ? fractions.front() : fractions[j] );
        }
    }
    return law;
}

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0028 (29): one revolution of the flight: the flight's mean (27) at its epoch (the triangle's centroid), the
// designed averaged state there, and the mass.
struct FlownRevolution
{
    Tdb epoch{};
    Vec< double, 5 > flown{ Vec< double, 5 >::Zero() };
    dynamics::AveragedState< double > designed{ dynamics::AveragedState< double >::Zero() };
    double mass{ 0.0 };
};

// Spec 0028 (29): the law flown: the osculating state and the mass at the end, the revolutions' means against the
// design, the designed end, and the integrator's steps and evaluations; with the engine's switch (FlightSwitch::Engine,
// spec 0041) its time on [s] and its switches (the design's switch: 0 and 0).
struct FlownTransfer
{
    Tdb end_epoch{};
    Vec6d end{ Vec6d::Zero() };
    double end_mass{ 0.0 };
    std::vector< FlownRevolution > revolutions{};
    dynamics::AveragedState< double > designed_end{ dynamics::AveragedState< double >::Zero() };
    std::int64_t steps{ 0 };
    std::int64_t evaluations{ 0 };
    double on_time{ 0.0 };
    std::size_t switches{ 0 };
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0041 2.3 item 2: how the law flown switches its engine. `Design`: the design's switch (spec 0028 (35)) and,
// with eclipses, the thrust times the flight model's shadow factor (76), the mass the design's. `Engine`: spec 0041 (3)
// and (4) exactly, the engine on where the fraction's arcs about the nodes (spec 0030 (4)) and the light (spec 0041
// (2)) both allow it, the flight in pieces between their zeros, its mass its own.
enum class FlightSwitch : std::uint8_t
{
    Design,
    Engine
};

namespace detail::transfer_impl
{

// The engine's pieces with the engine on [s from the flight's start] and what they add up to.
struct EnginePieces
{
    std::vector< std::pair< double, double > > on{};
    double on_time{ 0.0 };
    std::size_t switches{ 0 };
    double end_mass{ 0.0 };

    // The engine's time on from the start to t [s from the start].
    [[nodiscard]] double on_until( double t ) const noexcept
    {
        double total = 0.0;
        for ( const auto& [a, b] : on )
        {
            total += std::max( 0.0, std::min( b, t ) - a );
        }
        return total;
    }
};

// What the engine's switch cannot fly: a fraction a node (one threshold for the flight), the arcs placed by
// effectivity, a pointing error (the pieces steer along the law itself).
[[nodiscard]] inline std::optional< Error > engine_refused(
    const TransferSetup& s, const dynamics::AdjointNodes< double >& law )
{
    const bool varying =
        std::ranges::any_of( law.fractions, [&]( double phi ) { return phi != law.fractions.front(); } );
    if ( varying )
    {
        return error( "the engine's switch flies one fraction for the whole law, not one a node (spec 0041 2.3)" );
    }
    if ( s.model.placement != dynamics::Placement::Nodes )
    {
        return error( "the engine's switch flies arcs about the nodes alone (spec 0030 (4))" );
    }
    if ( s.model.pointing_r != 0.0 || s.model.pointing_t != 0.0 || s.model.pointing_n != 0.0 )
    {
        return error( "the engine's switch flies the law without a pointing error (spec 0041 2.3)" );
    }
    return std::nullopt;
}

// Spec 0041 (3), (4): the law flown from x0 at t0 to `end` in pieces (spec 0030's fly_arcs, pass 1 alone), each
// piece's stored steps joined into one solution from t0.
template< class F >
[[nodiscard]] std::expected<
    std::pair< dynamics::Solution< double, 6, time_frames::TimeScale::TDB >, EnginePieces >, Error >
engine_flight(
    const F& f, const TransferSetup& s, const dynamics::AdjointNodes< double >& law, double duration, const Tdb& t0,
    const Vec6d& x0, const Tdb& end, const dynamics::Options& options, double light )
{
    const double fraction = law.fractions.empty() ? s.model.fraction : law.fractions.front();
    const double half = std::cos( 0.5 * std::numbers::pi * fraction );
    const dynamics::ArcSegment segment{ .start = t0,
                                        .end = end,
                                        .x = x0,
                                        .mass = s.x0[5],
                                        .thrust = s.model.thrust,
                                        .flow = s.model.thrust / s.model.exhaust,
                                        .mu = s.model.mu,
                                        .threshold = fraction < 1.0 ? half * half : 0.0,
                                        .law = { .start = t0, .duration = duration, .values = law.values },
                                        .active = {},
                                        .eclipses = s.model.eclipses,
                                        .light = light };
    auto flown =
        dynamics::fly_arcs_pass1( f, segment, typename F::Mode{}, dynamics::TwoPassOptions{ .state = options } );
    if ( !flown )
    {
        return std::unexpected{ flown.error() };
    }
    dynamics::Solution< double, 6, time_frames::TimeScale::TDB > out{};
    out.origin = t0;
    out.trajectory.start = t0;
    EnginePieces pieces{
        .on = {}, .on_time = flown->end.on_time, .switches = flown->end.switches, .end_mass = flown->end.mass
    };
    for ( auto& piece : flown->pieces )
    {
        auto& arc = piece.pass1.nominal;
        if ( piece.on )
        {
            pieces.on.emplace_back( ( piece.origin - t0 ).to_seconds(), ( arc.trajectory.end.t - t0 ).to_seconds() );
        }
        out.steps += arc.state.core.accepted;
        out.rejected += arc.state.core.rejected;
        out.evaluations += arc.state.core.evaluations;
        out.trajectory.end = arc.trajectory.end;
        out.end = arc.end;
        std::ranges::move( arc.trajectory.segments, std::back_inserter( out.trajectory.segments ) );
    }
    return std::pair{ std::move( out ), std::move( pieces ) };
}

} // namespace detail::transfer_impl

// Spec 0028 (29): the law of `nodes` over the duration flown in the dynamics f (the model's, in the transfer's axes
// (18)) from the osculating state x0 at t0, thrust on throughout (16) or switched by the design's switch (35), the
// fraction the model's or the law's `fractions` (36); the flight's mean (27) at every pass of x0's true longitude with
// a revolution either side, against the averaged arc of the same law from the setup's start. `until` [s from t0]: the
// flight stopped there, inside the law (revision 20: a commanded week cut where an outage starts); 0: at the law's end.
// `engine` (spec 0041 2.3): the design's switch, or the engine's own (FlightSwitch), off below `light_threshold` of
// the light with eclipses.
template< class F >
[[nodiscard]] std::expected< FlownTransfer, Error > flown_transfer(
    const F& f, const TransferSetup& s, const std::vector< dynamics::Costates< double > >& nodes, double duration,
    const Tdb& t0, const Vec6d& x0, const dynamics::EquinoctialMeanOptions& options = {},
    const std::vector< double >& fractions = {}, double until = 0.0, FlightSwitch engine = FlightSwitch::Design,
    double light_threshold = 0.5 )
{
    if ( std::isnan( until ) || until < 0.0 || until > duration )
    {
        return std::unexpected{ detail::transfer_impl::error(
            std::format( "the flight's stop {} s outside the law's {} s", until, duration ) ) };
    }
    if ( const auto refused = detail::transfer_impl::shadow_refused( f, s ) )
    {
        return std::unexpected{ *refused };
    }
    const auto law = law_in_time( nodes, duration, t0, fractions );
    if ( !law )
    {
        return std::unexpected{ law.error() };
    }
    const bool own = engine == FlightSwitch::Engine;
    if ( own && s.model.eclipses && !( light_threshold > 0.0 && light_threshold < 1.0 ) )
    {
        return std::unexpected{ detail::transfer_impl::error(
            "the light's threshold within ( 0, 1 ) (spec 0041 (2))" ) };
    }
    if ( const auto refused = own ? detail::transfer_impl::engine_refused( s, *law ) : std::nullopt )
    {
        return std::unexpected{ *refused };
    }
    // The design's mass: its flow is the thrust's over the fraction of the time thrust.
    const double flow = std::min( s.model.fraction, 1.0 ) * s.model.thrust / s.model.exhaust;
    const auto stop = time_frames::Duration::nearest( until );
    if ( !stop )
    {
        return std::unexpected{ detail::transfer_impl::error( "the flight's stop out of range" ) };
    }
    const Tdb end = until > 0.0 ? t0 + *stop : law->epochs.back();
    const double flown = ( end - t0 ).to_seconds();
    std::expected< dynamics::Solution< double, 6, time_frames::TimeScale::TDB >, Error > flight;
    detail::transfer_impl::EnginePieces pieces{};
    if ( own )
    {
        auto pieced = detail::transfer_impl::engine_flight(
            f, s, *law, duration, t0, x0, end, options.integration, light_threshold );
        if ( !pieced )
        {
            return std::unexpected{ pieced.error() };
        }
        flight = std::move( pieced->first );
        pieces = std::move( pieced->second );
    }
    else
    {
        const auto coasting = detail::transfer_impl::flight_switch( s, *law, t0 );
        if ( !coasting )
        {
            return std::unexpected{ coasting.error() };
        }
        const dynamics::Steered< F > steered{ .f = &f,
                                              .law = &*law,
                                              .mu = s.model.mu,
                                              .thrust = s.model.thrust,
                                              .flow = flow,
                                              .mass = s.x0[5],
                                              .start = t0,
                                              .coasting = *coasting ? &**coasting : nullptr,
                                              .model = &s.model };
        flight = dynamics::integrate( steered, t0, x0, end, options.integration );
    }
    if ( !flight )
    {
        return std::unexpected{ flight.error() };
    }
    const auto arc = dynamics::propagate_averaged( s.model, *law, t0, s.x0, end, s.integration );
    if ( !arc )
    {
        return std::unexpected{ arc.error() };
    }
    const auto found = dynamics::longitude_passes(
        *flight, s.model.mu, dynamics::equinoctial( x0, s.model.mu ).L, options.event_tolerance );
    if ( !found )
    {
        return std::unexpected{ found.error() };
    }
    // The start is a pass; a root found at it again (rounding) is dropped.
    std::vector< double > passes{ 0.0 };
    const double revolution = dynamics::keplerian_period( x0, s.model.mu );
    for ( const double p : *found )
    {
        if ( p > 0.25 * revolution )
        {
            passes.push_back( p );
        }
    }
    // The design's mass: linear at a constant fraction, the averaged arc's where the fraction varies (36); the
    // engine's own: the start's less the flow over its time on (spec 0041 (4)).
    const bool varying = !law->fractions.empty();
    const double engine_flow = s.model.thrust / s.model.exhaust;
    const auto mass_at = [&]( double t, double designed )
    { return own ? s.x0[5] - engine_flow * pieces.on_until( t ) : ( varying ? designed : s.x0[5] - flow * t ); };
    FlownTransfer out{ .end_epoch = end,
                       .end = flight->end.x,
                       .end_mass = own ? pieces.end_mass : mass_at( flown, arc->end()[5] ),
                       .revolutions = {},
                       .designed_end = arc->end(),
                       .steps = flight->steps,
                       .evaluations = flight->evaluations,
                       .on_time = pieces.on_time,
                       .switches = pieces.switches };
    for ( std::size_t j = 1; j + 1 < passes.size(); ++j )
    {
        const auto mean = dynamics::triangular_mean( *flight, s.model.mu, passes[j - 1], passes[j], passes[j + 1] );
        if ( !mean )
        {
            return std::unexpected{ mean.error() };
        }
        const auto designed = arc->state( mean->epoch );
        if ( !designed )
        {
            return std::unexpected{ designed.error() };
        }
        out.revolutions.push_back(
            FlownRevolution{ .epoch = mean->epoch,
                             .flown = mean->elements,
                             .designed = *designed,
                             .mass = mass_at( ( mean->epoch - t0 ).to_seconds(), ( *designed )[5] ) } );
    }
    return out;
}

// Compiled once for the model's dynamics, plain and turned (ADR-0033; src/transfers.cpp).
extern template std::expected< FlownTransfer, Error > flown_transfer(
    const dynamics::ModelDynamics< double >&, const TransferSetup&, const std::vector< dynamics::Costates< double > >&,
    double, const Tdb&, const Vec6d&, const dynamics::EquinoctialMeanOptions&, const std::vector< double >&, double,
    FlightSwitch, double );
extern template std::expected< FlownTransfer, Error > flown_transfer(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const TransferSetup&,
    const std::vector< dynamics::Costates< double > >&, double, const Tdb&, const Vec6d&,
    const dynamics::EquinoctialMeanOptions&, const std::vector< double >&, double, FlightSwitch, double );

} // namespace lunorbit::problem
