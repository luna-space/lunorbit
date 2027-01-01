// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A trajectory's free values as the columns of its partials (spec 0032 section 6.5), tier H: the variables in the
// document's order, then the universe's free values its arcs use; where each adjustable value sits among them; the
// partials of an end (its state, mass and epoch) by the columns they touch; a state's own rows, its Cartesian state
// through keplerian_state in dual numbers; the descriptions with their free values set (with_values, section 7.7).
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <expected>
#include <format>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/costate_law.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// NOLINTBEGIN(readability-redundant-member-init)

// A free value: its path (the key's address), its value, bounds and scale in the internal units (km, s, kg, rad, kN);
// an epoch's as seconds from its value (its value 0).
struct TrajectoryVariable
{
    std::string path{};
    double value{ 0.0 };
    std::optional< double > min{};
    std::optional< double > max{};
    std::optional< double > scale{};
    std::optional< time_frames::Epoch< time_frames::TimeScale::TDB > > epoch{}; // an epoch's value as written
};

// Where a state's adjustable values sit among the variables (none: fixed): the elements in the orbit's order (a, e,
// i, node, argument of perigee, true anomaly).
struct StateColumns
{
    std::optional< std::size_t > epoch{};
    std::optional< std::size_t > mass{};
    std::array< std::optional< std::size_t >, 6 > elements{};
    // Spec 0042 section 4.3 (part 3): the state as a whole, the first of six columns (the position and the velocity
    // the state starts its flight with, about its dynamics' centre along ICRF), where a flight is asked for them.
    std::optional< std::size_t > whole{};
};

// Where an arc's adjustable values sit: its duration or its end's epoch, its law's two parameters (alpha and beta, or u
// and w; the thrust's, or an impulse's) or a costates law's free nodes (the first of each one's four, section 7.9), its
// fraction, its thruster's thrust and specific impulse (the universe's, shared by the arcs of that thruster; an
// impulse's thruster its specific impulse alone), and an impulse's delta_v and drop.
struct ArcColumns
{
    std::optional< std::size_t > duration{};
    std::optional< std::size_t > end_epoch{}; // an end at an epoch (section 12.1), in the duration's stead
    std::array< std::optional< std::size_t >, 2 > law{};
    std::vector< std::optional< std::size_t > > nodes{}; // a costates law's, by node
    std::optional< std::size_t > fraction{};
    std::optional< std::size_t > thrust{};
    std::optional< std::size_t > specific_impulse{};
    std::optional< std::size_t > delta_v{};
    std::optional< std::size_t > mass_drop{};
};

struct TrajectoryColumns
{
    std::vector< TrajectoryVariable > variables{};
    std::vector< std::optional< StateColumns > > states{}; // by boundary (section 2.2): none where no state is given
    std::vector< ArcColumns > arcs{};
};

// Columns asked of a flight beyond its trajectory's free values (spec 0042 section 4.3, part 3), after them in this
// order: each control point's state as a whole (six columns: `states`, by name), then each parameter of a dynamics.
struct ParameterColumn
{
    std::string dynamics{};
    std::string name{};
};

struct FlightColumns
{
    std::vector< std::string > states{};
    std::vector< ParameterColumn > parameters{};

    [[nodiscard]] bool empty() const noexcept { return states.empty() && parameters.empty(); }
};

// The partials of an end's eight rows ( x [km, km/s], mass [kg], epoch [s] ) by the columns they touch: `columns`
// sorted, `rows` 8 x columns.size().
struct EndPartials
{
    std::vector< std::size_t > columns{};
    Eigen::Matrix< double, 8, Eigen::Dynamic > rows{};
};

// NOLINTEND(readability-redundant-member-init)

using EndRows = Eigen::Matrix< double, 8, 1 >;

// Sums of partials by column: blocks times partials, and single columns.
class PartialsSum
{
public:
    // Adds a ( 8 x 8 ) times p.
    void add( const Eigen::Matrix< double, 8, 8 >& a, const EndPartials& p )
    {
        for ( std::size_t j = 0; j < p.columns.size(); ++j )
        {
            column( p.columns[j] ) += a * p.rows.col( static_cast< Eigen::Index >( j ) );
        }
    }

    void add( const EndPartials& p )
    {
        for ( std::size_t j = 0; j < p.columns.size(); ++j )
        {
            column( p.columns[j] ) += p.rows.col( static_cast< Eigen::Index >( j ) );
        }
    }

    // Adds v to column c, if c is a variable's.
    void add( std::optional< std::size_t > c, const EndRows& v )
    {
        if ( c )
        {
            column( *c ) += v;
        }
    }

    [[nodiscard]] EndPartials done() const
    {
        EndPartials out;
        out.rows.resize( 8, static_cast< Eigen::Index >( columns_.size() ) );
        Eigen::Index j = 0;
        for ( const auto& [c, v] : columns_ )
        {
            out.columns.push_back( c );
            out.rows.col( j++ ) = v;
        }
        return out;
    }

private:
    EndRows& column( std::size_t c ) { return columns_.try_emplace( c, EndRows::Zero() ).first->second; }

    std::map< std::size_t, EndRows > columns_;
};

// a - b, column by column.
[[nodiscard]] inline EndPartials difference( const EndPartials& a, const EndPartials& b )
{
    PartialsSum s;
    s.add( a );
    s.add( Eigen::Matrix< double, 8, 8 >( -Eigen::Matrix< double, 8, 8 >::Identity() ), b );
    return s.done();
}

// The partials as a dense 8 x n matrix (n the variables).
[[nodiscard]] inline Eigen::Matrix< double, 8, Eigen::Dynamic > dense( const EndPartials& p, std::size_t n )
{
    Eigen::Matrix< double, 8, Eigen::Dynamic > out =
        Eigen::Matrix< double, 8, Eigen::Dynamic >::Zero( 8, static_cast< Eigen::Index >( n ) );
    for ( std::size_t j = 0; j < p.columns.size(); ++j )
    {
        out.col( static_cast< Eigen::Index >( p.columns[j] ) ) = p.rows.col( static_cast< Eigen::Index >( j ) );
    }
    return out;
}

namespace detail::variables_impl
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

// The walk's sink that lists each free value as a variable.
struct Collect
{
    std::vector< TrajectoryVariable >* out;

    [[nodiscard]] std::optional< std::size_t > add( const config::Adjustable<>& a, std::string path ) const
    {
        if ( !a.free )
        {
            return std::nullopt;
        }
        out->push_back(
            TrajectoryVariable{
                .path = std::move( path ), .value = a.value, .min = a.min, .max = a.max, .scale = a.scale } );
        return out->size() - 1;
    }

    [[nodiscard]] std::optional< std::size_t > add( const config::Adjustable< Tdb >& a, std::string path ) const
    {
        if ( !a.free )
        {
            return std::nullopt;
        }
        const auto from = [&]( const std::optional< Tdb >& e ) -> std::optional< double >
        {
            if ( !e )
            {
                return std::nullopt;
            }
            return ( *e - a.value ).to_seconds();
        };
        out->push_back(
            TrajectoryVariable{ .path = std::move( path ),
                                .value = 0.0,
                                .min = from( a.min ),
                                .max = from( a.max ),
                                .scale = a.scale,
                                .epoch = a.value } );
        return out->size() - 1;
    }

    // A free costate node's four coordinates on its sphere (section 7.9): 0 about the node as written, or those
    // with_values moved it by.
    [[nodiscard]] std::optional< std::size_t > add( const CostateNode& n, const std::string& path ) const
    {
        if ( !n.free )
        {
            return std::nullopt;
        }
        for ( int k = 0; k < 4; ++k )
        {
            out->push_back(
                TrajectoryVariable{ .path = std::format( "{}[{}]", path, k ),
                                    .value = n.sphere ? n.sphere->w[k] : 0.0,
                                    .min = std::nullopt,
                                    .max = std::nullopt,
                                    .scale = n.scale } );
        }
        return out->size() - 4;
    }
};

// The walk's sink that sets each free value from x in the variables' order (an epoch moved by its seconds).
struct Assign
{
    std::span< const double > x;
    std::size_t next{ 0 };
    std::optional< Error > failed;

    [[nodiscard]] std::optional< std::size_t > take()
    {
        if ( next >= x.size() )
        {
            ++next; // counted, so that the count's error names how many were wanted
            return std::nullopt;
        }
        return next++;
    }

    std::optional< std::size_t > add( config::Adjustable<>& a, const std::string& /*path*/ )
    {
        if ( !a.free )
        {
            return std::nullopt;
        }
        const auto i = take();
        if ( i )
        {
            a.value = x[*i];
        }
        return i;
    }

    std::optional< std::size_t > add( config::Adjustable< Tdb >& a, const std::string& path )
    {
        if ( !a.free )
        {
            return std::nullopt;
        }
        const auto i = take();
        if ( !i )
        {
            return i;
        }
        const auto d = time_frames::Duration::nearest( x[*i] );
        if ( !d )
        {
            failed = Error{ .component = "dynamics.variables",
                            .message = std::format( "the epoch moved by {} s is out of range", x[*i] ),
                            .path = path };
            return i;
        }
        a.value = a.value + *d;
        return i;
    }

    // A free costate node moved on its sphere about the node as first written (section 7.9): | c | S( c / | c |, w ),
    // the sphere kept for the flight's partials; where w is the node's own (0 about its value), the node unchanged.
    std::optional< std::size_t > add( CostateNode& n, const std::string& /*path*/ )
    {
        if ( !n.free )
        {
            return std::nullopt;
        }
        std::optional< std::size_t > first;
        Vec< double, 4 > w;
        for ( int k = 0; k < 4; ++k )
        {
            const auto i = take();
            if ( !i )
            {
                return std::nullopt;
            }
            first = first.value_or( *i );
            w[k] = x[*i];
        }
        const CostateSphere was =
            n.sphere.value_or( CostateSphere{ .centre = n.value, .w = Vec< double, 4 >::Zero() } );
        if ( ( w.array() == was.w.array() ).all() )
        {
            return first;
        }
        const double size = was.centre.norm();
        const Costates< double > unit = was.centre / size;
        n.value = size * on_sphere( unit, costate_complement( unit ), w );
        n.sphere = CostateSphere{ .centre = was.centre, .w = w };
        return first;
    }
};

// The walk's sink that frees the values asked by path (spec 0042 section 4.3, part 3), fixed in the document or not:
// `found` counts each asked path's values met, `met` is every path the walk met (an unknown one's nearest).
struct Free
{
    std::span< const std::string > asked;
    std::vector< std::size_t > found;
    std::vector< std::string > met;

    [[nodiscard]] bool wanted( const std::string& path )
    {
        met.push_back( path );
        const auto at = std::ranges::find( asked, path );
        if ( at == asked.end() )
        {
            return false;
        }
        ++found[static_cast< std::size_t >( at - asked.begin() )];
        return true;
    }

    template< class T >
    std::optional< std::size_t > add( config::Adjustable< T >& a, const std::string& path )
    {
        if ( wanted( path ) )
        {
            a.free = true;
        }
        return std::nullopt;
    }

    // A costates law's node is free with any of its four coordinates.
    std::optional< std::size_t > add( CostateNode& n, const std::string& path )
    {
        for ( int k = 0; k < 4; ++k )
        {
            if ( wanted( std::format( "{}[{}]", path, k ) ) )
            {
                n.free = true;
            }
        }
        return std::nullopt;
    }
};

// A free costate node's costates by its four unknowns w at their value (section 7.9): lambda = | c | S( c / | c |, w )
// about the centre c it moves on (the node as first written), Assign's map.
[[nodiscard]] inline CostateBasis sphere_map( const CostateNode& n )
{
    const CostateSphere at = n.sphere.value_or( CostateSphere{ .centre = n.value, .w = Vec< double, 4 >::Zero() } );
    const double size = at.centre.norm();
    const Costates< double > unit = at.centre / size;
    using D4 = math::Dual< double, math::Static< 4 > >;
    Vec< D4, 4 > w;
    for ( std::size_t k = 0; k < 4; ++k )
    {
        w[static_cast< Eigen::Index >( k )] = D4::variable( at.w[static_cast< Eigen::Index >( k )], k );
    }
    const Costates< D4 > lambda = on_sphere( unit, costate_complement( unit ), w );
    CostateBasis out;
    for ( Eigen::Index j = 0; j < 5; ++j )
    {
        for ( Eigen::Index k = 0; k < 4; ++k )
        {
            out( j, k ) = size * lambda[j].d[static_cast< std::size_t >( k )];
        }
    }
    return out;
}

template< class Sink, class Epoch, class Mass, class Orbit >
[[nodiscard]] StateColumns state_columns( Sink& out, Epoch& epoch, Mass& mass, Orbit& orbit, const std::string& at )
{
    StateColumns c;
    c.epoch = out.add( epoch, at + ".epoch" );
    c.mass = out.add( mass, at + ".mass" );
    // Its six elements or components (section 10.1), in the orbit's order.
    std::visit(
        [&]< class O >( O& o )
        {
            if constexpr ( std::same_as< std::remove_const_t< O >, CartesianOrbit > )
            {
                const std::array components{
                    std::pair{ &o.x, std::string_view{ "x" } },   std::pair{ &o.y, std::string_view{ "y" } },
                    std::pair{ &o.z, std::string_view{ "z" } },   std::pair{ &o.vx, std::string_view{ "vx" } },
                    std::pair{ &o.vy, std::string_view{ "vy" } }, std::pair{ &o.vz, std::string_view{ "vz" } },
                };
                for ( std::size_t j = 0; j < 6; ++j )
                {
                    c.elements[j] =
                        out.add( *components[j].first, std::format( "{}.orbit.{}", at, components[j].second ) );
                }
            }
            else if constexpr ( std::same_as< std::remove_const_t< O >, AsymptoteOrbit > )
            {
                // Spec 0036 section 2.2: in (1) to (3)'s order.
                const std::array values{
                    std::pair{ &o.periapsis_radius, std::string_view{ "periapsis_radius" } },
                    std::pair{ &o.v_infinity, std::string_view{ "v_infinity" } },
                    std::pair{ &o.right_ascension, std::string_view{ "right_ascension" } },
                    std::pair{ &o.declination, std::string_view{ "declination" } },
                    std::pair{ &o.b_plane_angle, std::string_view{ "b_plane_angle" } },
                    std::pair{ &o.true_anomaly, std::string_view{ "true_anomaly" } },
                };
                for ( std::size_t j = 0; j < 6; ++j )
                {
                    c.elements[j] = out.add( *values[j].first, std::format( "{}.orbit.{}", at, values[j].second ) );
                }
            }
            else
            {
                // The semi-major axis or the periapsis radius first (spec 0036 section 2.1; neither is
                // check_trajectory's error, and leaves its column out).
                if ( o.semi_major_axis )
                {
                    c.elements[0] = out.add( *o.semi_major_axis, std::format( "{}.orbit.semi_major_axis", at ) );
                }
                else if ( o.periapsis_radius )
                {
                    c.elements[0] = out.add( *o.periapsis_radius, std::format( "{}.orbit.periapsis_radius", at ) );
                }
                const std::array elements{
                    std::pair{ &o.eccentricity, std::string_view{ "eccentricity" } },
                    std::pair{ &o.inclination, std::string_view{ "inclination" } },
                    std::pair{ &o.node, std::string_view{ "node" } },
                    std::pair{ &o.argument_of_perigee, std::string_view{ "argument_of_perigee" } },
                    std::pair{ &o.true_anomaly, std::string_view{ "true_anomaly" } },
                };
                for ( std::size_t j = 0; j < 5; ++j )
                {
                    c.elements[j + 1] =
                        out.add( *elements[j].first, std::format( "{}.orbit.{}", at, elements[j].second ) );
                }
            }
        },
        orbit );
    return c;
}

// A law's parameters' columns, their paths under `at`: two angles or coordinates, or a costates law's free nodes.
template< class Sink, class Law >
void law_columns( Sink& out, Law& law, const std::string& at, ArcColumns& c )
{
    std::visit(
        [&]< class L >( L& l )
        {
            if constexpr ( std::same_as< std::remove_const_t< L >, SphericalLaw > )
            {
                c.law[0] = out.add( l.in_plane, at + ".in_plane" );
                c.law[1] = out.add( l.out_of_plane, at + ".out_of_plane" );
            }
            else if constexpr ( std::same_as< std::remove_const_t< L >, StereographicLaw > )
            {
                c.law[0] = out.add( l.u, at + ".u" );
                c.law[1] = out.add( l.w, at + ".w" );
            }
            else if constexpr ( std::same_as< std::remove_const_t< L >, CostatesLaw > )
            {
                c.nodes.clear();
                for ( std::size_t i = 0; i < l.nodes.size(); ++i )
                {
                    c.nodes.push_back( out.add( l.nodes[i], std::format( "{}.nodes[{}]", at, i ) ) );
                }
            }
        },
        law );
}

// Arc k's own free values: its thrust's law and fraction, its end's duration or epoch, an impulse's delta_v, law and
// drop.
template< class Sink, class Entry >
void arc_columns( Sink& sink, ArcColumns& c, Entry& a )
{
    using detail::trajectory_impl::entry_path;
    if ( auto& thrust = a.thrust )
    {
        law_columns( sink, thrust->law, entry_path( a, "thrust.law" ), c );
        if ( auto& fraction = thrust->fraction )
        {
            c.fraction = sink.add( *fraction, entry_path( a, "thrust.fraction" ) );
        }
    }
    if ( auto& end = a.end )
    {
        if ( auto& duration = end->duration )
        {
            c.duration = sink.add( *duration, entry_path( a, "end" ) );
        }
        else if ( auto& epoch = end->epoch )
        {
            c.end_epoch = sink.add( *epoch, entry_path( a, "end" ) );
        }
    }
    if ( auto& delta_v = a.delta_v )
    {
        c.delta_v = sink.add( *delta_v, entry_path( a, "delta_v" ) );
    }
    if ( auto& law = a.law )
    {
        law_columns( sink, *law, entry_path( a, "law" ), c );
    }
    if ( auto& drop = a.mass_drop )
    {
        c.mass_drop = sink.add( *drop, entry_path( a, "mass_drop" ) );
    }
}

// The walk over a trajectory's and its universe's free values (section 6.5's order), each given to the sink: the
// timeline's entries in order (a control point's state, an arc's own values), then the thrusters'.
template< class Sink, class Universe, class Trajectory >
[[nodiscard]] TrajectoryColumns walk( Sink& sink, Universe& universe, Trajectory& t )
{
    using detail::trajectory_impl::entry_path;
    TrajectoryColumns out;
    const auto n = static_cast< std::size_t >( std::ranges::count_if( t.timeline, &TimelineEntry::arc ) );
    out.states.resize( n + 1 );
    out.arcs.resize( n );
    std::size_t k = 0;
    for ( auto& e : t.timeline )
    {
        if ( e.arc() )
        {
            arc_columns( sink, out.arcs[k++], e );
        }
        else if ( e.control() && e.epoch && e.mass && e.orbit )
        {
            out.states[k] = state_columns( sink, *e.epoch, *e.mass, *e.orbit, entry_path( e ) );
        }
    }
    const auto craft = std::ranges::find( universe.spacecraft, t.spacecraft.name, &UniverseSpacecraft::name );
    if ( craft == universe.spacecraft.end() )
    {
        return out;
    }
    const Timeline timeline = timeline_of( t );
    for ( auto& thruster : craft->thrusters )
    {
        const auto in_thrust = [&]( const TimelineEntry* a )
        { return a->thrust && a->thrust->thruster.name == thruster.name; };
        const auto in_impulse = [&]( const TimelineEntry* a )
        { return a->impulse() && a->thruster && a->thruster->name == thruster.name; };
        const bool thrusts = std::ranges::any_of( timeline.arcs, in_thrust );
        if ( !thrusts && std::ranges::none_of( timeline.arcs, in_impulse ) )
        {
            continue;
        }
        // An impulse's mass depends on the specific impulse alone: the thrust is a column where an arc thrusts.
        const std::string at = std::format( "spacecraft.{}.thrusters.{}", craft->name, thruster.name );
        const auto thrust = thrusts ? sink.add( thruster.thrust, at + ".thrust" ) : std::nullopt;
        const auto isp = sink.add( thruster.specific_impulse, at + ".specific_impulse" );
        for ( std::size_t j = 0; j < n; ++j )
        {
            if ( in_thrust( timeline.arcs[j] ) )
            {
                out.arcs[j].thrust = thrust;
            }
            if ( in_thrust( timeline.arcs[j] ) || in_impulse( timeline.arcs[j] ) )
            {
                out.arcs[j].specific_impulse = isp;
            }
        }
    }
    return out;
}

} // namespace detail::variables_impl

// The variables of a trajectory checked against its universe (check_trajectory): each timeline entry's free values in
// the document's order (a control point's epoch, mass and the orbit's elements; an arc's thrust's law and fraction,
// its end's duration or epoch, an impulse's delta_v, law and drop), then the free thrust (where an arc thrusts with
// it) and specific impulse of each thruster an arc uses, in the universe's order.
[[nodiscard]] TrajectoryColumns trajectory_columns(
    const UniverseDescription& universe, const TrajectoryDescription& t );

[[nodiscard]] std::vector< TrajectoryVariable > trajectory_variables(
    const UniverseDescription& universe, const TrajectoryDescription& t );

// A universe and a trajectory with their free values set (with_values).
struct WithValues
{
    UniverseDescription universe;
    TrajectoryDescription trajectory;
};

// Spec 0032 section 7.7 (increment 4.6): the descriptions with each free value set from x, in the variables' order and
// internal units (trajectory_variables), an epoch moved by its seconds from its value as written; nothing else
// changed, so that the variables' own values give back the same descriptions to the bit.
[[nodiscard]] std::expected< WithValues, Error > with_values(
    const UniverseDescription& universe, const TrajectoryDescription& t, std::span< const double > x );

// Spec 0042 section 4.3 (part 3): the descriptions with the values at `paths` free (trajectory_variables' paths, a
// costates law's node by any of its four coordinates), fixed in the document or not: nothing else changed, so that
// their flight is the same to the bit and its variables have a column for each. A path that is no value's is an
// error with the nearest one.
[[nodiscard]] std::expected< WithValues, std::vector< Error > > freed(
    const UniverseDescription& universe, const TrajectoryDescription& t, std::span< const std::string > paths );

// Every value `freed` takes, by its path, in the variables' order: the trajectory's adjustable values, free or not.
[[nodiscard]] std::vector< std::string > value_paths(
    const UniverseDescription& universe, const TrajectoryDescription& t );

// A state's own rows (spec 0032 section 6.5): its Cartesian state by its elements through keplerian_state in dual
// numbers, its mass's and its epoch's rows each its variable's.
// The axes of a state's orbit at its epoch (section 7.1): their rows in ICRF, the rows' rate [1/s] and its rate
// [1/s^2] (zero for fixed axes; the second for a Cartesian state's relative velocity, section 10.1, whose epoch
// partial carries d( Q̇ᵀ r ) / dt).
struct StateAxes
{
    Mat3d rows{ Mat3d::Identity() };
    Mat3d rate{ Mat3d::Zero() };
    Mat3d acceleration{ Mat3d::Zero() };
};

// A state's rows (section 6.5) in ICRF's axes: its Cartesian state by its elements (or its components, section 10.1),
// its mass and its epoch; where its orbit's axes are not ICRF's, the rows turned by them (a Cartesian state's velocity
// with the transport term, 10.1 (1)), and the epoch's column with the axes' rate (of date); where
// its centre is not its dynamics' (section 9.4), the epoch's column with the centre's motion about the dynamics'
// centre, `centre_rate` [km/s, km/s^2]. `gm` its centre's.
[[nodiscard]] EndPartials state_partials(
    const StateDescription& s, double gm, const StateColumns& c, const std::optional< StateAxes >& axes = std::nullopt,
    const Vec6d& centre_rate = Vec6d::Zero() );

} // namespace lunorbit::dynamics
