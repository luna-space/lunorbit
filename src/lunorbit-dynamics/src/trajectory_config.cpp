// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/trajectory_config.hpp.
#include "lunorbit/dynamics/host/trajectory_config.hpp"

#include <cmath>
#include <initializer_list>
#include <numbers>
#include <optional>
#include <variant>

namespace lunorbit::dynamics::detail::trajectory_impl
{

void declare( config::ReadContext& c, const UniverseDescription& universe )
{
    using config::NameRead;
    using config::type_key;
    for ( const UniverseBody& b : universe.bodies )
    {
        c.names.push_back( NameRead{ .type = type_key< UniverseBody >(), .name = b.name } );
    }
    for ( const UniverseSpacecraft& s : universe.spacecraft )
    {
        c.names.push_back( NameRead{ .type = type_key< UniverseSpacecraft >(), .name = s.name } );
        for ( const UniverseThruster& t : s.thrusters )
        {
            c.names.push_back( NameRead{ .type = type_key< UniverseThruster >(), .name = t.name } );
        }
    }
    for ( const UniverseDynamics& d : universe.dynamics )
    {
        c.names.push_back( NameRead{ .type = type_key< UniverseDynamics >(), .name = d.name } );
    }
    c.names.push_back( NameRead{ .type = type_key< UniverseAxes >(), .name = std::string{ icrf_axes } } );
    for ( const UniverseAxes& a : universe.axes )
    {
        c.names.push_back( NameRead{ .type = type_key< UniverseAxes >(), .name = a.name } );
    }
    for ( const UniverseStation& s : universe.stations )
    {
        c.names.push_back( NameRead{ .type = type_key< UniverseStation >(), .name = s.name } );
    }
}

std::expected< TrajectoryDescription, std::vector< Error > > read_checked(
    const config::Node& tree, const UniverseDescription& universe, config::ReadContext& c )
{
    // Spec 0032 section 12.1: a version-1 trajectory's arcs, refused with the way to the timeline.
    if ( const config::Entry* arcs = tree.kind == config::NodeKind::Map ? config::find( tree, "arcs" ) : nullptr )
    {
        return std::unexpected{ std::vector{ c.error(
            "arcs", arcs->position,
            "a trajectory's entries are its `timeline` since schema_version 2 (spec 0032 section 12): its states as "
            "`type: control` entries, `start: match` as a `type: match` entry, `duration` and `until` as `end`" ) } };
    }
    declare( c, universe );
    auto t = config::read_document_errors< TrajectoryDescription >( tree, trajectory_schema_version, c );
    if ( !t )
    {
        return t;
    }
    std::vector< Error > errors = check_trajectory( *t, universe );
    if ( errors.empty() )
    {
        return t;
    }
    for ( Error& e : errors )
    {
        e = c.locate( std::move( e ) );
    }
    return std::unexpected{ std::move( errors ) };
}

} // namespace lunorbit::dynamics::detail::trajectory_impl

namespace lunorbit::dynamics
{

std::expected< TrajectoryDescription, std::vector< Error > > read_trajectory(
    std::string_view yaml, const UniverseDescription& universe, std::string_view file )
{
    const auto tree = config::parse_yaml( yaml, file );
    if ( !tree )
    {
        return std::unexpected{ std::vector{ tree.error() } };
    }
    config::ReadContext c{ .file = std::string{ file } };
    return detail::trajectory_impl::read_checked( *tree, universe, c );
}

std::expected< TrajectoryDescription, std::vector< Error > > load_trajectory(
    const std::filesystem::path& file, const UniverseDescription& universe )
{
    const auto text = config::read_file( file );
    if ( !text )
    {
        return std::unexpected{ std::vector{ text.error() } };
    }
    return read_trajectory( *text, universe, file.string() );
}

namespace
{

// A value within its bounds.
[[nodiscard]] bool within( const config::Adjustable<>& a, double v ) noexcept
{
    return ( !a.min || v >= *a.min ) && ( !a.max || v <= *a.max );
}

// An angle turned by pi within its bounds: by +pi, else by -pi; none where neither stays within them.
[[nodiscard]] std::optional< double > turned( const config::Adjustable<>& a ) noexcept
{
    for ( const double by : { std::numbers::pi, -std::numbers::pi } )
    {
        if ( within( a, a.value + by ) )
        {
            return a.value + by;
        }
    }
    return std::nullopt;
}

// Section 12.9 (1): an orbit's inclination folded into [0, pi] by its half turns n, the node and the argument of
// perigee turned by pi where n is odd; the orbit unchanged where a value would leave its bounds.
void fold( KeplerianOrbit& k ) noexcept
{
    constexpr double pi = std::numbers::pi;
    const double i = k.inclination.value;
    if ( !std::isfinite( i ) || ( i >= 0.0 && i <= pi ) )
    {
        return;
    }
    const double n = std::floor( i / pi );
    const bool odd = std::fmod( n, 2.0 ) != 0.0;
    const double folded = odd ? ( n + 1.0 ) * pi - i : i - n * pi;
    if ( !within( k.inclination, folded ) )
    {
        return;
    }
    if ( !odd )
    {
        k.inclination.value = folded;
        return;
    }
    const std::optional< double > node = turned( k.node );
    const std::optional< double > argument = turned( k.argument_of_perigee );
    if ( !node || !argument )
    {
        return;
    }
    k.inclination.value = folded;
    k.node.value = *node;
    k.argument_of_perigee.value = *argument;
}

} // namespace

TrajectoryDescription as_written( TrajectoryDescription trajectory )
{
    for ( TimelineEntry& e : trajectory.timeline )
    {
        if ( KeplerianOrbit* k = e.orbit ? std::get_if< KeplerianOrbit >( &*e.orbit ) : nullptr )
        {
            fold( *k );
        }
    }
    return trajectory;
}

std::string write_trajectory( const TrajectoryDescription& trajectory )
{
    return config::emit_yaml( config::write_document( as_written( trajectory ), trajectory_schema_version ) );
}

std::string trajectory_schema()
{
    return config::document_schema< TrajectoryDescription >( "lunorbit trajectory", trajectory_schema_version );
}

} // namespace lunorbit::dynamics
