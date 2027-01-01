// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/problem/host/scenario.hpp.
#include "lunorbit/problem/host/scenario.hpp"

namespace lunorbit::problem
{

std::expected< Scenario, std::vector< Error > > read_scenario( std::string_view yaml, std::string_view file )
{
    namespace impl = detail::scenario_impl;
    auto tree = config::parse_yaml( yaml, file );
    if ( !tree )
    {
        return std::unexpected{ std::vector{ tree.error() } };
    }
    std::vector< Error > errors;
    impl::Reader r( file, &errors );
    if ( !r.header( *tree ) )
    {
        return std::unexpected{ std::move( errors ) };
    }
    auto s = impl::read_parts( *tree, r );
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return s;
}

std::expected< Scenario, std::vector< Error > > load_scenario( const std::filesystem::path& file )
{
    const auto text = config::read_file( file );
    if ( !text )
    {
        return std::unexpected{ std::vector{ text.error() } };
    }
    return read_scenario( *text, file.string() );
}

std::vector< dynamics::TrajectoryVariable > variables( const Scenario& s )
{
    return dynamics::trajectory_variables( s.universe, s.trajectory );
}

std::expected< ScenarioSolution, std::vector< Error > > solve( const Scenario& s, const SolveSettings& settings )
{
    return solve( s.universe, s.trajectory, s.problem.value_or( ProblemDescription{} ), settings );
}

Scenario solved_scenario( const Scenario& s, const ScenarioSolution& solution )
{
    return Scenario{
        .universe = solution.universe, .trajectory = solution.trajectory, .problem = s.problem, .texts = s.texts
    };
}

std::string write_scenario( const Scenario& s )
{
    namespace impl = detail::scenario_impl;
    config::Node root = config::map();
    config::add( root, "schema_version", config::plain( std::format( "{}", scenario_schema_version ) ) );
    config::add( root, "kind", config::quoted( "scenario" ) );
    config::add(
        root, "universe", impl::written_in_place( s.universe, dynamics::universe_schema_version, s.texts.universe ) );
    config::add(
        root, "trajectory",
        impl::written_in_place(
            dynamics::as_written( s.trajectory ), dynamics::trajectory_schema_version, s.texts.trajectory ) );
    if ( s.problem )
    {
        config::add( root, "problem", impl::written_in_place( *s.problem, problem_schema_version, s.texts.problem ) );
    }
    return config::emit_yaml( root );
}

config::Node scenario_tables()
{
    using config::add;
    config::TablesContext c;
    config::Node fields = config::seq();
    const auto part = [&]( std::string_view key, std::string_view of, bool required )
    {
        config::Node f = config::map();
        add( f, "key", config::quoted( std::string{ key } ) );
        add( f, "doc",
             config::quoted(
                 std::format(
                     "The {}: the path of its file, relative to the scenario's, or the document in place.", key ) ) );
        add( f, "type", config::quoted( "part" ) );
        add( f, "of", config::quoted( std::string{ of } ) );
        add( f, "required", config::plain( required ? "true" : "false" ) );
        fields.items.push_back( std::move( f ) );
    };
    part( "universe", config::define_table< dynamics::UniverseDescription >( c ), true );
    part( "trajectory", config::define_table< dynamics::TrajectoryDescription >( c ), true );
    part( "problem", config::define_table< ProblemDescription >( c ), false );
    config::Node scenario = config::map();
    add( scenario, "doc",
         config::quoted( "A scenario: a universe, a trajectory and optionally a problem, solved together." ) );
    add( scenario, "kind", config::quoted( "scenario" ) );
    add( scenario, "fields", std::move( fields ) );
    config::Node types = config::map();
    add( types, "Scenario", std::move( scenario ) );
    for ( config::Entry& e : c.types.entries )
    {
        types.entries.push_back( std::move( e ) );
    }
    config::Node d = config::map();
    add( d, "root", config::quoted( "Scenario" ) );
    add( d, "types", std::move( types ) );
    return d;
}

std::string scenario_schema()
{
    namespace impl = detail::scenario_impl;
    using config::add;
    config::SchemaContext s;
    config::Node version = config::map();
    add( version, "const", config::plain( std::format( "{}", scenario_schema_version ) ) );
    add( version, "description", config::quoted( "Version of the file format." ) );
    config::Node kind = config::map();
    add( kind, "const", config::quoted( "scenario" ) );
    add( kind, "description", config::quoted( "The document's kind." ) );
    config::Node properties = config::map();
    add( properties, "schema_version", std::move( version ) );
    add( properties, "kind", std::move( kind ) );
    add( properties, "universe",
         impl::part_schema< dynamics::UniverseDescription >( s, "universe", dynamics::universe_schema_version ) );
    add( properties, "trajectory",
         impl::part_schema< dynamics::TrajectoryDescription >( s, "trajectory", dynamics::trajectory_schema_version ) );
    add( properties, "problem", impl::part_schema< ProblemDescription >( s, "problem", problem_schema_version ) );
    config::Node required = config::seq();
    for ( const std::string_view k : { "schema_version", "kind", "universe", "trajectory" } )
    {
        required.items.push_back( config::quoted( std::string{ k } ) );
    }
    config::Node root = config::map();
    add( root, "$schema", config::quoted( "https://json-schema.org/draft/2020-12/schema" ) );
    add( root, "title", config::quoted( "lunorbit scenario" ) );
    add( root, "type", config::quoted( "object" ) );
    add( root, "description",
         config::quoted(
             "A scenario: a universe, a trajectory and an optional problem, each the path of its file or the "
             "document in place." ) );
    add( root, "properties", std::move( properties ) );
    add( root, "required", std::move( required ) );
    add( root, "additionalProperties", config::plain( "false" ) );
    add( root, "$defs", std::move( s.defs ) );
    return config::emit_json( root );
}

} // namespace lunorbit::problem
