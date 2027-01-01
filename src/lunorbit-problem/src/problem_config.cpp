// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/problem/host/problem_config.hpp.
#include "lunorbit/problem/host/problem_config.hpp"

namespace lunorbit::problem::detail::problem_config_impl
{

void declare(
    config::ReadContext& c, const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t )
{
    dynamics::detail::trajectory_impl::declare( c, universe );
    for ( const dynamics::TimelineEntry& e : t.timeline )
    {
        c.names.push_back( config::NameRead{ .type = config::type_key< dynamics::TimelineEntry >(), .name = e.name } );
    }
}

std::expected< ProblemDescription, std::vector< Error > > read_checked(
    const config::Node& tree, const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t,
    config::ReadContext& c )
{
    declare( c, universe, t );
    auto p = config::read_document_errors< ProblemDescription >( tree, problem_schema_version, c );
    if ( !p )
    {
        return p;
    }
    std::vector< Error > errors = check_problem( *p, t, universe );
    if ( errors.empty() )
    {
        return p;
    }
    for ( Error& e : errors )
    {
        e = c.locate( std::move( e ) );
    }
    return std::unexpected{ std::move( errors ) };
}

} // namespace lunorbit::problem::detail::problem_config_impl

namespace lunorbit::problem
{

std::expected< ProblemDescription, std::vector< Error > > read_problem(
    std::string_view yaml, const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t,
    std::string_view file )
{
    const auto tree = config::parse_yaml( yaml, file );
    if ( !tree )
    {
        return std::unexpected{ std::vector{ tree.error() } };
    }
    config::ReadContext c{ .file = std::string{ file } };
    return detail::problem_config_impl::read_checked( *tree, universe, t, c );
}

std::expected< ProblemDescription, std::vector< Error > > load_problem(
    const std::filesystem::path& file, const dynamics::UniverseDescription& universe,
    const dynamics::TrajectoryDescription& t )
{
    const auto text = config::read_file( file );
    if ( !text )
    {
        return std::unexpected{ std::vector{ text.error() } };
    }
    return read_problem( *text, universe, t, file.string() );
}

std::string write_problem( const ProblemDescription& problem )
{
    return config::emit_yaml( config::write_document( problem, problem_schema_version ) );
}

std::string problem_schema()
{
    return config::document_schema< ProblemDescription >( "lunorbit problem", problem_schema_version );
}

} // namespace lunorbit::problem
