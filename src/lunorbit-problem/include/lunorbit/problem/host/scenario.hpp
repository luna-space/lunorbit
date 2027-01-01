// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Scenario documents (spec 0032 section 7.7, increment 4.6 part (b)), tier H: `kind: scenario` binds a universe, a
// trajectory and an optional problem, each the path of its file (relative to the scenario's) or the document in place
// (a mapping with its own keys, `schema_version` and `kind` optional there). Read together, every error collected and
// located in its own file; then the variables, the solve, the scenario written.
#include <algorithm>
#include <array>
#include <cstddef>
#include <expected>
#include <filesystem>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/config/tables.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/problem/host/scenario_solve.hpp"

namespace lunorbit::problem
{

// A scenario read: its universe (resolved), its trajectory and its problem where it has one. The universe's data files
// (kernels, ephemerides, the Earth's orientation, gravity fields, space weather) are made absolute against the
// directory of the file they were written in (the scenario's for a universe in place), so that its flights build
// wherever they run and a scenario written elsewhere still finds them.
// NOLINTBEGIN(readability-redundant-member-init)

// The texts of the quantities and lines read in each document, by address in it (spec 0032 increment 4.7):
// write_scenario writes a value unchanged since it was read as it was read and a changed one in the units it was read
// in. Empty for a scenario made in code.
struct ScenarioTexts
{
    config::TextsRead universe{};
    config::TextsRead trajectory{};
    config::TextsRead problem{};
};

struct Scenario
{
    dynamics::UniverseDescription universe{};
    dynamics::TrajectoryDescription trajectory{};
    std::optional< ProblemDescription > problem{};
    ScenarioTexts texts{};
};
// NOLINTEND(readability-redundant-member-init)

inline constexpr int scenario_schema_version = 1;

namespace detail::scenario_impl
{

namespace fs = std::filesystem;

inline constexpr std::array< std::string_view, 5 > keys{ "schema_version", "kind", "universe", "trajectory",
                                                         "problem" };

// Errors of a document in place: their paths from the scenario's top ("trajectory.timeline.burn.end").
[[nodiscard]] inline std::vector< Error > prefixed( std::vector< Error > errors, std::string_view key )
{
    if ( key.empty() )
    {
        return errors;
    }
    for ( Error& e : errors )
    {
        e.path = e.path.empty() ? std::string{ key } : std::format( "{}.{}", key, e.path );
    }
    return errors;
}

// A document in place given its header where it left it out (`schema_version` and `kind` are the scenario's), in the
// scenario's tree itself: a node is never copied.
template< class T >
void add_header( config::Node& d, int schema_version )
{
    if ( config::find( d, "kind" ) == nullptr )
    {
        config::Entry e{ .key = "kind", .value = config::quoted( std::string{ config::Describe< T >::kind } ) };
        e.value.position = d.position;
        d.entries.insert( d.entries.begin(), std::move( e ) );
    }
    if ( config::find( d, "schema_version" ) == nullptr )
    {
        config::Entry e{ .key = "schema_version", .value = config::plain( std::format( "{}", schema_version ) ) };
        e.value.position = d.position;
        d.entries.insert( d.entries.begin(), std::move( e ) );
    }
}

// What the scenario holds at a key: a file's path, the document in place, or nothing (an error recorded).
struct Part
{
    std::optional< fs::path > file; // the path, against the scenario's directory
    config::Node* node{};           // in place, in the scenario's tree
    std::string key;                // universe, trajectory or problem
    config::Position at{};          // of its value in the scenario
};

class Reader
{
public:
    Reader( std::string_view file, std::vector< Error >* errors )
        : context_{ .file = std::string{ file } }
        , directory_( fs::path{ file }.parent_path() )
        , errors_( errors )
    {
    }

    // The header and the keys, their errors recorded; false where the top is not a mapping.
    [[nodiscard]] bool header( const config::Node& root )
    {
        if ( root.kind != config::NodeKind::Map )
        {
            fail(
                "", root.position,
                std::format( "expected a mapping at the top, got {}", config::kind_name( root.kind ) ) );
            return false;
        }
        const config::Entry* v = config::find( root, "schema_version" );
        if ( v == nullptr )
        {
            fail( "", root.position, "missing key 'schema_version'" );
        }
        else if (
            v->value.kind != config::NodeKind::Scalar || v->value.quoted ||
            v->value.scalar != std::format( "{}", scenario_schema_version ) )
        {
            fail(
                "schema_version", v->value.position,
                std::format(
                    "version '{}' is not supported; this reader reads version {}", v->value.scalar,
                    scenario_schema_version ) );
        }
        const config::Entry* k = config::find( root, "kind" );
        if ( k == nullptr )
        {
            fail( "", root.position, "missing key 'kind' (expected 'kind: scenario')" );
        }
        else if ( k->value.kind != config::NodeKind::Scalar || k->value.scalar != "scenario" )
        {
            fail( "kind", k->value.position, std::format( "expected kind 'scenario', got '{}'", k->value.scalar ) );
        }
        for ( const config::Entry& e : root.entries )
        {
            if ( std::ranges::find( keys, e.key ) == keys.end() )
            {
                fail(
                    e.key, e.position,
                    std::format(
                        "unknown key '{}' (expected universe, trajectory or problem){}", e.key,
                        config::did_you_mean( e.key, keys ) ) );
            }
        }
        return true;
    }

    // The part at key: a path (a string) or a mapping; none where it is absent and optional.
    [[nodiscard]] std::optional< Part > part( config::Node& root, std::string_view key, bool required )
    {
        const auto at = std::ranges::find( root.entries, key, &config::Entry::key );
        config::Entry* e = at == root.entries.end() ? nullptr : &*at;
        if ( e == nullptr )
        {
            if ( required )
            {
                fail( "", root.position, std::format( "missing key '{}'", key ) );
            }
            return std::nullopt;
        }
        if ( e->value.kind == config::NodeKind::Scalar )
        {
            return Part{ .file = directory_ / fs::path{ e->value.scalar },
                         .node = nullptr,
                         .key = std::string{ key },
                         .at = e->value.position };
        }
        if ( e->value.kind == config::NodeKind::Map )
        {
            return Part{ .file = std::nullopt, .node = &e->value, .key = std::string{ key }, .at = e->value.position };
        }
        fail(
            std::string{ key }, e->value.position,
            std::format(
                "expected the path of a {0} file or a {0} in place (a mapping), got {1}", key,
                config::kind_name( e->value.kind ) ) );
        return std::nullopt;
    }

    // A context for a document in place: its positions are the scenario's.
    [[nodiscard]] config::ReadContext in_place_context() const { return config::ReadContext{ .file = context_.file }; }

    [[nodiscard]] const fs::path& directory() const { return directory_; }

    [[nodiscard]] bool failed() const { return !errors_->empty(); }

    // A part's errors; one without a place (its file not read) at the part's value in the scenario.
    void add( std::vector< Error > errors, const Part& part )
    {
        for ( Error& e : errors )
        {
            if ( e.source.empty() )
            {
                e.source = context_.source( part.at );
                e.path = e.path.empty() ? part.key : e.path;
            }
            errors_->push_back( std::move( e ) );
        }
    }

private:
    void fail( std::string path, const config::Position& at, std::string message )
    {
        errors_->push_back( context_.error( std::move( path ), at, std::move( message ) ) );
    }

    config::ReadContext context_;
    fs::path directory_;
    std::vector< Error >* errors_;
};

// A part's document: its file's tree (none in place), its mapping, the context it is read in, the directory its
// relative paths start from and the prefix of its errors' paths (none in a file of its own). Opened in place, never
// moved: `node` may point into `tree`.
struct Document
{
    config::Node tree;
    config::Node* node{};
    config::ReadContext context;
    fs::path directory;
    std::string prefix;
};

// The part's document opened: its file read and parsed, or the scenario's mapping given its header.
template< class T >
[[nodiscard]] std::expected< void, std::vector< Error > > open(
    Document& d, const Part& part, const Reader& r, int schema_version )
{
    if ( part.file )
    {
        const auto text = config::read_file( *part.file );
        if ( !text )
        {
            return std::unexpected{ std::vector{ text.error() } };
        }
        auto tree = config::parse_yaml( *text, part.file->string() );
        if ( !tree )
        {
            return std::unexpected{ std::vector{ tree.error() } };
        }
        d.tree = std::move( *tree );
        d.node = &d.tree;
        d.context = config::ReadContext{ .file = part.file->string() };
        d.directory = part.file->parent_path();
        return {};
    }
    add_header< T >( *part.node, schema_version );
    d.node = part.node;
    d.context = r.in_place_context();
    d.directory = r.directory();
    d.prefix = part.key;
    return {};
}

[[nodiscard]] inline std::expected< dynamics::UniverseDescription, std::vector< Error > > universe_of(
    const Part& part, const Reader& r, config::TextsRead& texts )
{
    Document d;
    if ( auto opened = open< dynamics::UniverseDescription >( d, part, r, dynamics::universe_schema_version ); !opened )
    {
        return std::unexpected{ std::move( opened.error() ) };
    }
    auto u = config::read_document_errors< dynamics::UniverseDescription >(
        *d.node, dynamics::universe_schema_version, d.context );
    if ( !u )
    {
        return std::unexpected{ prefixed( std::move( u.error() ), d.prefix ) };
    }
    dynamics::absolute_paths( *u, d.directory );
    const fs::path& directory = d.directory;
    auto resolved = dynamics::resolve_universe( std::move( *u ), directory );
    if ( !resolved )
    {
        std::vector< Error > errors = std::move( resolved.error() );
        for ( Error& e : errors )
        {
            e = d.context.locate( std::move( e ) );
        }
        return std::unexpected{ prefixed( std::move( errors ), d.prefix ) };
    }
    texts = std::move( d.context.texts );
    return resolved;
}

[[nodiscard]] inline std::expected< dynamics::TrajectoryDescription, std::vector< Error > > trajectory_of(
    const Part& part, const dynamics::UniverseDescription& universe, const Reader& r, config::TextsRead& texts )
{
    Document d;
    if ( auto opened = open< dynamics::TrajectoryDescription >( d, part, r, dynamics::trajectory_schema_version );
         !opened )
    {
        return std::unexpected{ std::move( opened.error() ) };
    }
    auto t = dynamics::detail::trajectory_impl::read_checked( *d.node, universe, d.context );
    if ( !t )
    {
        return std::unexpected{ prefixed( std::move( t.error() ), d.prefix ) };
    }
    texts = std::move( d.context.texts );
    return t;
}

[[nodiscard]] inline std::expected< ProblemDescription, std::vector< Error > > problem_of(
    const Part& part, const dynamics::UniverseDescription& universe, const dynamics::TrajectoryDescription& t,
    const Reader& r, config::TextsRead& texts )
{
    Document d;
    if ( auto opened = open< ProblemDescription >( d, part, r, problem_schema_version ); !opened )
    {
        return std::unexpected{ std::move( opened.error() ) };
    }
    auto p = detail::problem_config_impl::read_checked( *d.node, universe, t, d.context );
    if ( !p )
    {
        return std::unexpected{ prefixed( std::move( p.error() ), d.prefix ) };
    }
    texts = std::move( d.context.texts );
    return p;
}

// The three parts read in order, each with the ones before it; a part that fails stops the ones after it.
[[nodiscard]] inline std::expected< Scenario, std::vector< Error > > read_parts( config::Node& root, Reader& r )
{
    const std::optional< Part > u_part = r.part( root, "universe", true );
    const std::optional< Part > t_part = r.part( root, "trajectory", true );
    const std::optional< Part > p_part = r.part( root, "problem", false );
    std::vector< Error > none;
    if ( !u_part || !t_part || r.failed() )
    {
        return std::unexpected{ std::move( none ) };
    }
    Scenario s;
    auto u = universe_of( *u_part, r, s.texts.universe );
    if ( !u )
    {
        r.add( std::move( u.error() ), *u_part );
        return std::unexpected{ std::move( none ) };
    }
    s.universe = std::move( *u );
    auto t = trajectory_of( *t_part, s.universe, r, s.texts.trajectory );
    if ( !t )
    {
        r.add( std::move( t.error() ), *t_part );
        return std::unexpected{ std::move( none ) };
    }
    s.trajectory = std::move( *t );
    if ( p_part )
    {
        auto p = problem_of( *p_part, s.universe, s.trajectory, r, s.texts.problem );
        if ( !p )
        {
            r.add( std::move( p.error() ), *p_part );
            return std::unexpected{ std::move( none ) };
        }
        s.problem = std::move( *p );
    }
    return s;
}

// A document written in place: its fields without its header, each value unchanged since it was read as it was read
// and a changed one in its units as read.
template< class T >
[[nodiscard]] config::Node written_in_place( const T& v, int schema_version, const config::TextsRead& texts )
{
    config::Node d = config::write_document( v, schema_version, &texts );
    std::erase_if( d.entries, []( const config::Entry& e ) { return e.key == "schema_version" || e.key == "kind"; } );
    return d;
}

// The schema of a part: a file's path, or the document in place with its header optional.
template< class T >
[[nodiscard]] config::Node part_schema( config::SchemaContext& s, std::string_view what, int schema_version )
{
    using config::add;
    config::Node path = config::map();
    add( path, "type", config::quoted( "string" ) );
    add( path, "description",
         config::quoted( std::format( "The path of a {} file, relative to the scenario's.", what ) ) );
    config::Node version = config::map();
    add( version, "const", config::plain( std::format( "{}", schema_version ) ) );
    add( version, "description", config::quoted( "Version of the file format; may be left out." ) );
    config::Node body = config::detail::schema_impl::object< T >( s, {}, "schema_version", std::move( version ) );
    config::detail::schema_impl::add_kind< T >( body );
    for ( config::Entry& e : body.entries )
    {
        if ( e.key == "required" )
        {
            std::erase_if(
                e.value.items,
                []( const config::Node& n ) { return n.scalar == "schema_version" || n.scalar == "kind"; } );
        }
    }
    config::Node alternatives = config::seq();
    alternatives.items.push_back( std::move( path ) );
    alternatives.items.push_back( std::move( body ) );
    config::Node o = config::map();
    add( o, "oneOf", std::move( alternatives ) );
    return o;
}

} // namespace detail::scenario_impl

// A scenario from YAML text, its parts read in order (the universe resolved, the trajectory with it, the problem with
// both), every error collected and each located in its own file; `file` names the scenario in errors, and its
// directory is where the parts' paths start (the working directory for none).
[[nodiscard]] std::expected< Scenario, std::vector< Error > > read_scenario(
    std::string_view yaml, std::string_view file = {} );

// A scenario file read (read_scenario), its parts' paths relative to its directory.
[[nodiscard]] std::expected< Scenario, std::vector< Error > > load_scenario( const std::filesystem::path& file );

// Every free value of the scenario's trajectory with its address, value, bounds and scale, before anything runs.
[[nodiscard]] std::vector< dynamics::TrajectoryVariable > variables( const Scenario& s );

// The scenario's problem solved (section 7.7); without a problem, its trajectory's meetings alone.
[[nodiscard]] std::expected< ScenarioSolution, std::vector< Error > > solve(
    const Scenario& s, const SolveSettings& settings = {} );

// The scenario at a solution's answer (spec 0032 increment 4.8): its universe and trajectory, the solved scenario's
// problem and texts, so that write_scenario writes it in the units it was read in.
[[nodiscard]] Scenario solved_scenario( const Scenario& s, const ScenarioSolution& solution );

// The scenario with its three documents in place (their data files' paths absolute), which read_scenario reads back to
// the same descriptions: a value unchanged since it was read as it was read, a changed one in the units it was read in
// (spec 0032 increment 4.7), one made in code in its field's unit.
[[nodiscard]] std::string write_scenario( const Scenario& s );

// The table document of scenario documents (spec 0032 section 8.1): each part of type `part`, the path of its file or
// the document in place, `of` its root type.
[[nodiscard]] config::Node scenario_tables();

// The JSON Schema of scenario documents (draft 2020-12): each part a path or the document in place, from the tables.
[[nodiscard]] std::string scenario_schema();

} // namespace lunorbit::problem
