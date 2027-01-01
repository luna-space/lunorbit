// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/universe_config.hpp.
#include "lunorbit/dynamics/host/universe_config.hpp"

#include <filesystem>
#include <system_error>
#include <variant>
#include <vector>

namespace lunorbit::dynamics
{

namespace
{

namespace fs = std::filesystem;

[[nodiscard]] fs::path rebased( const fs::path& p, const fs::path& directory )
{
    return p.is_relative() && !p.empty() ? ( directory / p ).lexically_normal() : p;
}

void rebase_forces( std::vector< ForceDescription >& forces, const fs::path& directory )
{
    for ( ForceDescription& f : forces )
    {
        if ( auto* sh = std::get_if< SphericalHarmonics >( &f ) )
        {
            sh->field = rebased( sh->field, directory );
        }
        else if ( auto* drag = std::get_if< Drag >( &f ) )
        {
            if ( auto* msis = std::get_if< Nrlmsise00Atmosphere >( &drag->atmosphere ) )
            {
                msis->space_weather = rebased( msis->space_weather, directory );
            }
        }
    }
}

} // namespace

void absolute_paths( UniverseDescription& universe, const fs::path& directory )
{
    std::error_code ec;
    const fs::path a = fs::absolute( directory.empty() ? fs::path{ "." } : directory, ec );
    const fs::path base = ec ? directory : a.lexically_normal();
    for ( auto* paths : { &universe.constants, &universe.ephemerides, &universe.orientations } )
    {
        for ( fs::path& p : *paths )
        {
            p = rebased( p, base );
        }
    }
    if ( universe.earth_orientation )
    {
        for ( fs::path& p : universe.earth_orientation->precession_nutation )
        {
            p = rebased( p, base );
        }
        universe.earth_orientation->eop = rebased( universe.earth_orientation->eop, base );
    }
    for ( UniverseDynamics& d : universe.dynamics )
    {
        rebase_forces( d.forces, base );
    }
}

std::expected< UniverseDescription, std::vector< Error > > read_universe( std::string_view yaml, std::string_view file )
{
    const auto tree = config::parse_yaml( yaml, file );
    if ( !tree )
    {
        return std::unexpected{ std::vector{ tree.error() } };
    }
    config::ReadContext c{ .file = std::string{ file } };
    return config::read_document_errors< UniverseDescription >( *tree, universe_schema_version, c );
}

std::expected< UniverseDescription, std::vector< Error > > load_universe( const std::filesystem::path& file )
{
    const auto text = config::read_file( file );
    if ( !text )
    {
        return std::unexpected{ std::vector{ text.error() } };
    }
    const auto tree = config::parse_yaml( *text, file.string() );
    if ( !tree )
    {
        return std::unexpected{ std::vector{ tree.error() } };
    }
    config::ReadContext c{ .file = file.string() };
    auto universe = config::read_document_errors< UniverseDescription >( *tree, universe_schema_version, c );
    if ( !universe )
    {
        return universe;
    }
    auto resolved = resolve_universe( std::move( *universe ), file.parent_path() );
    if ( !resolved )
    {
        for ( Error& e : resolved.error() )
        {
            e = c.locate( std::move( e ) );
        }
        return resolved;
    }
    absolute_paths( *resolved, file.parent_path() );
    return resolved;
}

std::string write_universe( const UniverseDescription& universe )
{
    return config::emit_yaml( config::write_document( universe, universe_schema_version ) );
}

std::string universe_schema()
{
    return config::document_schema< UniverseDescription >( "lunorbit universe", universe_schema_version );
}

} // namespace lunorbit::dynamics
