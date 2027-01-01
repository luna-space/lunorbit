// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/model_config.hpp.
#include "lunorbit/dynamics/host/model_config.hpp"

namespace lunorbit::dynamics::detail::model_config_impl
{

std::expected< ModelDescription, Error > read( std::string_view yaml, config::ReadContext& c )
{
    const auto tree = config::parse_yaml( yaml, c.file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< ModelDescription >( *tree, model_schema_version, c );
}

} // namespace lunorbit::dynamics::detail::model_config_impl

namespace lunorbit::dynamics
{

std::expected< ModelDescription, Error > read_model( std::string_view yaml, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file } };
    return detail::model_config_impl::read( yaml, c );
}

std::string write_model( const ModelDescription& description )
{
    return config::emit_yaml( config::write_document( description, model_schema_version ) );
}

std::expected< Model, Error > load_model( const std::filesystem::path& file )
{
    const auto text = config::read_file( file );
    if ( !text )
    {
        return std::unexpected{ text.error() };
    }
    config::ReadContext c{ .file = file.string() };
    auto description = detail::model_config_impl::read( *text, c );
    if ( !description )
    {
        return std::unexpected{ description.error() };
    }
    auto model = build( std::move( *description ), BuildOptions{ .base_directory = file.parent_path() } );
    if ( !model )
    {
        return std::unexpected{ c.locate( model.error() ) };
    }
    return model;
}

std::string model_schema()
{
    return config::document_schema< ModelDescription >( "lunorbit model", model_schema_version );
}

} // namespace lunorbit::dynamics
