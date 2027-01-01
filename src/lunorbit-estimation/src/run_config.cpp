// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/estimation/host/run_config.hpp.
#include "lunorbit/estimation/host/run_config.hpp"

namespace lunorbit::estimation
{

std::expected< RunDescription, Error > read_run( std::string_view yaml, config::ReadContext& context )
{
    context.component = "estimation.run";
    const auto tree = config::parse_yaml( yaml, context.file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< RunDescription >( *tree, run_schema_version, context );
}

std::expected< RunDescription, Error > read_run( std::string_view yaml, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file } };
    return read_run( yaml, c );
}

std::string write_run( const RunDescription& description )
{
    return config::emit_yaml( config::write_document( description, run_schema_version ) );
}

std::string run_schema()
{
    return config::document_schema< RunDescription >( "lunorbit OD run", run_schema_version );
}

std::string write_result( const RunDocument& document )
{
    return config::emit_json( config::write_document( document, result_schema_version ) );
}

std::expected< RunDocument, Error > read_result( std::string_view json, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file }, .component = "estimation.result" };
    const auto tree = config::parse_result( json, file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< RunDocument >( *tree, result_schema_version, c );
}

std::string result_schema()
{
    return config::document_schema< RunDocument >( "lunorbit OD result", result_schema_version );
}

std::string write_error( const RunErrorDocument& document )
{
    return config::emit_json( config::write_document( document, error_schema_version ) );
}

std::expected< RunErrorDocument, Error > read_error( std::string_view json, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file }, .component = "estimation.error" };
    const auto tree = config::parse_result( json, file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< RunErrorDocument >( *tree, error_schema_version, c );
}

std::string error_schema()
{
    return config::document_schema< RunErrorDocument >( "lunorbit OD error", error_schema_version );
}

} // namespace lunorbit::estimation

// The result documents' writer, declared `extern template` in the header.
template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::estimation::RunDocument&, int, const lunorbit::config::TextsRead* );
template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::estimation::RunErrorDocument&, int, const lunorbit::config::TextsRead* );
