// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/products/host/passes_config.hpp.
#include "lunorbit/products/host/passes_config.hpp"

namespace lunorbit::products
{

std::expected< PassesDescription, Error > read_passes( std::string_view yaml, config::ReadContext& context )
{
    context.component = "products.passes";
    const auto tree = config::parse_yaml( yaml, context.file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< PassesDescription >( *tree, passes_schema_version, context );
}

std::expected< PassesDescription, Error > read_passes( std::string_view yaml, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file } };
    return read_passes( yaml, c );
}

std::string write_passes( const PassesDescription& description )
{
    return config::emit_yaml( config::write_document( description, passes_schema_version ) );
}

std::string passes_schema()
{
    return config::document_schema< PassesDescription >( "lunorbit ground station passes", passes_schema_version );
}

std::string write_passes_result( const PassesDocument& document )
{
    return config::emit_json( config::write_document( document, passes_result_schema_version ) );
}

std::expected< PassesDocument, Error > read_passes_result( std::string_view json, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file }, .component = "products.passes_result" };
    const auto tree = config::parse_result( json, file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< PassesDocument >( *tree, passes_result_schema_version, c );
}

std::string passes_result_schema()
{
    return config::document_schema< PassesDocument >(
        "lunorbit ground station passes result", passes_result_schema_version );
}

} // namespace lunorbit::products

// The result documents' writer, declared `extern template` in the header.
template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::products::PassesDocument&, int, const lunorbit::config::TextsRead* );
