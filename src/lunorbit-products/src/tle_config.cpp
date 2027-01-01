// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/products/host/tle_config.hpp.
#include "lunorbit/products/host/tle_config.hpp"

namespace lunorbit::products
{

std::expected< TleDescription, Error > read_tle_description( std::string_view yaml, config::ReadContext& context )
{
    context.component = "products.tle";
    const auto tree = config::parse_yaml( yaml, context.file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< TleDescription >( *tree, tle_schema_version, context );
}

std::expected< TleDescription, Error > read_tle_description( std::string_view yaml, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file } };
    return read_tle_description( yaml, c );
}

std::string write_tle_description( const TleDescription& description )
{
    return config::emit_yaml( config::write_document( description, tle_schema_version ) );
}

std::string tle_schema()
{
    return config::document_schema< TleDescription >( "lunorbit TLE and OMM fit", tle_schema_version );
}

std::string write_tle_result( const TleDocument& document )
{
    return config::emit_json( config::write_document( document, tle_result_schema_version ) );
}

std::expected< TleDocument, Error > read_tle_result( std::string_view json, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file }, .component = "products.tle_result" };
    const auto tree = config::parse_result( json, file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< TleDocument >( *tree, tle_result_schema_version, c );
}

std::string tle_result_schema()
{
    return config::document_schema< TleDocument >( "lunorbit TLE and OMM fit result", tle_result_schema_version );
}

} // namespace lunorbit::products

// The result documents' writer, declared `extern template` in the header.
template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::products::TleDocument&, int, const lunorbit::config::TextsRead* );
