// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/products/host/ephemeris_config.hpp.
#include "lunorbit/products/host/ephemeris_config.hpp"

namespace lunorbit::products
{

std::expected< EphemerisDescription, Error > read_ephemeris( std::string_view yaml, config::ReadContext& context )
{
    context.component = "products.ephemeris";
    const auto tree = config::parse_yaml( yaml, context.file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< EphemerisDescription >( *tree, ephemeris_schema_version, context );
}

std::expected< EphemerisDescription, Error > read_ephemeris( std::string_view yaml, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file } };
    return read_ephemeris( yaml, c );
}

std::string write_ephemeris( const EphemerisDescription& description )
{
    return config::emit_yaml( config::write_document( description, ephemeris_schema_version ) );
}

std::string ephemeris_schema()
{
    return config::document_schema< EphemerisDescription >( "lunorbit ephemeris conversion", ephemeris_schema_version );
}

std::string write_ephemeris_result( const EphemerisDocument& document )
{
    return config::emit_json( config::write_document( document, ephemeris_result_schema_version ) );
}

std::expected< EphemerisDocument, Error > read_ephemeris_result( std::string_view json, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file }, .component = "products.ephemeris_result" };
    const auto tree = config::parse_result( json, file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< EphemerisDocument >( *tree, ephemeris_result_schema_version, c );
}

std::string ephemeris_result_schema()
{
    return config::document_schema< EphemerisDocument >(
        "lunorbit ephemeris conversion result", ephemeris_result_schema_version );
}

} // namespace lunorbit::products

// The result documents' writer, declared `extern template` in the header.
template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::products::EphemerisDocument&, int, const lunorbit::config::TextsRead* );
