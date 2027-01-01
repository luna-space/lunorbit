// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/products/host/events_config.hpp.
#include "lunorbit/products/host/events_config.hpp"

namespace lunorbit::products
{

std::expected< EventsDescription, Error > read_events( std::string_view yaml, config::ReadContext& context )
{
    context.component = "products.events";
    const auto tree = config::parse_yaml( yaml, context.file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< EventsDescription >( *tree, events_schema_version, context );
}

std::expected< EventsDescription, Error > read_events( std::string_view yaml, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file } };
    return read_events( yaml, c );
}

std::string write_events( const EventsDescription& description )
{
    return config::emit_yaml( config::write_document( description, events_schema_version ) );
}

std::string events_schema()
{
    return config::document_schema< EventsDescription >( "lunorbit orbit events", events_schema_version );
}

std::string write_events_result( const EventsDocument& document )
{
    return config::emit_json( config::write_document( document, events_result_schema_version ) );
}

std::expected< EventsDocument, Error > read_events_result( std::string_view json, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file }, .component = "products.events_result" };
    const auto tree = config::parse_result( json, file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< EventsDocument >( *tree, events_result_schema_version, c );
}

std::string events_result_schema()
{
    return config::document_schema< EventsDocument >( "lunorbit orbit events result", events_result_schema_version );
}

} // namespace lunorbit::products

// The result documents' writer, declared `extern template` in the header.
template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::products::EventsDocument&, int, const lunorbit::config::TextsRead* );
