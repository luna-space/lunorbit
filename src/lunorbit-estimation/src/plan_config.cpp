// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/estimation/host/plan_config.hpp.
#include "lunorbit/estimation/host/plan_config.hpp"

namespace lunorbit::estimation
{

std::expected< PlanDescription, Error > read_plan( std::string_view yaml, config::ReadContext& context )
{
    context.component = "estimation.plan";
    const auto tree = config::parse_yaml( yaml, context.file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< PlanDescription >( *tree, plan_schema_version, context );
}

std::expected< PlanDescription, Error > read_plan( std::string_view yaml, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file } };
    return read_plan( yaml, c );
}

std::string write_plan( const PlanDescription& description )
{
    return config::emit_yaml( config::write_document( description, plan_schema_version ) );
}

std::string plan_schema()
{
    return config::document_schema< PlanDescription >( "lunorbit manoeuvre plan", plan_schema_version );
}

std::string write_plan_result( const PlanDocument& document )
{
    return config::emit_json( config::write_document( document, plan_result_schema_version ) );
}

std::expected< PlanDocument, Error > read_plan_result( std::string_view json, std::string_view file )
{
    config::ReadContext c{ .file = std::string{ file }, .component = "estimation.plan_result" };
    const auto tree = config::parse_result( json, file );
    if ( !tree )
    {
        return std::unexpected{ tree.error() };
    }
    return config::read_document< PlanDocument >( *tree, plan_result_schema_version, c );
}

std::string plan_result_schema()
{
    return config::document_schema< PlanDocument >( "lunorbit manoeuvre plan result", plan_result_schema_version );
}

} // namespace lunorbit::estimation

// The result documents' writer, declared `extern template` in the header.
template lunorbit::config::Node lunorbit::config::write_document(
    const lunorbit::estimation::PlanDocument&, int, const lunorbit::config::TextsRead* );
