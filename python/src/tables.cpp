// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// The field tables as data in Python (spec 0032 section 8.2, increment 5.1): each document kind's table document,
// for lunorbit.config (python/lunorbit/config.py): the type stubs, the reference pages and the forms are made from
// them.
#include "lunorbit/host/config/tables.hpp"

#include <array>
#include <format>
#include <string>
#include <string_view>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/trajectory_config.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/estimation/host/plan_config.hpp"
#include "lunorbit/estimation/host/run_config.hpp"
#include "lunorbit/host/config/node.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/config/yaml_style.hpp"
#include "lunorbit/problem/host/problem_config.hpp"
#include "lunorbit/problem/host/scenario.hpp"
#include "lunorbit/products/host/ephemeris_config.hpp"
#include "lunorbit/products/host/events_config.hpp"
#include "lunorbit/products/host/passes_config.hpp"
#include "lunorbit/products/host/tle_config.hpp"

#include "common.hpp"
#include "described.hpp"

namespace lunorbit_python
{

namespace
{

namespace cfg = lunorbit::config;
using namespace nb::literals;

// The document kinds whose tables are published, in the reference's order: the scenario's documents, then the
// runs' and the products' descriptions.
constexpr std::array kinds{ std::string_view{ "universe" }, std::string_view{ "trajectory" },
                            std::string_view{ "problem" },  std::string_view{ "scenario" },
                            std::string_view{ "model" },    std::string_view{ "run" },
                            std::string_view{ "plan" },     std::string_view{ "passes" },
                            std::string_view{ "events" },   std::string_view{ "tle" },
                            std::string_view{ "ephemeris" } };

cfg::Node kind_tables( std::string_view kind )
{
    if ( kind == "universe" )
    {
        return cfg::tables< lunorbit::dynamics::UniverseDescription >();
    }
    if ( kind == "trajectory" )
    {
        return cfg::tables< lunorbit::dynamics::TrajectoryDescription >();
    }
    if ( kind == "problem" )
    {
        return cfg::tables< lunorbit::problem::ProblemDescription >();
    }
    if ( kind == "scenario" )
    {
        return lunorbit::problem::scenario_tables();
    }
    if ( kind == "model" )
    {
        return cfg::tables< lunorbit::dynamics::ModelDescription >();
    }
    if ( kind == "run" )
    {
        return cfg::tables< lunorbit::estimation::RunDescription >();
    }
    if ( kind == "plan" )
    {
        return cfg::tables< lunorbit::estimation::PlanDescription >();
    }
    if ( kind == "passes" )
    {
        return cfg::tables< lunorbit::products::PassesDescription >();
    }
    if ( kind == "events" )
    {
        return cfg::tables< lunorbit::products::EventsDescription >();
    }
    if ( kind == "tle" )
    {
        return cfg::tables< lunorbit::products::TleDescription >();
    }
    if ( kind == "ephemeris" )
    {
        return cfg::tables< lunorbit::products::EphemerisDescription >();
    }
    std::string names;
    for ( const std::string_view k : kinds )
    {
        names += std::string{ names.empty() ? "" : ", " } + std::string{ k };
    }
    const std::string message =
        std::format( "no document kind '{}' (kinds: {}){}", kind, names, cfg::did_you_mean( kind, kinds ) );
    throw nb::value_error( message.c_str() );
}

// A parsed tree for Python's reader (spec 0032 section 8.4): ("map", line, column, [(key, line, column, node)]),
// ("seq", line, column, [node]), ("scalar", line, column, text, quoted) or ("null", line, column).
nb::object located( const cfg::Node& n ) // NOLINT(misc-no-recursion): as deep as the parser allows
{
    const auto at = [&]( const char* kind ) { return nb::make_tuple( kind, n.position.line, n.position.column ); };
    switch ( n.kind )
    {
    case cfg::NodeKind::Map:
    {
        nb::list entries;
        for ( const cfg::Entry& e : n.entries )
        {
            entries.append( nb::make_tuple( e.key, e.position.line, e.position.column, located( e.value ) ) );
        }
        return at( "map" ) + nb::make_tuple( entries );
    }
    case cfg::NodeKind::Seq:
    {
        nb::list items;
        for ( const cfg::Node& item : n.items )
        {
            items.append( located( item ) );
        }
        return at( "seq" ) + nb::make_tuple( items );
    }
    case cfg::NodeKind::Scalar:
        return at( "scalar" ) + nb::make_tuple( n.scalar, n.quoted );
    case cfg::NodeKind::Null:
        break;
    }
    return at( "null" );
}

// A unit's dimension and the units usually written for it (units::usual), from a unit's text.
nb::dict unit_entries( std::string_view text )
{
    const auto parsed = cfg::parse_unit( text );
    if ( !parsed )
    {
        throw nb::value_error( parsed.error().c_str() );
    }
    nb::dict out;
    out["unit"] = nb::str( text.data(), text.size() );
    for ( const cfg::Unit& u : cfg::units::known )
    {
        if ( u.dimension == parsed->dimension && u.name != cfg::units::ratio.name )
        {
            out["dimension"] = nb::str( u.name.data(), u.name.size() );
            nb::list usual;
            for ( const std::string_view s : cfg::units::usual( u ) )
            {
                usual.append( nb::str( s.data(), s.size() ) );
            }
            out["units"] = usual;
            return out;
        }
    }
    out["dimension"] = "";
    nb::list alone;
    alone.append( out["unit"] );
    out["units"] = alone;
    return out;
}

} // namespace

void bind_tables( nb::module_& m )
{
    m.def(
        "_parse",
        []( std::string_view text, std::string_view file )
        {
            const auto tree = cfg::parse_yaml( text, file );
            if ( !tree )
            {
                const lunorbit::Error& e = tree.error();
                return nb::object( nb::make_tuple( "error", e.source, e.component, e.message ) );
            }
            return located( *tree );
        },
        "text"_a, "file"_a = "",
        "A YAML document as a tree with each node's line and column (lunorbit.config's reader); text that does not "
        "parse: "
        "('error', source, component, message)." );
    m.def(
        "_flow_style",
        []( std::string_view text, std::string_view file )
        {
            const auto at = cfg::flow_style( text, file );
            if ( !at )
            {
                raise( at.error() );
            }
            nb::list out;
            for ( const cfg::Position& p : *at )
            {
                out.append( nb::make_tuple( p.line, p.column ) );
            }
            return out;
        },
        "text"_a, "file"_a = "", "The line and column of each flow-style mapping and sequence." );
    m.def(
        "_nearest",
        []( std::string_view word, const std::vector< std::string >& candidates ) -> nb::object
        {
            const auto n = cfg::nearest( word, candidates );
            return n ? nb::object( nb::str( n->c_str() ) ) : nb::none();
        },
        "word"_a, "candidates"_a, "The candidate nearest the word, as lunorbit's \"did you mean\" finds it, or None." );
    m.def( "_unit", &unit_entries, "unit"_a, "A unit's dimension and the units usually written for it." );
    m.def(
        "_quantity",
        []( std::string_view text, std::string_view unit )
        {
            // A ratio ("1") is a number alone or a number and '%', as the C++ fields read it.
            const auto v =
                unit == "1" ? cfg::parse_quantity( text, cfg::units::ratio ) : cfg::parse_quantity_in( text, unit );
            if ( !v )
            {
                throw nb::value_error( v.error().c_str() );
            }
            return *v;
        },
        "text"_a, "unit"_a, "A quantity's text in the unit given; unit '1' a ratio (a number, or a number and '%')." );
    m.def(
        "_tables", []( const std::string& kind ) { return to_python( kind_tables( kind ) ); }, "kind"_a,
        "A document kind's table document (spec 0032 section 8.1): its root type and every type it reaches." );
    m.def(
        "_kinds",
        []()
        {
            nb::list out;
            for ( const std::string_view k : kinds )
            {
                out.append( nb::str( k.data(), k.size() ) );
            }
            return out;
        },
        "The document kinds whose tables are published." );
}

} // namespace lunorbit_python
