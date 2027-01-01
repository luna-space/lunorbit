// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Orbit events from files (spec 0024): run_events and the command line's entry, the events document read back, the
// schemas. The description is a file, as for the passes; its classes are not bound.
#include <filesystem>
#include <format>
#include <optional>
#include <string>

#include <nanobind/nanobind.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>

#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/products/host/events_config.hpp"
#include "lunorbit/products/host/events_run.hpp"

#include "common.hpp"
#include "described.hpp"

namespace lunorbit_python
{
// The file's own names in a namespace of their own: in a unity build (LUNORBIT_UNITY_BUILD) lunorbit_unity_id is a name
// of this file's, so that the bindings' helpers do not meet; the module's entry points forward to them below.
namespace lunorbit_unity_id
{
namespace
{

namespace
{

namespace pr = lunorbit::products;
using namespace nb::literals;

} // namespace

void bind_events( nb::module_& m )
{
    m.def( "events_schema", &pr::events_schema, "The JSON Schema of events files (spec 0024)." );
    m.def( "events_result_schema", &pr::events_result_schema, "The JSON Schema of events documents (spec 0024)." );
    m.def(
        "_run_events_reporting",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory ) -> nb::object
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return pr::events_file_reporting( path, directory );
            }();
            nb::dict d;
            if ( result )
            {
                d["document"] = to_python( cfg::write_document( result->document, pr::events_result_schema_version ) );
                d["directory"] = result->directory;
                return d;
            }
            const pr::EventsFailure& failure = result.error();
            d["stage"] = std::string{ pr::to_string( failure.stage ) };
            d["text"] = std::format( "{}", failure.error );
            d["error_document"] = failure.document.empty() ? nb::object{ nb::none() } : nb::cast( failure.document );
            return d;
        },
        "path"_a, "directory"_a = nb::none(),
        "run_events for the command line (spec 0024): {'document', 'directory'}, or for a failed run {'stage', "
        "'text', 'error_document'} (the error document's path, None if it could not be written)." );
    m.def(
        "run_events",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory )
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return pr::events_file_reporting( path, directory );
            }();
            if ( !result )
            {
                raise( result.error().error );
            }
            return to_python( cfg::write_document( result->document, pr::events_result_schema_version ) );
        },
        "path"_a, nb::kw_only(), "directory"_a = nb::none(),
        "Runs an events file (spec 0024): the eclipses, the node crossings with the beta angle and the orbits of an "
        "orbit (an ephemeris, or a run's prediction continued for up to seven days and written as an OEM), and the "
        "ground track's table if asked; the events document as a dictionary. Products go to the file's products "
        "directory or `directory`; a failure raises lunorbit.Error and leaves error.json there." );
    m.def(
        "read_events_result",
        []( const std::filesystem::path& path )
        {
            const auto text = unwrap( cfg::read_file( path ) );
            const auto document = unwrap( pr::read_events_result( text, path.string() ) );
            return to_python( cfg::write_document( document, pr::events_result_schema_version ) );
        },
        "path"_a, "An events document (JSON) as a dictionary, validated." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_events( nb::module_& m )
{
    lunorbit_unity_id::bind_events( m );
}

} // namespace lunorbit_python
