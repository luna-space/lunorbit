// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// An ephemeris converted and its state as an OPM, from files (spec 0025): run_ephemeris and the command line's entry,
// the document read back, the schemas. The description is a file, as for the passes; its classes are not bound.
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
#include "lunorbit/products/host/ephemeris_config.hpp"
#include "lunorbit/products/host/ephemeris_run.hpp"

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

void bind_ephemeris( nb::module_& m )
{
    m.def( "ephemeris_schema", &pr::ephemeris_schema, "The JSON Schema of ephemeris conversion files (spec 0025)." );
    m.def(
        "ephemeris_result_schema", &pr::ephemeris_result_schema,
        "The JSON Schema of ephemeris conversion documents (spec 0025)." );
    m.def(
        "_run_ephemeris_reporting",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory ) -> nb::object
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return pr::ephemeris_file_reporting( path, directory );
            }();
            nb::dict d;
            if ( result )
            {
                d["document"] =
                    to_python( cfg::write_document( result->document, pr::ephemeris_result_schema_version ) );
                d["directory"] = result->directory;
                return d;
            }
            const pr::EphemerisFailure& failure = result.error();
            d["stage"] = std::string{ pr::to_string( failure.stage ) };
            d["text"] = std::format( "{}", failure.error );
            d["error_document"] = failure.document.empty() ? nb::object{ nb::none() } : nb::cast( failure.document );
            return d;
        },
        "path"_a, "directory"_a = nb::none(),
        "run_ephemeris for the command line (spec 0025): {'document', 'directory'}, or for a failed run {'stage', "
        "'text', 'error_document'} (the error document's path, None if it could not be written)." );
    m.def(
        "run_ephemeris",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory )
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return pr::ephemeris_file_reporting( path, directory );
            }();
            if ( !result )
            {
                raise( result.error().error );
            }
            return to_python( cfg::write_document( result->document, pr::ephemeris_result_schema_version ) );
        },
        "path"_a, nb::kw_only(), "directory"_a = nb::none(),
        "Runs an ephemeris conversion file (spec 0025): an OEM written again in GCRF or the Earth-fixed frame, at "
        "another step, inside a window, with or without its covariances, and a state of it at an epoch as a CCSDS OPM "
        "with its osculating Keplerian elements; the document as a dictionary. Products go to the file's products "
        "directory or `directory`; a failure raises lunorbit.Error and leaves error.json there." );
    m.def(
        "read_ephemeris_result",
        []( const std::filesystem::path& path )
        {
            const auto text = unwrap( cfg::read_file( path ) );
            const auto document = unwrap( pr::read_ephemeris_result( text, path.string() ) );
            return to_python( cfg::write_document( document, pr::ephemeris_result_schema_version ) );
        },
        "path"_a, "An ephemeris conversion document (JSON) as a dictionary, validated." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_ephemeris( nb::module_& m )
{
    lunorbit_unity_id::bind_ephemeris( m );
}

} // namespace lunorbit_python
