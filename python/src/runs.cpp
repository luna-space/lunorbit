// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings of OD runs (spec 0018) and plans (spec 0021), lunorbit.od's and lunorbit.plan's native areas (spec
// 0042 section 4.5, part 3): the run description's classes from the field tables (as the model's) with the document's
// methods (load, read, write, save, schema), run (a run file run, its products written) with the result document as a
// dictionary and the OdResult and Prediction behind it, the documents read as dictionaries and their schemas; the
// plan's run, document and schemas.
#include <filesystem>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/bind_vector.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/estimation/host/plan_config.hpp"
#include "lunorbit/estimation/host/plan_run.hpp"
#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/estimation/host/run_config.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/yaml.hpp"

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

namespace est = lunorbit::estimation;
using namespace nb::literals;

// A run's result: the document, and the model, the OD result and the prediction behind it, at fixed addresses.
struct PyRunResult
{
    std::shared_ptr< est::RunResult > r;
};

// The run's OD result with its model, both held through the run's result.
PyOdResult od_of( const PyRunResult& x )
{
    return PyOdResult{ .model = std::shared_ptr< const lunorbit::dynamics::Model >{ x.r, x.r->model.get() },
                       .result = std::shared_ptr< const est::OdResult >{ x.r, x.r->od.get() } };
}

} // namespace

void bind_runs( nb::module_& od, nb::module_& plan )
{
    bind_described< est::StateDescription >( od, "State" );
    bind_described< est::ArcDescription >( od, "RunArc" ); // "Arc" is the propagation result
    bind_described< est::SegmentsDescription >( od, "Segments" );
    bind_described< est::FixesDescription >( od, "Fixes" );
    bind_described< est::RtnDescription >( od, "Rtn" );
    bind_described< est::AntennaDescription >( od, "Antenna" );
    bind_described< est::Dop853Description >( od, "Dop853" );
    bind_described< est::StormerCowellDescription >( od, "StormerCowell" );
    bind_described< est::SettingsDescription >( od, "Settings" );
    bind_described< est::NamedValue >( od, "NamedValue" );
    bind_described< est::NamedSigma >( od, "NamedSigma" );
    bind_described< est::ConsiderDescription >( od, "Consider" );
    bind_described< est::PredictionDescription >( od, "PredictionDescription" );
    bind_described< est::OemDescription >( od, "OemProduct" );
    bind_described< est::PreviousDescription >( od, "Previous" );
    bind_described< est::RtnVelocityDescription >( od, "RtnVelocity" );
    bind_described< est::ThrustVectorDescription >( od, "ThrustVector" ); // spec 0027
    bind_described< est::ProfileStepDescription >( od, "ProfileStep" );
    bind_described< est::DeltaVDescription >( od, "DeltaVPrior" );
    bind_described< est::ManoeuvreDescription >( od, "ManoeuvreDescription" ); // "Manoeuvre" is the estimator's
    bind_described< est::ProductsDescription >( od, "Products" );
    bind_described< est::RunDescription >( od, "RunDescription" )
        .def_static(
            "load",
            []( const std::filesystem::path& path )
            {
                const nb::gil_scoped_release release;
                return unwrap( est::read_run( unwrap( cfg::read_file( path ) ), path.string() ) );
            },
            "path"_a,
            "A run file read (spec 0018); its relative paths stay as written, against the file's directory when it "
            "is run. Errors name the field and its line." )
        .def_static(
            "read", []( std::string_view text, const std::string& file )
            { return unwrap( est::read_run( text, file ) ); }, "text"_a, nb::kw_only(), "file"_a = "",
            "A run description from YAML text (spec 0018); `file` names the text in errors." )
        .def(
            "write", []( const est::RunDescription& d ) { return est::write_run( d ); },
            "Its document: block-style YAML that read reads back to the same description." )
        .def(
            "save", []( const est::RunDescription& d, const std::filesystem::path& path )
            { save_document( est::write_run( d ), path, "python.od" ); }, "path"_a,
            "Its document written to a file (see write)." )
        .def_static( "schema", &est::run_schema, "The JSON Schema of run files." );
    od.def( "result_schema", &est::result_schema, "The JSON Schema of a run's result documents." );
    od.def(
        "read_result",
        []( const std::filesystem::path& path )
        {
            const auto text = unwrap( cfg::read_file( path ) );
            const auto document = unwrap( est::read_result( text, path.string() ) );
            return to_python( cfg::write_document( document, est::result_schema_version ) );
        },
        "path"_a, "A run's result document (JSON) as a dictionary, validated." );
    nb::class_< PyRunResult >( od, "RunResult", "What run() leaves: the document and what is behind it." )
        .def_prop_ro(
            "document", []( const PyRunResult& x )
            { return to_python( cfg::write_document( x.r->document, est::result_schema_version ) ); },
            "The result document as a dictionary (schema/result.schema.json)." )
        .def_prop_ro(
            "directory", []( const PyRunResult& x ) { return x.r->document.products.result.parent_path(); },
            "The products' directory." )
        .def_prop_ro(
            "od", []( const PyRunResult& x ) { return od_of( x ); }, "The OdResult of the run." )
        .def_prop_ro(
            "prediction",
            []( const PyRunResult& x ) -> std::optional< PyPrediction >
            {
                if ( !x.r->prediction )
                {
                    return std::nullopt;
                }
                return PyPrediction{ .od = od_of( x ),
                                     .prediction = std::shared_ptr< const est::Prediction >{ x.r, &*x.r->prediction } };
            },
            "The Prediction of the run, or None." );
    od.def(
        "run", []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory )
        { return PyRunResult{ std::make_shared< est::RunResult >( unwrap( est::run_file( path, directory ) ) ) }; },
        "path"_a, nb::kw_only(), "directory"_a = nb::none(), nb::call_guard< nb::gil_scoped_release >(),
        "Runs a run file (spec 0018): the OD, the prediction and the products, into the file's products directory "
        "or `directory`; errors name the field and its line. The run file names a model file, as lunorbit-od reads it "
        "(spec 0018)." );
    od.def(
        "_run_reporting",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory ) -> nb::object
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return est::run_file_reporting( path, directory );
            }();
            if ( result )
            {
                return nb::cast( PyRunResult{ std::make_shared< est::RunResult >( std::move( *result ) ) } );
            }
            const est::RunFailure& failure = result.error();
            nb::dict d;
            d["stage"] = std::string{ est::to_string( failure.stage ) };
            d["text"] = std::format( "{}", failure.error );
            d["document"] = failure.document.empty() ? nb::object{ nb::none() } : nb::cast( failure.document );
            return d;
        },
        "path"_a, "directory"_a = nb::none(),
        "run for the command line (spec 0018, increment 4): the RunResult, or for a failed run a dictionary "
        "with its stage, the error as text and the error document's path (None if it could not be written)." );
    od.def( "error_schema", &est::error_schema, "The JSON Schema of a failed run's error documents." );
    plan.def( "schema", &est::plan_schema, "The JSON Schema of plan files (spec 0021)." );
    plan.def( "result_schema", &est::plan_result_schema, "The JSON Schema of plan documents (spec 0021)." );
    plan.def(
        "_run_reporting",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory ) -> nb::object
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return est::plan_file_reporting( path, directory );
            }();
            nb::dict d;
            if ( result )
            {
                d["document"] = to_python( cfg::write_document( result->document, est::plan_result_schema_version ) );
                d["directory"] = result->directory;
                return d;
            }
            const est::PlanFailure& failure = result.error();
            d["stage"] = std::string{ est::to_string( failure.stage ) };
            d["text"] = std::format( "{}", failure.error );
            d["error_document"] = failure.document.empty() ? nb::object{ nb::none() } : nb::cast( failure.document );
            return d;
        },
        "path"_a, "directory"_a = nb::none(),
        "run for the command line (spec 0021): {'document', 'directory'}, or for a failed plan {'stage', "
        "'text', 'error_document'} (the error document's path, None if it could not be written)." );
    plan.def(
        "run",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory )
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return est::plan_file_reporting( path, directory );
            }();
            if ( !result )
            {
                raise( result.error().error );
            }
            return to_python( cfg::write_document( result->document, est::plan_result_schema_version ) );
        },
        "path"_a, nb::kw_only(), "directory"_a = nb::none(),
        "Runs a plan file (spec 0021): the burns of its strategy solved for its targets, their uncertainty, the orbit "
        "with them as an OEM; the plan document as a dictionary. Products go to the file's products directory or "
        "`directory`; a failure raises lunorbit.Error and leaves error.json there." );
    plan.def(
        "read_result",
        []( const std::filesystem::path& path )
        {
            const auto text = unwrap( cfg::read_file( path ) );
            const auto document = unwrap( est::read_plan_result( text, path.string() ) );
            return to_python( cfg::write_document( document, est::plan_result_schema_version ) );
        },
        "path"_a, "A plan document (JSON) as a dictionary, validated." );
    od.def(
        "read_error",
        []( const std::filesystem::path& path )
        {
            const auto text = unwrap( cfg::read_file( path ) );
            const auto document = unwrap( est::read_error( text, path.string() ) );
            return to_python( cfg::write_document( document, est::error_schema_version ) );
        },
        "path"_a, "A failed run's error document (JSON) as a dictionary, validated." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_runs( nb::module_& od, nb::module_& plan )
{
    lunorbit_unity_id::bind_runs( od, plan );
}

} // namespace lunorbit_python
