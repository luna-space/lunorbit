// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// TLEs (spec 0023; spec 0042 section 4.5, part 4), lunorbit.products' natives: the Tle class (read from its lines and
// written back, SGP4's states from it along TEME or in a universe's ITRF or GCRF), SGP4's elements fitted to an orbit
// ephemeris message in a universe (TleFit), and the TLE files: run_tle and the command line's entry, the document
// read back, the schemas.
#include "lunorbit/products/host/tle.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/dynamics/sgp4.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/products/host/tle_config.hpp"
#include "lunorbit/products/host/tle_fit.hpp"
#include "lunorbit/products/host/tle_run.hpp"
#include "lunorbit/products/host/universe.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

#include "common.hpp"
#include "described.hpp"
#include "product_orbit.hpp"
#include "universe.hpp"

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
namespace tf = lunorbit::time_frames;
using namespace nb::literals;

using TdbEpochs = EpochList< tf::TimeScale::TDB >;
using Rows6 = Eigen::Matrix< double, Eigen::Dynamic, 6, Eigen::RowMajor >;

[[noreturn]] void fail( std::string path, std::string message )
{
    raise( lunorbit::Error{ .component = "products.tle", .message = std::move( message ), .path = std::move( path ) } );
}

// A fit with its TLE.
struct PyTleFit
{
    pr::TleFit fit;
    pr::Tle tle;
};

// The TLE's text split into its lines, blank ones left out: two lines, or a title and two.
pr::Tle read_tle( std::string_view text )
{
    std::vector< std::string_view > lines;
    while ( !text.empty() )
    {
        const std::size_t end = text.find( '\n' );
        std::string_view line = text.substr( 0, end );
        text.remove_prefix( end == std::string_view::npos ? text.size() : end + 1 );
        while ( !line.empty() && ( line.back() == '\r' || line.back() == ' ' ) )
        {
            line.remove_suffix( 1 );
        }
        if ( !line.empty() )
        {
            lines.push_back( line );
        }
    }
    if ( lines.size() != 2 && lines.size() != 3 )
    {
        fail( "text", std::format( "{} lines: a TLE is two lines, or a title line and two", lines.size() ) );
    }
    return lines.size() == 2 ? unwrap( pr::parse_tle( lines[0], lines[1] ) )
                             : unwrap( pr::parse_tle( lines[1], lines[2], lines[0] ) );
}

// The two lines, checked: a field that does not fit its columns makes a line longer than the format's.
std::pair< std::string, std::string > lines_of( const pr::Tle& t )
{
    auto lines = pr::format_tle_lines( t );
    // What the lines read back as: a number too large for its columns moves the ones after it.
    if ( lines.first.size() != 69 || lines.second.size() != 69 || !pr::parse_tle( lines.first, lines.second ) )
    {
        fail( "tle", "a field does not fit the TLE's columns" );
    }
    return lines;
}

pr::TleFrame frame_named( std::string_view frame, bool universe )
{
    if ( frame != "TEME" && frame != "ITRF" && frame != "GCRF" )
    {
        fail( "frame", std::format( "frame '{}': 'TEME', 'ITRF' or 'GCRF'", frame ) );
    }
    if ( frame != "TEME" && !universe )
    {
        fail( "frame", std::format( "frame '{}' needs `universe`, for its Earth orientation", frame ) );
    }
    if ( frame == "TEME" )
    {
        return pr::TleFrame::Teme;
    }
    return frame == "ITRF" ? pr::TleFrame::Itrf : pr::TleFrame::Gcrf;
}

// SGP4's states at epochs, in the frame asked through the universe's model where one is given.
std::vector< lunorbit::Vec6d > states_of(
    const pr::Tle& t, std::span< const Tdb > epochs, std::string_view frame,
    const std::optional< UniverseArg >& universe )
{
    const pr::TleFrame f = frame_named( frame, universe.has_value() );
    if ( f == pr::TleFrame::Teme )
    {
        return unwrap( pr::tle_states( t, epochs ) );
    }
    const UniverseArg& u = *universe; // NOLINT(bugprone-unchecked-optional-access): frame_named checks it
    if ( ( *u ).dynamics.empty() )
    {
        fail( "dynamics", "the universe has no dynamics to read its Earth orientation through" );
    }
    const nb::gil_scoped_release release;
    const auto model = unwrap( lunorbit::dynamics::axes_model( *u, ( *u ).dynamics.front().name, u.kept ) );
    return unwrap( pr::tle_states( t, epochs, f, model.get() ) );
}

void bind_tle_class( nb::module_& m )
{
    const char* state_doc =
        "SGP4's state at an epoch, [x, y, z, vx, vy, vz] in km and km/s about the Earth (spec 0023): along TEME, "
        "SGP4's own axes, or with `universe` (its Earth orientation) in 'ITRF' (the velocity relative to it) or "
        "'GCRF'. A list or a grid of epochs gives a row an epoch. Near-Earth orbits alone (a period under 225 "
        "minutes).";
    nb::class_< pr::Tle >(
        m, "Tle",
        "A two-line element set (spec 0023): SGP4's mean elements at an epoch with the object's identifiers, the "
        "fields in the units its lines write them in (degrees, revolutions a day, B* in 1/Earth radii). `read` "
        "gives one from its lines, `write` the lines; `state` is SGP4's orbit from it." )
        .def( nb::init<>() )
        .def_rw( "name", &pr::Tle::name, "The title line; '': none." )
        .def_rw( "catalog", &pr::Tle::catalog, "The catalogue number, 0 to 339 999 (Alpha-5 above 99 999)." )
        .def_prop_rw(
            "classification", []( const pr::Tle& t ) { return std::string( 1, t.classification ); },
            []( pr::Tle& t, const std::string& c )
            {
                if ( c.size() != 1 )
                {
                    throw nb::value_error( "classification: one character" );
                }
                t.classification = c.front();
            },
            "One character: U, C or S." )
        .def_rw(
            "international_designator", &pr::Tle::international_designator,
            "YYNNNPPP as the line has it, up to 8 characters; '': blanks." )
        .def_rw( "epoch_year", &pr::Tle::epoch_year, "The epoch's year, four digits." )
        .def_rw(
            "epoch_day", &pr::Tle::epoch_day,
            "The epoch's day of the year and its fraction, 1.0 at 0 h UTC of 1 January." )
        .def_rw( "mean_motion_dot", &pr::Tle::mean_motion_dot, "n_dot / 2 [rev/day^2]; SGP4 does not read it." )
        .def_rw( "mean_motion_ddot", &pr::Tle::mean_motion_ddot, "n_ddot / 6 [rev/day^3]; SGP4 does not read it." )
        .def_rw( "bstar", &pr::Tle::bstar, "The drag term B* [1/Earth radii]." )
        .def_rw( "ephemeris_type", &pr::Tle::ephemeris_type )
        .def_rw( "element_set", &pr::Tle::element_set, "The element set's number, 0 to 9999." )
        .def_rw( "inclination", &pr::Tle::inclination, "[deg]" )
        .def_rw( "node", &pr::Tle::node, "The right ascension of the ascending node [deg]." )
        .def_rw( "eccentricity", &pr::Tle::eccentricity )
        .def_rw( "argument_of_perigee", &pr::Tle::argument_of_perigee, "[deg]" )
        .def_rw( "mean_anomaly", &pr::Tle::mean_anomaly, "[deg]" )
        .def_rw( "mean_motion", &pr::Tle::mean_motion, "Kozai's mean motion [rev/day]." )
        .def_rw( "revolution", &pr::Tle::revolution, "The revolution number at the epoch, 0 to 99 999." )
        .def_static(
            "read", &read_tle, "text"_a,
            "A TLE from its text: two lines, or a title line (the name) and two; an error names the field at "
            "fault." )
        .def(
            "write",
            []( const pr::Tle& t )
            {
                const auto [line1, line2] = lines_of( t );
                return t.name.empty() ? std::format( "{}\n{}\n", line1, line2 )
                                      : std::format( "{}\n{}\n{}\n", t.name, line1, line2 );
            },
            "Its text: the name's line where it has one, then the two lines with their checksums, the fields as "
            "the format's columns round them; `Tle.read` reads it back." )
        .def_prop_ro( "lines", &lines_of, "The two lines, without the title." )
        .def_prop_ro(
            "epoch", []( const pr::Tle& t )
            { return in_scale( python_epoch( unwrap( pr::tle_epoch( t.epoch_year, t.epoch_day ) ) ), Scale::UTC ); },
            "The epoch of the elements, an Epoch in UTC." )
        .def(
            "state",
            []( const pr::Tle& t, const Tdb& epoch, std::string_view frame,
                const std::optional< UniverseArg >& universe )
            { return states_of( t, { &epoch, 1 }, frame, universe ).front(); },
            "epoch"_a, nb::kw_only(), "frame"_a = "TEME", "universe"_a = nb::none(), state_doc )
        .def(
            "state",
            []( const pr::Tle& t, const TdbEpochs& epochs, std::string_view frame,
                const std::optional< UniverseArg >& universe )
            {
                const auto states = states_of( t, epochs.epochs, frame, universe );
                Rows6 out( static_cast< Eigen::Index >( states.size() ), 6 );
                for ( std::size_t i = 0; i < states.size(); ++i )
                {
                    out.row( static_cast< Eigen::Index >( i ) ) = states[i].transpose();
                }
                return out;
            },
            "epoch"_a, nb::kw_only(), "frame"_a = "TEME", "universe"_a = nb::none() )
        .def(
            "__eq__", []( const pr::Tle& a, const pr::Tle& b )
            { return a.name == b.name && pr::format_tle_lines( a ) == pr::format_tle_lines( b ); }, "other"_a,
            "The same name and the same two lines." )
        .def(
            "__repr__",
            []( const pr::Tle& t )
            {
                const auto epoch = pr::tle_epoch_text( t.epoch_year, t.epoch_day );
                return std::format(
                    "Tle({}{}, epoch {} UTC, {:.4f} deg, {:.8f} rev/day)", t.name.empty() ? "" : t.name + ", ",
                    t.catalog, epoch ? *epoch : std::string{ "?" }, t.inclination, t.mean_motion );
            } );

    nb::class_< PyTleFit >(
        m, "TleFit",
        "SGP4's elements fitted to an orbit (spec 0023 (3)): the TLE, the span fitted, and the TLE's position errors "
        "against the orbit over it." )
        .def_prop_ro(
            "tle", []( const PyTleFit& f ) { return f.tle; },
            "The TLE, its elements as fitted; its lines round them to the format's columns." )
        .def_prop_ro(
            "epoch", []( const PyTleFit& f ) { return f.fit.epoch; }, "The TLE's epoch." )
        .def_prop_ro(
            "start", []( const PyTleFit& f ) { return f.fit.start; }, "The span's start." )
        .def_prop_ro(
            "end", []( const PyTleFit& f ) { return f.fit.end; }, "The span's end." )
        .def_prop_ro(
            "samples", []( const PyTleFit& f ) { return f.fit.samples; }, "The orbit's positions fitted." )
        .def_prop_ro(
            "cut", []( const PyTleFit& f ) { return f.fit.cut; },
            "Whether the span stops at a break of the orbit's segments (a burn), which SGP4 cannot follow." )
        .def_prop_ro( "converged", []( const PyTleFit& f ) { return f.fit.converged; } )
        .def_prop_ro( "iterations", []( const PyTleFit& f ) { return f.fit.iterations; } )
        .def_prop_ro(
            "rms", []( const PyTleFit& f ) { return f.fit.rounded.rms; },
            "The RMS of the position errors of the TLE as its lines write it [km]." )
        .def_prop_ro(
            "rms_rtn", []( const PyTleFit& f ) { return f.fit.rounded.rms_rtn; },
            "The same along the orbit's radial, along-track and cross-track directions [km]." )
        .def_prop_ro(
            "largest", []( const PyTleFit& f ) { return f.fit.rounded.largest; },
            "The largest position error of the TLE as written [km]." )
        .def_prop_ro(
            "at_end", []( const PyTleFit& f ) { return f.fit.rounded.at_end; },
            "Its position error at the span's end [km]." )
        .def_prop_ro(
            "fitted_rms", []( const PyTleFit& f ) { return f.fit.fitted.rms; },
            "The RMS of the position errors of the elements before the lines round them [km]." )
        .def_prop_ro(
            "fitted_largest", []( const PyTleFit& f ) { return f.fit.fitted.largest; },
            "Their largest position error [km]." )
        .def(
            "__repr__",
            []( const PyTleFit& f )
            {
                return std::format(
                    "TleFit({}, {} samples, rms {:.3f} km, largest {:.3f} km)",
                    f.fit.converged ? "converged" : "not converged", f.fit.samples, f.fit.rounded.rms,
                    f.fit.rounded.largest );
            } );

    m.def(
        "_fit_tle",
        []( const lunorbit::time_frames::Oem& oem, const UniverseArg& universe, const std::optional< Tdb >& epoch,
            const std::optional< Tdb >& start, const std::optional< Tdb >& end, double step, bool estimate_bstar,
            double bstar, int max_iterations, const std::string& name, std::int32_t catalog,
            const std::string& classification, const std::string& international_designator, std::int32_t element_set,
            std::int32_t revolution )
        {
            if ( !( step > 0.0 ) || !( step < 1e9 ) )
            {
                fail( "step", std::format( "step {} s: a positive number of seconds", step ) );
            }
            if ( classification.size() != 1 )
            {
                fail( "classification", "one character" );
            }
            // The designator as a TLE writes it or in full, as a run file takes it (spec 0023).
            const auto designators = pr::detail::tle_run_impl::designators_of( international_designator );
            if ( !designators )
            {
                fail( "international_designator", designators.error().message );
            }
            const pr::TleFitSettings settings{ .step = pr::seconds_of( step ),
                                               .epoch = epoch,
                                               .start = start,
                                               .end = end,
                                               .estimate_bstar = estimate_bstar,
                                               .bstar = bstar,
                                               .max_iterations = max_iterations };
            pr::Tle base{ .name = name,
                          .catalog = catalog,
                          .classification = classification.front(),
                          .international_designator = designators->tle,
                          .element_set = element_set,
                          .revolution = revolution };
            const nb::gil_scoped_release release;
            const UniverseOrbit orbit = universe_orbit( universe, oem );
            pr::TleFit fit = unwrap( pr::universe_tle_fit( orbit.orbit, *orbit.model, settings ) );
            pr::Tle tle = unwrap( pr::fitted_tle( fit, std::move( base ) ) );
            // The identifiers checked against the format's columns here, not at the first write.
            static_cast< void >( lines_of( tle ) );
            return PyTleFit{ .fit = std::move( fit ), .tle = std::move( tle ) };
        },
        "oem"_a, "universe"_a, nb::kw_only(), "epoch"_a = nb::none(), "start"_a = nb::none(), "end"_a = nb::none(),
        "step"_a = 60.0, "estimate_bstar"_a = true, "bstar"_a = 0.0, "max_iterations"_a = 30, "name"_a = "",
        "catalog"_a = 99999, "classification"_a = "U", "international_designator"_a = "", "element_set"_a = 1,
        "revolution"_a = 0,
        "SGP4's elements fitted to an orbit ephemeris message's orbit (spec 0023 (3)): see "
        "lunorbit.products.fit_tle." );
}

} // namespace

void bind_tle( nb::module_& m )
{
    bind_tle_class( m );
    m.def( "tle_schema", &pr::tle_schema, "The JSON Schema of TLE descriptions (spec 0023)." );
    m.def( "tle_result_schema", &pr::tle_result_schema, "The JSON Schema of TLE documents (spec 0023)." );
    m.def(
        "_run_tle_reporting",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory ) -> nb::object
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return pr::tle_file_reporting( path, directory );
            }();
            nb::dict d;
            if ( result )
            {
                d["document"] = to_python( cfg::write_document( result->document, pr::tle_result_schema_version ) );
                d["directory"] = result->directory;
                return d;
            }
            const pr::TleFailure& failure = result.error();
            d["stage"] = std::string{ pr::to_string( failure.stage ) };
            d["text"] = std::format( "{}", failure.error );
            d["error_document"] = failure.document.empty() ? nb::object{ nb::none() } : nb::cast( failure.document );
            return d;
        },
        "path"_a, "directory"_a = nb::none(),
        "run_tle for the command line (spec 0023): {'document', 'directory'}, or for a failed run {'stage', 'text', "
        "'error_document'}." );
    m.def(
        "run_tle",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory )
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return pr::tle_file_reporting( path, directory );
            }();
            if ( !result )
            {
                raise( result.error().error );
            }
            return to_python( cfg::write_document( result->document, pr::tle_result_schema_version ) );
        },
        "path"_a, nb::kw_only(), "directory"_a = nb::none(),
        "Runs a TLE description (spec 0023): SGP4's elements fitted to the orbit (an ephemeris, or a run's prediction "
        "continued, two days when not said), written as a TLE and an OMM; the document (the orbit, the elements, the "
        "fit's errors, the TLE's lines) as a dictionary. A failure raises lunorbit.Error and leaves error.json in the "
        "products' directory." );
    m.def(
        "read_tle_result",
        []( const std::filesystem::path& path )
        {
            const auto text = unwrap( cfg::read_file( path ) );
            const auto document = unwrap( pr::read_tle_result( text, path.string() ) );
            return to_python( cfg::write_document( document, pr::tle_result_schema_version ) );
        },
        "path"_a, "A TLE document (JSON) as a dictionary, validated." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_tle( nb::module_& m )
{
    lunorbit_unity_id::bind_tle( m );
}

} // namespace lunorbit_python
