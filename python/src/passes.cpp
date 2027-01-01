// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Ground station passes (spec 0022; spec 0042 section 4.5, part 4), lunorbit.products' natives: a station's passes
// over an orbit ephemeris message in a universe and what it sees at epochs (the classes Pass and PassPoint), and the
// passes files: run_passes and the command line's entry, the passes document read back, the schemas. A passes file's
// description is a file, as a plan's; its classes are not bound.
#include "lunorbit/products/host/passes.hpp"

#include <cstddef>
#include <filesystem>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/products/host/passes_config.hpp"
#include "lunorbit/products/host/passes_run.hpp"
#include "lunorbit/products/host/universe.hpp"
#include "lunorbit/time_frames/duration.hpp"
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
using Rows5 = Eigen::Matrix< double, Eigen::Dynamic, 5, Eigen::RowMajor >;
using Rows6 = Eigen::Matrix< double, Eigen::Dynamic, 6, Eigen::RowMajor >;

constexpr double degrees = 180.0 / std::numbers::pi;

pr::LightTime light_time_named( std::string_view name )
{
    const auto found = pr::light_time_of( name );
    if ( !found )
    {
        raise(
            lunorbit::Error{ .component = "products.passes",
                             .message = std::format( "light_time '{}': 'none', 'receive' or 'transmit'", name ) } );
    }
    return *found;
}

std::string utc( const Tdb& t )
{
    return brief_text( in_scale( python_epoch( t ), Scale::UTC ) );
}

// A duration of seconds given as a float, to the nanosecond.
tf::Duration step_of( double seconds )
{
    if ( !( seconds > 0.0 ) || !( seconds < 1e9 ) )
    {
        raise(
            lunorbit::Error{ .component = "products.passes",
                             .message = std::format( "step {} s: a positive number of seconds", seconds ) } );
    }
    return pr::seconds_of( seconds );
}

void bind_pass_classes( nb::module_& m )
{
    nb::class_< pr::PassPoint >(
        m, "PassPoint",
        "What a station sees of the spacecraft at an instant (spec 0022 (4)): the direction in its horizon system, "
        "the range and its rate, the light time of the sight asked for." )
        .def_ro( "epoch", &pr::PassPoint::epoch, "The station's epoch." )
        .def_ro( "azimuth", &pr::PassPoint::azimuth, "From north towards east, in [0, 2 pi) [rad]." )
        .def_ro( "elevation", &pr::PassPoint::elevation, "Above the horizontal plane [rad]." )
        .def_ro( "range", &pr::PassPoint::range, "[km]" )
        .def_ro( "range_rate", &pr::PassPoint::range_rate, "Positive while the spacecraft recedes [km/s]." )
        .def_ro( "light_time", &pr::PassPoint::light_time, "[s]; 0 for a geometric sight." )
        .def(
            "__repr__",
            []( const pr::PassPoint& p )
            {
                return std::format(
                    "PassPoint({}, azimuth {:.3f} deg, elevation {:.3f} deg, range {:.3f} km)", utc( p.epoch ),
                    p.azimuth * degrees, p.elevation * degrees, p.range );
            } );
    nb::class_< pr::Pass >(
        m, "Pass",
        "A pass of the spacecraft over a station (spec 0022): from where it rises above the station's mask (`aos`) to "
        "where it sets below it (`los`), with the highest elevation and the least range between them." )
        .def_ro( "aos", &pr::Pass::aos, "The rise above the mask; None where the orbit starts inside the pass." )
        .def_ro( "los", &pr::Pass::los, "The set below the mask; None where the orbit ends inside the pass." )
        .def_ro( "start", &pr::Pass::start, "The first instant in view: the AOS, or the orbit's start." )
        .def_ro( "end", &pr::Pass::end, "The last: the LOS, or the orbit's end." )
        .def_ro( "highest", &pr::Pass::highest, "Where the elevation is the highest." )
        .def_ro( "closest", &pr::Pass::closest, "Where the range is the least." )
        .def_prop_ro(
            "duration", []( const pr::Pass& p ) { return ( p.end.epoch - p.start.epoch ).to_seconds(); },
            "From start to end [s]." )
        .def_prop_ro(
            "cut_start", []( const pr::Pass& p ) { return !p.aos.has_value(); },
            "Whether the orbit starts inside the pass." )
        .def_prop_ro(
            "cut_end", []( const pr::Pass& p ) { return !p.los.has_value(); },
            "Whether the orbit ends inside the pass." )
        .def(
            "__repr__",
            []( const pr::Pass& p )
            {
                return std::format(
                    "Pass({} to {}, highest {:.3f} deg)", utc( p.start.epoch ), utc( p.end.epoch ),
                    p.highest.elevation * degrees );
            } );
}

// A message's own time tags; where two segments meet at one, that epoch once.
[[nodiscard]] std::vector< Tdb > time_tags( const lunorbit::time_frames::Oem& oem )
{
    std::vector< Tdb > out;
    for ( const auto& segment : oem.segments )
    {
        for ( const auto& state : segment.states )
        {
            const Tdb t = unwrap( lunorbit::time_frames::oem_epoch( state.epoch, segment.metadata.time_system ) );
            if ( out.empty() || out.back() < t )
            {
                out.push_back( t );
            }
        }
    }
    return out;
}

// An orbit's states in ITRF at the epochs, a row each.
[[nodiscard]] Rows6 itrf_states( const pr::Orbit& orbit, const std::vector< Tdb >& epochs )
{
    Rows6 out( static_cast< Eigen::Index >( epochs.size() ), 6 );
    std::size_t hint = 0;
    for ( std::size_t i = 0; i < epochs.size(); ++i )
    {
        const auto segment = orbit.covering( epochs[i], hint );
        if ( !segment )
        {
            raise(
                lunorbit::Error{ .component = "products.orbit",
                                 .message = std::format( "{} is in none of the orbit's segments", epochs[i] ),
                                 .path = std::format( "epochs[{}]", i ) } );
        }
        hint = *segment;
        out.row( static_cast< Eigen::Index >( i ) ) = unwrap( orbit.itrf( hint, epochs[i] ) ).transpose();
    }
    return out;
}

// lunorbit.products.passes' and pointing's natives: the orbit an orbit ephemeris message's, the station and the Earth
// orientation the universe's.
void bind_pass_functions( nb::module_& m )
{
    m.def(
        "_passes",
        []( const lunorbit::time_frames::Oem& oem, const UniverseArg& universe, std::string_view station,
            const std::optional< Tdb >& start, const std::optional< Tdb >& end, double step,
            std::string_view light_time )
        {
            const pr::PassSettings settings{
                .step = step_of( step ), .light_time = light_time_named( light_time ), .start = start, .end = end
            };
            const nb::gil_scoped_release release;
            const UniverseOrbit orbit = universe_orbit( universe, oem );
            const pr::Station site = unwrap( pr::universe_station( *universe, station ) );
            return unwrap( pr::find_passes( orbit.orbit, site, settings ) );
        },
        "oem"_a, "universe"_a, "station"_a, nb::kw_only(), "start"_a = nb::none(), "end"_a = nb::none(),
        "step"_a = 10.0, "light_time"_a = "none",
        "A station's passes over an orbit ephemeris message's orbit (spec 0022, 'The method'), in time order: see "
        "lunorbit.products.passes." );
    m.def(
        "_pointing",
        []( const lunorbit::time_frames::Oem& oem, const UniverseArg& universe, std::string_view station,
            const TdbEpochs& epochs, std::string_view light_time )
        {
            const pr::LightTime sight = light_time_named( light_time );
            const nb::gil_scoped_release release;
            const UniverseOrbit orbit = universe_orbit( universe, oem );
            const pr::Station site = unwrap( pr::universe_station( *universe, station ) );
            Rows5 out( static_cast< Eigen::Index >( epochs.epochs.size() ), 5 );
            std::size_t hint = 0;
            for ( std::size_t i = 0; i < epochs.epochs.size(); ++i )
            {
                const Tdb& t = epochs.epochs[i];
                const auto segment = orbit.orbit.covering( t, hint );
                if ( !segment )
                {
                    raise(
                        lunorbit::Error{ .component = "products.passes",
                                         .message = std::format( "{} is in none of the orbit's segments", t ),
                                         .path = std::format( "epochs[{}]", i ) } );
                }
                hint = *segment;
                const pr::PassPoint p = unwrap( pr::look_at( orbit.orbit, site, hint, t, sight ) );
                out.row( static_cast< Eigen::Index >( i ) ) << p.azimuth, p.elevation, p.range, p.range_rate,
                    p.light_time;
            }
            return out;
        },
        "oem"_a, "universe"_a, "station"_a, "epochs"_a, nb::kw_only(), "light_time"_a = "none",
        "What a station sees of an orbit ephemeris message's orbit at epochs (spec 0022 (4)): a row an epoch of "
        "azimuth, elevation [rad], range [km], range rate [km/s] and light time [s]; see "
        "lunorbit.products.pointing." );
    m.def(
        "_itrf_states",
        []( const lunorbit::time_frames::Oem& oem, const UniverseArg& universe,
            const std::optional< TdbEpochs >& epochs )
        {
            const nb::gil_scoped_release release;
            const UniverseOrbit orbit = universe_orbit( universe, oem );
            std::vector< Tdb > at = epochs ? epochs->epochs : time_tags( oem );
            Rows6 states = itrf_states( orbit.orbit, at );
            return std::pair{ std::move( at ), std::move( states ) };
        },
        "oem"_a, "universe"_a, "epochs"_a = nb::none(),
        "An orbit ephemeris message's orbit in ITRF, at its own time tags or at `epochs`: the epochs and the states, a "
        "row each [km, km/s]; see lunorbit.od.fixes_of." );
}

} // namespace

void bind_passes( nb::module_& m )
{
    bind_pass_classes( m );
    bind_pass_functions( m );
    m.def( "passes_schema", &pr::passes_schema, "The JSON Schema of passes files (spec 0022)." );
    m.def( "passes_result_schema", &pr::passes_result_schema, "The JSON Schema of passes documents (spec 0022)." );
    m.def(
        "_run_passes_reporting",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory ) -> nb::object
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return pr::passes_file_reporting( path, directory );
            }();
            nb::dict d;
            if ( result )
            {
                d["document"] = to_python( cfg::write_document( result->document, pr::passes_result_schema_version ) );
                d["directory"] = result->directory;
                return d;
            }
            const pr::PassesFailure& failure = result.error();
            d["stage"] = std::string{ pr::to_string( failure.stage ) };
            d["text"] = std::format( "{}", failure.error );
            d["error_document"] = failure.document.empty() ? nb::object{ nb::none() } : nb::cast( failure.document );
            return d;
        },
        "path"_a, "directory"_a = nb::none(),
        "run_passes for the command line (spec 0022): {'document', 'directory'}, or for a failed run {'stage', "
        "'text', 'error_document'} (the error document's path, None if it could not be written)." );
    m.def(
        "run_passes",
        []( const std::filesystem::path& path, const std::optional< std::filesystem::path >& directory )
        {
            auto result = [&]
            {
                const nb::gil_scoped_release release;
                return pr::passes_file_reporting( path, directory );
            }();
            if ( !result )
            {
                raise( result.error().error );
            }
            return to_python( cfg::write_document( result->document, pr::passes_result_schema_version ) );
        },
        "path"_a, nb::kw_only(), "directory"_a = nb::none(),
        "Runs a passes file (spec 0022): each station's passes over the orbit (an ephemeris, or a run's prediction "
        "continued for up to seven days and written as an OEM), with light time if asked, and the pointing table; the "
        "passes document as a dictionary. Products go to the file's products directory or `directory`; a failure "
        "raises lunorbit.Error and leaves error.json there." );
    m.def(
        "read_passes_result",
        []( const std::filesystem::path& path )
        {
            const auto text = unwrap( cfg::read_file( path ) );
            const auto document = unwrap( pr::read_passes_result( text, path.string() ) );
            return to_python( cfg::write_document( document, pr::passes_result_schema_version ) );
        },
        "path"_a, "A passes document (JSON) as a dictionary, validated." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_passes( nb::module_& m )
{
    lunorbit_unity_id::bind_passes( m );
}

} // namespace lunorbit_python
