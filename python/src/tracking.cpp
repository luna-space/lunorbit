// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings of ground stations' tracking (spec 0043), lunorbit.od's native area: a campaign's measurements as
// columns (Tracking), a bias (Bias), what an estimate leaves of them (TrackingFit), and the simulator's native.
#include "tracking.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/estimation/host/crd.hpp"
#include "lunorbit/estimation/host/geocentric.hpp"
#include "lunorbit/estimation/host/laser.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/estimation/host/tdm.hpp"
#include "lunorbit/estimation/host/tide_raisers.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/products/host/universe.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

#include "common.hpp"
#include "orbit_states.hpp"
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

[[noreturn]] void fail( std::string message )
{
    raise( lunorbit::Error{ .component = "estimation.tracking", .message = std::move( message ) } );
}

} // namespace
} // namespace lunorbit_unity_id

std::size_t PyTracking::number( const std::string& name )
{
    const auto found = std::ranges::find( stations, name );
    if ( found != stations.end() )
    {
        return static_cast< std::size_t >( found - stations.begin() );
    }
    stations.push_back( name );
    return stations.size() - 1;
}

PyTracking joined( PyTracking a, const PyTracking& b )
{
    for ( lunorbit::estimation::TrackingMeasurement m : b.measured )
    {
        m.station = a.number( b.stations[m.station] );
        if ( m.uplink )
        {
            m.uplink = a.number( b.stations[*m.uplink] );
        }
        a.measured.push_back( m );
    }
    return a;
}

lunorbit::estimation::Tracking placed_tracking(
    const PyTracking& t, const lunorbit::dynamics::UniverseDescription& universe )
{
    lunorbit::estimation::Tracking out{ .stations = {}, .measurements = t.measured };
    for ( const std::string& name : t.stations )
    {
        const auto s = unwrap( lunorbit::products::universe_station( universe, name ) );
        auto placed = lunorbit::estimation::tracking_station( name, s.place, s.ellipsoid );
        placed.mask = s.mask;
        placed.horizon = s.horizon;
        out.stations.push_back( std::move( placed ) );
    }
    return out;
}

std::optional< lunorbit::estimation::Geocentre > geocentre_of(
    const UniverseArg& universe, const lunorbit::dynamics::Model& model )
{
    const auto& d = model.description();
    const auto center = std::ranges::find( d.bodies, d.dynamics.center, &lunorbit::dynamics::BodyDescription::name );
    if ( center == d.bodies.end() || center->naif_id == 399 )
    {
        return std::nullopt;
    }
    return unwrap( lunorbit::estimation::Geocentre::from( *universe, center->name, universe.kept ) );
}

std::vector< lunorbit::estimation::TrackingBias > placed_biases(
    const std::vector< PyBias >& biases, const PyTracking& t )
{
    std::vector< lunorbit::estimation::TrackingBias > out;
    out.reserve( biases.size() );
    for ( const PyBias& b : biases )
    {
        const auto found = std::ranges::find( t.stations, b.station );
        if ( found == t.stations.end() )
        {
            lunorbit_unity_id::fail(
                std::format(
                    "the bias of '{}': no tracking from a station of that name{}", b.station,
                    lunorbit::config::did_you_mean( b.station, t.stations ) ) );
        }
        out.push_back(
            { .station = static_cast< std::size_t >( found - t.stations.begin() ),
              .kind = b.kind,
              .value = b.value,
              .sigma = b.sigma,
              .estimated = b.estimated } );
    }
    return out;
}

namespace lunorbit_unity_id
{
namespace
{

namespace est = lunorbit::estimation;
namespace tf = lunorbit::time_frames;
using namespace nb::literals;

using Tdb = tf::Epoch< tf::TimeScale::TDB >;
using TdbEpochs = EpochList< tf::TimeScale::TDB >;
using Names = std::variant< std::string, std::vector< std::string > >;
using Numbers = std::variant< double, Eigen::VectorXd, std::vector< double > >;
using Flags = Eigen::Array< bool, Eigen::Dynamic, 1 >;
using Lights = std::variant< est::LaserLight, std::vector< std::optional< est::LaserLight > > >;

est::TrackingKind kind_named( const std::string& name )
{
    std::vector< std::string > names;
    std::string list;
    for ( const est::TrackingKind k : est::tracking_kinds )
    {
        if ( est::tracking_kind_name( k ) == name )
        {
            return k;
        }
        names.emplace_back( est::tracking_kind_name( k ) );
        list += std::format( "{}{}", list.empty() ? "" : ", ", names.back() );
    }
    fail(
        std::format( "the measurement '{}': one of {}{}", name, list, lunorbit::config::did_you_mean( name, names ) ) );
}

// One of a column given once for all, or the i-th.
const std::string& text_at( const Names& column, std::size_t i )
{
    const auto* const one = std::get_if< std::string >( &column );
    return one != nullptr ? *one : std::get< std::vector< std::string > >( column )[i];
}

double number_at( const Numbers& column, std::size_t i )
{
    if ( const auto* const one = std::get_if< double >( &column ) )
    {
        return *one;
    }
    const auto* const array = std::get_if< Eigen::VectorXd >( &column );
    return array != nullptr ? ( *array )[static_cast< Eigen::Index >( i )]
                            : std::get< std::vector< double > >( column )[i];
}

// A column given entry by entry has one an epoch.
template< class One, class... Many >
void check_length( const std::variant< One, Many... >& column, std::size_t n, const char* name )
{
    const std::size_t given = std::visit(
        [n]< class C >( const C& c )
        {
            if constexpr ( std::is_same_v< C, One > )
            {
                return n;
            }
            else
            {
                return static_cast< std::size_t >( c.size() );
            }
        },
        column );
    if ( given != n )
    {
        fail( std::format( "{} epochs and {} of `{}`: one for all, or one an epoch", n, given, name ) );
    }
}

// The light of a laser's i-th measurement: one given for all is the laser ranges' alone.
std::optional< est::LaserLight > light_at(
    const std::optional< Lights >& column, std::size_t i, est::TrackingKind kind )
{
    if ( !column )
    {
        return std::nullopt;
    }
    if ( const auto* const one = std::get_if< est::LaserLight >( &*column ) )
    {
        return kind == est::TrackingKind::LaserRange ? std::optional{ *one } : std::nullopt;
    }
    return std::get< std::vector< std::optional< est::LaserLight > > >( *column )[i];
}

PyTracking tracking_of(
    const TdbEpochs& epochs, const Names& station, const Names& kind, const Numbers& values, const Numbers& sigma,
    const Numbers& count, const std::optional< Names >& uplink, const std::optional< Lights >& light )
{
    const std::size_t n = epochs.epochs.size();
    check_length( station, n, "station" );
    check_length( kind, n, "kind" );
    check_length( values, n, "values" );
    check_length( sigma, n, "sigma" );
    check_length( count, n, "count" );
    if ( uplink )
    {
        check_length( *uplink, n, "uplink" );
    }
    if ( light )
    {
        check_length( *light, n, "light" );
    }
    PyTracking out;
    for ( std::size_t i = 0; i < n; ++i )
    {
        est::TrackingMeasurement m{ .epoch = epochs.epochs[i],
                                    .station = out.number( text_at( station, i ) ),
                                    .kind = kind_named( text_at( kind, i ) ),
                                    .value = number_at( values, i ),
                                    .sigma = number_at( sigma, i ) };
        m.count = m.kind == est::TrackingKind::RangeRate ? number_at( count, i ) : 0.0;
        m.light = light_at( light, i, m.kind );
        if ( uplink )
        {
            m.uplink = out.number( text_at( *uplink, i ) );
        }
        out.measured.push_back( m );
    }
    // The stations' places come from a universe: the rest is checked now.
    if ( const auto e = est::tracking_problem(
             { .stations = std::vector< est::TrackingStation >( out.stations.size() ),
               .measurements = out.measured } ) )
    {
        fail( e->message );
    }
    return out;
}

// Standard deviations by kind, each above zero.
std::array< double, est::tracking_kinds.size() > sigmas( const std::map< std::string, double >& given )
{
    std::array< double, est::tracking_kinds.size() > out{};
    for ( const auto& [kind, value] : given )
    {
        if ( !( value > 0.0 ) || !std::isfinite( value ) )
        {
            fail( std::format( "sigma['{}'] = {}: a standard deviation is above zero", kind, value ) );
        }
        out[static_cast< std::size_t >( kind_named( kind ) )] = value;
    }
    return out;
}

// What a two-way value is, as is agreed with the other side of a message.
est::TdmTwoWay way_named( const std::optional< std::string >& two_way )
{
    if ( !two_way )
    {
        return est::TdmTwoWay::Unsaid;
    }
    if ( *two_way != "whole" && *two_way != "half" )
    {
        fail( std::format( "two_way = '{}': 'whole' (the way up and down) or 'half' of it", *two_way ) );
    }
    return *two_way == "whole" ? est::TdmTwoWay::Whole : est::TdmTwoWay::Half;
}

// What a message leaves to an agreement with its station, as Python gives it.
est::TdmSettings tdm_settings(
    const std::map< std::string, double >& sigma, const std::optional< std::string >& two_way,
    const std::optional< std::string >& delays, std::optional< double > turnaround,
    const std::map< std::string, std::string >& stations, const std::optional< std::string >& spacecraft,
    const std::vector< std::string >& skip )
{
    est::TdmSettings out{ .sigma = sigmas( sigma ),
                          .two_way = way_named( two_way ),
                          .turnaround = turnaround.value_or( 0.0 ),
                          .stations = stations,
                          .spacecraft = spacecraft.value_or( "" ),
                          .skip = { skip.begin(), skip.end() } };
    if ( delays )
    {
        if ( *delays != "included" && *delays != "removed" )
        {
            fail(
                std::format( "delays = '{}': 'included' in the measurements, or 'removed' by the station", *delays ) );
        }
        out.delays = *delays == "included" ? est::TdmDelays::Included : est::TdmDelays::Removed;
    }
    if ( turnaround && !( *turnaround > 0.0 ) )
    {
        fail( std::format( "turnaround = {}: the transponder's ratio, as 240 / 221", *turnaround ) );
    }
    return out;
}

// What a message written says beside its measurements.
est::TdmHeader tdm_header(
    const std::string& spacecraft, const std::string& originator, const std::optional< std::string >& two_way,
    const std::optional< std::string >& creation_date, int epoch_digits )
{
    return { .spacecraft = spacecraft,
             .originator = originator,
             .creation_date = creation_date ? unwrap( tf::parse_time_tag( *creation_date ) ) : est::utc_now(),
             .two_way = way_named( two_way ),
             .epoch_digits = epoch_digits };
}

// A message's names of the stations, where they differ from one's own.
std::vector< std::string > names_sent( const PyTracking& t, const std::map< std::string, std::string >& stations )
{
    for ( const auto& [own, sent] : stations )
    {
        if ( !std::ranges::contains( t.stations, own ) )
        {
            fail( std::format( "stations['{}']: no station of the tracking", own ) );
        }
    }
    std::vector< std::string > out;
    for ( const std::string& own : t.stations )
    {
        const auto sent = stations.find( own );
        const std::string& name = sent == stations.end() ? own : sent->second;
        if ( std::ranges::contains( out, name ) )
        {
            fail( std::format( "two stations named '{}' in the message", name ) );
        }
        out.push_back( name );
    }
    return out;
}

PyTracking of_message( est::TdmTracking t )
{
    return { .stations = std::move( t.stations ), .measured = std::move( t.measurements ) };
}

PyTracking of_points( est::CrdRanges r )
{
    return { .stations = std::move( r.stations ), .measured = std::move( r.measurements ) };
}

// The measurements that `keep` takes, the stations those they name.
template< class Keep >
PyTracking chosen( const PyTracking& t, const Keep& keep )
{
    PyTracking out;
    for ( est::TrackingMeasurement m : t.measured )
    {
        if ( !keep( m ) )
        {
            continue;
        }
        m.station = out.number( t.stations[m.station] );
        if ( m.uplink )
        {
            m.uplink = out.number( t.stations[*m.uplink] );
        }
        out.measured.push_back( m );
    }
    return out;
}

// A column of the measurements.
template< class Of >
Eigen::VectorXd numbers( const PyTracking& t, const Of& of )
{
    Eigen::VectorXd out( static_cast< Eigen::Index >( t.measured.size() ) );
    for ( std::size_t i = 0; i < t.measured.size(); ++i )
    {
        out[static_cast< Eigen::Index >( i )] = of( t.measured[i] );
    }
    return out;
}

std::string name_of( const PyTracking& t, const est::TrackingMeasurement& m )
{
    return std::format( "{}.{}", t.stations[m.station], est::tracking_kind_name( m.kind ) );
}

// The residuals of a station's measurements of a kind.
struct PyTrackingStatistics
{
    std::size_t measurements{ 0 };
    std::size_t edited{ 0 };
    double mean{ 0.0 };
    double rms{ 0.0 };
    double normalised{ 0.0 };
};

std::map< std::string, PyTrackingStatistics > statistics( const PyTrackingFit& f )
{
    std::map< std::string, PyTrackingStatistics > out;
    for ( std::size_t i = 0; i < f.rows().size(); ++i )
    {
        const est::TrackingMeasurement& m = f.tracking().measured[i];
        const est::TrackingResidual& r = f.rows()[i];
        PyTrackingStatistics& s = out[name_of( f.tracking(), m )];
        ++s.measurements;
        if ( !r.used )
        {
            ++s.edited;
            continue;
        }
        s.mean += r.residual;
        s.rms += r.residual * r.residual;
        s.normalised += ( r.residual / m.sigma ) * ( r.residual / m.sigma );
    }
    for ( auto& [name, s] : out )
    {
        const auto n = static_cast< double >( std::max< std::size_t >( s.measurements - s.edited, 1 ) );
        s.mean /= n;
        s.rms = std::sqrt( s.rms / n );
        s.normalised = std::sqrt( s.normalised / n );
    }
    return out;
}

// copy.copy and copy.deepcopy of a class that holds values alone.
template< class T >
void bind_value_copies( nb::class_< T >& c )
{
    c.def( "__copy__", []( const T& v ) { return T{ v }; } );
    c.def( "__deepcopy__", []( const T& v, const nb::handle& /*memo*/ ) { return T{ v }; }, "memo"_a );
}

void bind_light( nb::module_& od )
{
    nb::class_< est::LaserLight > light(
        od, "LaserLight",
        "A laser's light and the air it goes into, as the station measures it: what the air's delay of a 'laser_range' "
        "is computed from." );
    light
        .def(
            "__init__",
            []( est::LaserLight* self, double wavelength, double pressure, double temperature, double humidity )
            {
                new ( self ) est::LaserLight{
                    .wavelength = wavelength, .pressure = pressure, .temperature = temperature, .humidity = humidity
                };
            },
            nb::kw_only(), "wavelength"_a, "pressure"_a, "temperature"_a, "humidity"_a,
            "`wavelength` [um] (0.532 a green laser's), `pressure` [hPa], `temperature` [K] and relative `humidity` "
            "[%] at the station." )
        .def_rw( "wavelength", &est::LaserLight::wavelength, "[um]" )
        .def_rw( "pressure", &est::LaserLight::pressure, "[hPa]" )
        .def_rw( "temperature", &est::LaserLight::temperature, "[K]" )
        .def_rw( "humidity", &est::LaserLight::humidity, "Relative [%]." )
        .def(
            "__repr__",
            []( const est::LaserLight& l )
            {
                return std::format(
                    "LaserLight(wavelength={:.6g}, pressure={:.6g}, temperature={:.6g}, humidity={:.4g})", l.wavelength,
                    l.pressure, l.temperature, l.humidity );
            } );
    bind_value_copies( light );
}

// The laser ranges of a file or of its text.
void bind_points( nb::class_< PyTracking >& tracking )
{
    const auto settings = []( double sigma, std::map< std::string, std::string > stations,
                              const std::optional< std::string >& satellite, double centre_of_mass )
    {
        return est::CrdSettings{ .sigma = sigma,
                                 .stations = std::move( stations ),
                                 .satellite = satellite.value_or( "" ),
                                 .centre_of_mass = centre_of_mass };
    };
    tracking
        .def_static(
            "load_crd",
            [settings](
                const std::filesystem::path& path, double sigma, std::map< std::string, std::string > stations,
                const std::optional< std::string >& satellite, double centre_of_mass )
            {
                const nb::gil_scoped_release release;
                return of_points( unwrap(
                    est::read_crd( path, settings( sigma, std::move( stations ), satellite, centre_of_mass ) ) ) );
            },
            "path"_a, nb::kw_only(), "sigma"_a, "stations"_a = std::map< std::string, std::string >{},
            "satellite"_a = nb::none(), "centre_of_mass"_a = 0.0,
            "The laser ranges ('laser_range') of a Consolidated Laser Ranging Data file (CRD, versions 1 and 2), one a "
            "normal point, at their reception, with their light and the weather of their pass. `sigma`: their standard "
            "deviation [km], the models' share in it. `stations`: the universe's names of the stations taken, by pad "
            "number, {'7090': 'yarragadee'}; without it all are, named by their numbers. `satellite`: the one to take "
            "of several. `centre_of_mass` [km], added: how far the satellite's centre of mass is beyond what its "
            "reflectors answer from. Sessions that their station marks as suspect are left out, one sent again "
            "counts once." )
        .def_static(
            "read_crd",
            [settings](
                const std::string& text, double sigma, std::map< std::string, std::string > stations,
                const std::optional< std::string >& satellite, double centre_of_mass )
            {
                const nb::gil_scoped_release release;
                return of_points( unwrap(
                    est::parse_crd( text, settings( sigma, std::move( stations ), satellite, centre_of_mass ) ) ) );
            },
            "text"_a, nb::kw_only(), "sigma"_a, "stations"_a = std::map< std::string, std::string >{},
            "satellite"_a = nb::none(), "centre_of_mass"_a = 0.0, "As load_crd, from the file's text." )
        .def_prop_ro(
            "light",
            []( const PyTracking& t )
            {
                std::vector< std::optional< est::LaserLight > > out;
                out.reserve( t.measured.size() );
                for ( const est::TrackingMeasurement& m : t.measured )
                {
                    out.push_back( m.light );
                }
                return out;
            },
            "The laser ranges' light and weather; None for the other kinds." );
}

PyTracking within( const PyTracking& t, const GivenEpoch& start, const GivenEnd& end, double margin )
{
    if ( !std::isfinite( margin ) || margin < 0.0 )
    {
        fail( std::format( "margin {}: seconds, 0 or more", margin ) );
    }
    const auto last = end_from( start.epoch, end );
    if ( !last )
    {
        fail( last.error() );
    }
    const est::Tracking kept = est::tracking_within(
        { .stations = {}, .measurements = t.measured }, engine_epoch< tf::TimeScale::TDB >( start.epoch ),
        engine_epoch< tf::TimeScale::TDB >( *last ), margin );
    return chosen(
        PyTracking{ .stations = t.stations, .measured = kept.measurements }, []( const auto& ) { return true; } );
}

// A station's message: read, and written.
void bind_messages( nb::class_< PyTracking >& tracking )
{
    tracking
        .def_static(
            "load",
            []( const std::filesystem::path& path, const std::map< std::string, double >& sigma,
                const std::optional< std::string >& two_way, const std::optional< std::string >& delays,
                std::optional< double > turnaround, const std::map< std::string, std::string >& stations,
                const std::optional< std::string >& spacecraft, const std::vector< std::string >& skip )
            {
                const nb::gil_scoped_release release;
                return of_message( unwrap(
                    est::read_tdm(
                        path, tdm_settings( sigma, two_way, delays, turnaround, stations, spacecraft, skip ) ) ) );
            },
            "path"_a, nb::kw_only(), "sigma"_a, "two_way"_a = nb::none(), "delays"_a = nb::none(),
            "turnaround"_a = nb::none(), "stations"_a = std::map< std::string, std::string >{},
            "spacecraft"_a = nb::none(), "skip"_a = std::vector< std::string >{},
            "The tracking of a CCSDS Tracking Data Message (KVN, versions 1.0 and 2.0): its ranges, range rates, "
            "azimuths and elevations, and range rates from received frequencies with a constant uplink's. `sigma`: the "
            "standard deviations by kind, which a message does not have. What the standard leaves to an agreement with "
            "the station is asked for where the message needs it: `two_way`, whether two-way ranges and range rates "
            "are "
            "the 'whole' way's or 'half' of it; `delays`, whether the equipment's delays the message names are still "
            "'included' in the measurements (they are taken off) or 'removed'; `turnaround`, the transponder's ratio. "
            "`stations`: the universe's names of the message's stations, {'DSS-25': 'goldstone'}, where they differ; "
            "`spacecraft`: the one to take of several; `skip`: keywords of the data to leave out, and DEGRADED for "
            "the segments so marked." )
        .def_static(
            "read",
            []( const std::string& text, const std::map< std::string, double >& sigma,
                const std::optional< std::string >& two_way, const std::optional< std::string >& delays,
                std::optional< double > turnaround, const std::map< std::string, std::string >& stations,
                const std::optional< std::string >& spacecraft, const std::vector< std::string >& skip )
            {
                const nb::gil_scoped_release release;
                return of_message( unwrap(
                    est::parse_tdm(
                        text, tdm_settings( sigma, two_way, delays, turnaround, stations, spacecraft, skip ) ) ) );
            },
            "text"_a, nb::kw_only(), "sigma"_a, "two_way"_a = nb::none(), "delays"_a = nb::none(),
            "turnaround"_a = nb::none(), "stations"_a = std::map< std::string, std::string >{},
            "spacecraft"_a = nb::none(), "skip"_a = std::vector< std::string >{}, "As load, from the message's text." )
        .def(
            "write",
            []( const PyTracking& t, const std::string& spacecraft, const std::string& originator,
                const std::optional< std::string >& two_way, const std::map< std::string, std::string >& stations,
                const std::optional< std::string >& creation_date, int epoch_digits )
            {
                return unwrap(
                    est::format_tdm(
                        names_sent( t, stations ), t.measured,
                        tdm_header( spacecraft, originator, two_way, creation_date, epoch_digits ) ) );
            },
            nb::kw_only(), "spacecraft"_a, "originator"_a, "two_way"_a = nb::none(),
            "stations"_a = std::map< std::string, std::string >{}, "creation_date"_a = nb::none(), "epoch_digits"_a = 9,
            "The tracking as the text of a CCSDS Tracking Data Message (KVN, version 2.0), which `read` takes back: "
            "ranges [km], range rates [km/s], azimuths and elevations [deg], tagged in UTC at their reception with "
            "`epoch_digits` decimals of a second. `spacecraft` is the participant's name, by custom its international "
            "designator. With two-way ranges or range rates, `two_way` says which values the reader is to have, "
            "'whole' "
            "(the way up and down) or 'half' of it: the standard leaves it to an agreement. `stations`: the message's "
            "names of one's own, {'goldstone': 'DSS-25'}, where they differ; `creation_date` (UTC, text) defaults to "
            "now. A message has no standard deviations, and no place for a laser's light: laser ranges are refused." )
        .def(
            "save",
            []( const PyTracking& t, const std::filesystem::path& path, const std::string& spacecraft,
                const std::string& originator, const std::optional< std::string >& two_way,
                const std::map< std::string, std::string >& stations, const std::optional< std::string >& creation_date,
                int epoch_digits )
            {
                const auto written = est::write_tdm(
                    path, names_sent( t, stations ), t.measured,
                    tdm_header( spacecraft, originator, two_way, creation_date, epoch_digits ) );
                if ( !written )
                {
                    raise( written.error() );
                }
            },
            "path"_a, nb::kw_only(), "spacecraft"_a, "originator"_a, "two_way"_a = nb::none(),
            "stations"_a = std::map< std::string, std::string >{}, "creation_date"_a = nb::none(), "epoch_digits"_a = 9,
            "The message written as a file, which `load` takes back: see write." );
}

void bind_measurements( nb::module_& od )
{
    nb::class_< PyTracking > tracking(
        od, "Tracking",
        "Measurements of a spacecraft by ground stations, each at the epoch its signal was received: 'range' (two-way: "
        "half the way up and down) and 'range_one_way' (the way down) [km]; 'range_rate', the mean rate of the "
        "two-way range over the `count` seconds that end at the epoch, or the instant's with a count of 0 [km/s]; "
        "'azimuth' (from north towards east) and 'elevation' [rad]; 'laser_range', a two-way range by light [km]. The "
        "stations are a universe's, by name. `a + b` joins two." );
    tracking.def(
        "__init__",
        []( PyTracking* self, const TdbEpochs& epochs, const Names& station, const Names& kind, const Numbers& values,
            const Numbers& sigma, const Numbers& count, const std::optional< Names >& uplink,
            const std::optional< Lights >& light )
        { new ( self ) PyTracking{ tracking_of( epochs, station, kind, values, sigma, count, uplink, light ) }; },
        "epochs"_a, "station"_a, "kind"_a, "values"_a, "sigma"_a, nb::kw_only(), "count"_a = 0.0,
        "uplink"_a = nb::none(), "light"_a = nb::none(),
        "One measurement an epoch. `station`, `kind`, `sigma` (the standard deviation, in the value's unit) and "
        "`count` are one for all, or one an epoch; `uplink` names the station that sent the signal up where it is "
        "not the one that received it; `light` (LaserLight) is the laser ranges' light and weather, which the "
        "air's delay needs." );
    bind_messages( tracking );
    tracking.def( "__len__", []( const PyTracking& t ) { return t.measured.size(); } )
        .def(
            "__add__", []( const PyTracking& a, const PyTracking& b ) { return joined( a, b ); }, nb::is_operator() )
        .def_prop_ro(
            "epochs",
            []( const PyTracking& t )
            {
                std::vector< PyEpoch > out;
                out.reserve( t.measured.size() );
                for ( const est::TrackingMeasurement& m : t.measured )
                {
                    out.push_back( in_scale( python_epoch( m.epoch ), Scale::UTC ) );
                }
                return out;
            },
            "The epochs of reception, in UTC." )
        .def_ro( "stations", &PyTracking::stations, "The stations' names, each once." )
        .def_prop_ro(
            "station",
            []( const PyTracking& t )
            {
                std::vector< std::string > out;
                out.reserve( t.measured.size() );
                for ( const est::TrackingMeasurement& m : t.measured )
                {
                    out.push_back( t.stations[m.station] );
                }
                return out;
            },
            "The receiving station of each measurement." )
        .def_prop_ro(
            "kind",
            []( const PyTracking& t )
            {
                std::vector< std::string > out;
                out.reserve( t.measured.size() );
                for ( const est::TrackingMeasurement& m : t.measured )
                {
                    out.emplace_back( est::tracking_kind_name( m.kind ) );
                }
                return out;
            },
            "What each measures." )
        .def_prop_ro(
            "values", []( const PyTracking& t ) { return numbers( t, []( const auto& m ) { return m.value; } ); },
            "[km, km/s or rad]" )
        .def_prop_ro(
            "sigma", []( const PyTracking& t ) { return numbers( t, []( const auto& m ) { return m.sigma; } ); },
            "The standard deviations, in the values' units." )
        .def_prop_ro(
            "count", []( const PyTracking& t ) { return numbers( t, []( const auto& m ) { return m.count; } ); },
            "The range rates' counts [s]; 0 for the other kinds." )
        .def_prop_ro(
            "uplink",
            []( const PyTracking& t )
            {
                std::vector< std::string > out;
                out.reserve( t.measured.size() );
                for ( const est::TrackingMeasurement& m : t.measured )
                {
                    out.push_back( t.stations[m.uplink.value_or( m.station )] );
                }
                return out;
            },
            "The station that sent each two-way signal up; the receiving one where no other was named." )
        .def(
            "within", &within, "start"_a, "end"_a, nb::kw_only(), "margin"_a = 2.0,
            "The measurements an arc from `start` to `end` (an epoch, or a duration from the start) holds: received "
            "by its end, their signal at the spacecraft after its start. `margin` [s] is left for the signal's way "
            "from "
            "the spacecraft: 2 hold to 600 000 km, and 34 to 10 million km." )
        .def(
            "of",
            []( const PyTracking& t, const std::optional< std::string >& station,
                const std::optional< std::string >& kind )
            {
                const auto k = kind ? std::optional{ kind_named( *kind ) } : std::nullopt;
                if ( station && std::ranges::find( t.stations, *station ) == t.stations.end() )
                {
                    fail(
                        std::format(
                            "no station '{}' in the tracking{}", *station,
                            lunorbit::config::did_you_mean( *station, t.stations ) ) );
                }
                return chosen(
                    t, [&]( const est::TrackingMeasurement& m )
                    { return ( !station || t.stations[m.station] == *station ) && ( !k || m.kind == *k ); } );
            },
            nb::kw_only(), "station"_a = nb::none(), "kind"_a = nb::none(),
            "The measurements of a station, of a kind, or of both." )
        .def(
            "__repr__",
            []( const PyTracking& t )
            {
                std::string from;
                for ( const std::string& s : t.stations )
                {
                    from += std::format( "{}{}", from.empty() ? "" : ", ", s );
                }
                if ( t.measured.empty() )
                {
                    return std::string{ "Tracking(0 measurements)" };
                }
                const auto [first, last] =
                    std::ranges::minmax_element( t.measured, {}, &est::TrackingMeasurement::epoch );
                return std::format(
                    "Tracking({} measurements from {}, {} to {})", t.measured.size(), from,
                    brief_text( in_scale( python_epoch( first->epoch ), Scale::UTC ) ),
                    brief_text( in_scale( python_epoch( last->epoch ), Scale::UTC ) ) );
            } );
    bind_points( tracking );
    bind_value_copies( tracking );
}

void bind_bias( nb::module_& od )
{
    nb::class_< PyBias > bias(
        od, "Bias",
        "A constant offset of a station's measurements of one kind, in the kind's unit: estimated from `value` with "
        "the a priori standard deviation `sigma` (0: none), or with estimated=False applied as given." );
    bias.def(
            "__init__",
            []( PyBias* self, std::string station, const std::string& kind, double value, double sigma, bool estimated )
            {
                new ( self ) PyBias{ .station = std::move( station ),
                                     .kind = kind_named( kind ),
                                     .value = value,
                                     .sigma = sigma,
                                     .estimated = estimated };
            },
            "station"_a, "kind"_a, "value"_a = 0.0, nb::kw_only(), "sigma"_a = 0.0, "estimated"_a = true )
        .def_rw( "station", &PyBias::station )
        .def_prop_rw(
            "kind", []( const PyBias& b ) { return std::string{ est::tracking_kind_name( b.kind ) }; },
            []( PyBias& b, const std::string& kind ) { b.kind = kind_named( kind ); } )
        .def_rw( "value", &PyBias::value )
        .def_rw( "sigma", &PyBias::sigma )
        .def_rw( "estimated", &PyBias::estimated )
        .def(
            "__repr__",
            []( const PyBias& b )
            {
                return std::format(
                    "Bias('{}', '{}', {}, sigma={}, estimated={})", b.station, est::tracking_kind_name( b.kind ),
                    b.value, b.sigma, b.estimated ? "True" : "False" );
            } );
    bind_value_copies( bias );
}

void bind_fit( nb::module_& od )
{
    nb::class_< est::TrackingBiasResult >( od, "BiasResult", "A bias of the tracking, as estimated or as applied." )
        .def_ro( "value", &est::TrackingBiasResult::value, "[km, km/s or rad]" )
        .def_ro( "sigma", &est::TrackingBiasResult::sigma, "Formal; 0 when applied as given." )
        .def_ro( "estimated", &est::TrackingBiasResult::estimated )
        .def(
            "__repr__",
            []( const est::TrackingBiasResult& b )
            {
                return std::format(
                    "BiasResult(value={:.9g}, sigma={:.3g}, estimated={})", b.value, b.sigma,
                    b.estimated ? "True" : "False" );
            } );
    nb::class_< PyTrackingStatistics >(
        od, "TrackingStatistics",
        "The residuals of a station's measurements of a kind, those edited left out of the mean and the RMS." )
        .def_ro( "measurements", &PyTrackingStatistics::measurements )
        .def_ro( "edited", &PyTrackingStatistics::edited )
        .def_ro( "mean", &PyTrackingStatistics::mean, "[km, km/s or rad]" )
        .def_ro( "rms", &PyTrackingStatistics::rms, "[km, km/s or rad]" )
        .def_ro( "normalised", &PyTrackingStatistics::normalised, "The RMS of the residuals over their sigmas." )
        .def(
            "__repr__",
            []( const PyTrackingStatistics& s )
            {
                return std::format(
                    "TrackingStatistics(measurements={}, edited={}, mean={:.3g}, rms={:.3g}, normalised={:.3g})",
                    s.measurements, s.edited, s.mean, s.rms, s.normalised );
            } );
    nb::class_< PyTrackingFit >(
        od, "TrackingFit", "What an estimate leaves of its tracking, a row a measurement in the order given." )
        .def_prop_ro(
            "tracking", []( const PyTrackingFit& f ) { return f.tracking(); }, "The measurements." )
        .def_prop_ro(
            "residuals",
            []( const PyTrackingFit& f )
            {
                Eigen::VectorXd out( static_cast< Eigen::Index >( f.rows().size() ) );
                for ( std::size_t i = 0; i < f.rows().size(); ++i )
                {
                    out[static_cast< Eigen::Index >( i )] = f.rows()[i].residual;
                }
                return out;
            },
            "Observed minus computed, the biases taken off [km, km/s or rad]." )
        .def_prop_ro(
            "elevations",
            []( const PyTrackingFit& f )
            {
                Eigen::VectorXd out( static_cast< Eigen::Index >( f.rows().size() ) );
                for ( std::size_t i = 0; i < f.rows().size(); ++i )
                {
                    out[static_cast< Eigen::Index >( i )] = f.rows()[i].elevation;
                }
                return out;
            },
            "Where the station saw the estimated orbit [rad]." )
        .def_prop_ro(
            "used",
            []( const PyTrackingFit& f )
            {
                Flags out( static_cast< Eigen::Index >( f.rows().size() ) );
                for ( std::size_t i = 0; i < f.rows().size(); ++i )
                {
                    out[static_cast< Eigen::Index >( i )] = f.rows()[i].used;
                }
                return out;
            },
            "False when edited." )
        .def_prop_ro( "statistics", &statistics, "By station and kind: 'kiruna.range'." )
        .def_prop_ro(
            "thresholds",
            []( const PyTrackingFit& f )
            {
                std::map< std::string, double > out;
                for ( const est::TrackingMeasurement& m : f.tracking().measured )
                {
                    out.try_emplace(
                        std::string{ est::tracking_kind_name( m.kind ) },
                        f.od.r().tracking_thresholds[static_cast< std::size_t >( m.kind )] );
                }
                return out;
            },
            "By kind, the normalised residual beyond which a measurement is edited; inf without editing." )
        .def(
            "__repr__",
            []( const PyTrackingFit& f )
            {
                std::string out = "TrackingFit(";
                for ( const auto& [name, s] : statistics( f ) )
                {
                    out += std::format(
                        "{}{}: {} of {} used, rms {:.3g}", out.ends_with( '(' ) ? "" : "; ", name,
                        s.measurements - s.edited, s.measurements, s.rms );
                }
                return out + ")";
            } );
}

// An ephemeris message's orbit in its universe, interpolated as it says.
struct HeldMessage
{
    HeldMessage( const UniverseArg& universe, tf::Oem oem )
        : message{ std::move( oem ) }
        , in{ universe_orbit( universe, message ) }
    {
    }

    tf::Oem message;
    UniverseOrbit in; // refers to the message

    [[nodiscard]] std::expected< lunorbit::Vec6d, lunorbit::Error > at( const Tdb& t ) const
    {
        const auto k = in.orbit.covering( t, 0 );
        if ( !k )
        {
            return std::unexpected{ lunorbit::Error{ .component = "od.simulate_tracking",
                                                     .message = std::format( "{} is outside the orbit", t ) } };
        }
        const auto x = in.orbit.itrf( *k, t );
        const auto turn = tf::itrf_to_icrf( in.model->earth_orientation(), t );
        if ( !x || !turn )
        {
            return std::unexpected{
                x ? lunorbit::Error{ .component = "od.simulate_tracking",
                                     .message =
                                         std::format( "no Earth orientation at {}: {}", t, describe( turn.error() ) ) }
                  : x.error()
            };
        }
        lunorbit::Vec6d out;
        out.head< 3 >() = turn->r * x->head< 3 >();
        out.tail< 3 >() = turn->r * x->tail< 3 >() + turn->r_dot * x->head< 3 >();
        return out;
    }
};

// What is simulated of whom: the stations' names, each once.
PyTracking named_stations( const std::vector< std::string >& stations )
{
    PyTracking out;
    for ( const std::string& name : stations )
    {
        const std::size_t before = out.stations.size();
        if ( out.number( name ) < before )
        {
            fail( std::format( "the station '{}' given twice", name ) );
        }
    }
    return out;
}

// An orbit in a model's dynamics from the Earth: as it is about it, or in the coordinates its stations see it in.
PyOrbitStates about_earth(
    est::StateAt at, const Tdb& start, const lunorbit::dynamics::Model& model, const UniverseArg& universe, bool seen )
{
    const auto from = geocentre_of( universe, model );
    if ( !from )
    {
        return { .at = std::move( at ), .start = start };
    }
    est::StateAt out;
    if ( seen )
    {
        out = from->seen( std::move( at ) );
    }
    else
    {
        out = [geocentre = *from, at = std::move( at )]( const Tdb& t )
        {
            const auto x = at( t );
            return x ? geocentre.about_earth( t, *x ) : x;
        };
    }
    return { .at = std::move( out ), .start = start, .about = { model.description().dynamics.center } };
}

// What may hide the spacecraft: the bodies named, or those its orbit is about, the Earth apart: a station's mask is
// its.
std::vector< est::Occulter > occulters(
    const UniverseArg& universe, const std::optional< std::vector< std::string > >& named, const PyOrbitStates& orbit )
{
    std::vector< est::Occulter > out;
    for ( const std::string& name : named ? *named : orbit.about )
    {
        const auto body = std::ranges::find( ( *universe ).bodies, name, &lunorbit::dynamics::UniverseBody::name );
        if ( body == ( *universe ).bodies.end() || body->naif_id != 399 )
        {
            out.push_back( unwrap( est::occulter( *universe, name, universe.kept ) ) );
        }
    }
    return out;
}

// The simulator on an orbit's states: lunorbit.od.simulate_tracking's natives.
void bind_simulator( nb::module_& od )
{
    od.def(
        "_orbit_states",
        []( const PyOdResult& o, const UniverseArg& universe, bool seen )
        {
            return about_earth(
                [o]( const Tdb& t ) { return o.r().arc.values( t ); }, o.r().arc.epochs.front(), *o.model, universe,
                seen );
        },
        "orbit"_a, "universe"_a, "seen"_a = false,
        "An estimate's; `seen`: in the coordinates of the Earth's stations, where it is about another body." );
    od.def(
        "_orbit_states",
        []( const PyPrediction& p, const UniverseArg& universe, bool seen )
        {
            return about_earth(
                [p]( const Tdb& t ) { return p.p().state( t ); }, p.p().t0, *p.od.model, universe, seen );
        },
        "orbit"_a, "universe"_a, "seen"_a = false, "A prediction's." );
    od.def(
        "_orbit_states",
        []( const tf::Oem& oem, const UniverseArg& universe )
        {
            const nb::gil_scoped_release release;
            const auto held = std::make_shared< const HeldMessage >( universe, oem );
            return PyOrbitStates{ .at = [held]( const Tdb& t ) { return held->at( t ); },
                                  .start = held->in.orbit.segments().front().start };
        },
        "orbit"_a, "universe"_a, "An ephemeris message's." );
    od.def(
        "_simulate_tracking",
        []( const PyOrbitStates& orbit, const UniverseArg& universe, const std::vector< std::string >& stations,
            const TdbEpochs& epochs, const std::map< std::string, double >& sigma, double count,
            const std::vector< PyBias >& biases, bool troposphere, bool station_tides,
            const std::optional< est::LaserLight >& light, const std::optional< std::vector< std::string > >& hidden_by,
            std::uint64_t seed )
        {
            const nb::gil_scoped_release release;
            const PyTracking named = named_stations( stations );
            est::TrackingNoise noise{ .sigma = {},
                                      .count = count,
                                      .troposphere = troposphere,
                                      .station_tides = station_tides,
                                      .light = light,
                                      .hidden_by = occulters( universe, hidden_by, orbit ) };
            if ( sigma.empty() )
            {
                fail( "`sigma` names no kind to measure: {'range': 5e-3}" );
            }
            noise.sigma = sigmas( sigma );
            const auto model = axes_model_of( universe );
            est::TideRaisersAt raisers;
            if ( station_tides && !epochs.epochs.empty() )
            {
                const auto [first, last] = std::ranges::minmax( epochs.epochs );
                raisers = unwrap( est::tide_raisers( *universe, std::max( first, orbit.start ), last, universe.kept ) );
            }
            est::Tracking campaign = unwrap(
                est::simulate_tracking(
                    placed_tracking( named, *universe ).stations, epochs.epochs, model->earth_orientation(),
                    orbit.start, orbit.at, noise, seed, raisers ) );
            for ( const est::TrackingBias& b : placed_biases( biases, named ) )
            {
                if ( !std::isfinite( b.value ) )
                {
                    fail( std::format( "the bias of '{}' is no number", named.stations[b.station] ) );
                }
                for ( est::TrackingMeasurement& m : campaign.measurements )
                {
                    m.value += m.station == b.station && m.kind == b.kind ? b.value : 0.0;
                }
            }
            return PyTracking{ .stations = stations, .measured = std::move( campaign.measurements ) };
        },
        "orbit"_a, "universe"_a, "stations"_a, "epochs"_a, nb::kw_only(), "sigma"_a, "count"_a, "biases"_a,
        "troposphere"_a, "station_tides"_a, "light"_a.none(), "hidden_by"_a.none(), "seed"_a,
        "What the stations measure of an orbit: see lunorbit.od.simulate_tracking." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_tracking( nb::module_& od )
{
    lunorbit_unity_id::bind_light( od );
    lunorbit_unity_id::bind_measurements( od );
    lunorbit_unity_id::bind_bias( od );
    lunorbit_unity_id::bind_fit( od );
    lunorbit_unity_id::bind_simulator( od );
}

} // namespace lunorbit_python
