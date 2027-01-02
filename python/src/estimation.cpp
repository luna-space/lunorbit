// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings of orbit determination from GNSS fixes (spec 0015, "Interface"), lunorbit.od's native area (spec
// 0042 section 4.5, part 3): SP3 files, fix sets, the simulator, the initial state from fixes, estimate() and its
// result with the prediction as a method, with arrays as NumPy arrays; each in a universe's dynamics, or in a built
// model in its place (lunorbit.model). Long calls release the GIL.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/fixes_file.hpp"
#include "lunorbit/estimation/host/geocentric.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/tide_raisers.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/host/sp3.hpp"

#include "common.hpp"
#include "tracking.hpp"
#include "universe.hpp"
#include "universe_model.hpp"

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

namespace dyn = lunorbit::dynamics;
namespace est = lunorbit::estimation;
namespace tf = lunorbit::time_frames;
using namespace nb::literals;

using Rows3 = Eigen::Matrix< double, Eigen::Dynamic, 3, Eigen::RowMajor >;
using Rows6 = Eigen::Matrix< double, Eigen::Dynamic, 6, Eigen::RowMajor >;
using Flags = Eigen::Array< bool, Eigen::Dynamic, 1 >;

[[noreturn]] void fail( std::string message )
{
    raise( lunorbit::Error{ .component = "estimation.python", .message = std::move( message ) } );
}

template< class V >
Rows3 rows( const std::vector< V >& v )
{
    Rows3 out( static_cast< Eigen::Index >( v.size() ), 3 );
    for ( std::size_t i = 0; i < v.size(); ++i )
    {
        out.row( static_cast< Eigen::Index >( i ) ) = v[i].transpose();
    }
    return out;
}

std::vector< lunorbit::Vec3d > vectors( const Rows3& m )
{
    std::vector< lunorbit::Vec3d > out;
    out.reserve( static_cast< std::size_t >( m.rows() ) );
    for ( Eigen::Index i = 0; i < m.rows(); ++i )
    {
        out.emplace_back( m.row( i ).transpose() );
    }
    return out;
}

tf::Duration seconds( double s )
{
    const auto d = tf::Duration::nearest( s );
    if ( !d )
    {
        fail( std::format( "{} s is out of range", s ) );
    }
    return *d;
}

// Many epochs: a sequence of them, or a grid read as its start and its seconds (epoch.hpp).
using TdbEpochs = EpochList< tf::TimeScale::TDB >;
using GpsEpochs = EpochList< tf::TimeScale::GPS >;

// A Model's Python object as a result's model: not owned, the binding keeps the object alive (keep_alive).
std::shared_ptr< const dyn::Model > borrowed( const dyn::Model& model )
{
    return std::shared_ptr< const dyn::Model >{ std::shared_ptr< const void >{}, &model };
}

// The simulator's noise from the Python keywords.
est::Noise noise_of(
    double sigma_r, double sigma_v, bool velocities, double outlier_fraction, double outlier_size,
    const std::optional< lunorbit::Vec3d >& antenna )
{
    return est::Noise{ .sigma_r = sigma_r,
                       .sigma_v = sigma_v,
                       .velocities = velocities,
                       .outlier_fraction = outlier_fraction,
                       .outlier_size = outlier_size,
                       .antenna = antenna.value_or( lunorbit::Vec3d::Zero() ) };
}

// The fixes of the Python keywords: positions (and velocities) n x 3, one epoch per row.
est::FixSet fix_set(
    std::vector< Gps > epochs, const Rows3& positions, const std::optional< Rows3 >& velocities, double sigma_r,
    double sigma_v )
{
    const auto n = static_cast< Eigen::Index >( epochs.size() );
    if ( positions.rows() != n || ( velocities && velocities->rows() != n ) )
    {
        fail(
            std::format(
                "{} epochs, {} positions and {} velocities", n, positions.rows(),
                velocities ? velocities->rows() : 0 ) );
    }
    return est::FixSet{ .epochs = std::move( epochs ),
                        .positions = vectors( positions ),
                        .velocities = velocities ? vectors( *velocities ) : std::vector< lunorbit::Vec3d >{},
                        .sigma_r = sigma_r,
                        .sigma_v = sigma_v };
}

// An estimated parameter given by name only: one value for the arc, nominal, without a priori.
using EstimatedItem = std::variant< est::Estimated, std::string >;

// The antenna's offset (spec 0015 (2a)): known components from `rtn` [km], the letters of `estimated` ("R", "T", "N")
// estimated with the a priori sigmas.
est::AntennaOffset antenna_offset(
    const std::optional< lunorbit::Vec3d >& rtn, const std::string& estimated,
    const std::optional< lunorbit::Vec3d >& sigma )
{
    est::AntennaOffset out{ .rtn = rtn.value_or( lunorbit::Vec3d::Zero() ),
                            .estimated = {},
                            .sigma = sigma.value_or( lunorbit::Vec3d::Zero() ) };
    for ( const char c : estimated )
    {
        const auto k = std::string_view{ "RTN" }.find( c );
        if ( k == std::string_view::npos )
        {
            fail( std::format( "estimate_antenna: '{}' is not one of R, T, N", c ) );
        }
        out.estimated[k] = true;
    }
    return out;
}

// What an orbit is fitted to: a receiver's fixes, stations' tracking, or a list of them.
using MeasurementsItem = std::variant< est::FixSet, PyTracking >;
using MeasurementsArg = std::variant< est::FixSet, PyTracking, std::vector< MeasurementsItem > >;

struct Measured
{
    est::FixSet fixes;
    PyTracking tracking;
};

Measured measured( const MeasurementsArg& given )
{
    std::vector< MeasurementsItem > items;
    if ( const auto* fixes = std::get_if< est::FixSet >( &given ) )
    {
        items.emplace_back( *fixes );
    }
    else if ( const auto* tracking = std::get_if< PyTracking >( &given ) )
    {
        items.emplace_back( *tracking );
    }
    else
    {
        items = std::get< std::vector< MeasurementsItem > >( given );
    }
    Measured out;
    bool receiver = false;
    for ( const MeasurementsItem& item : items )
    {
        if ( const auto* tracking = std::get_if< PyTracking >( &item ) )
        {
            out.tracking = joined( std::move( out.tracking ), *tracking );
            continue;
        }
        if ( receiver )
        {
            fail( "measurements: one FixSet, a receiver's fixes, and any number of Tracking" );
        }
        receiver = true;
        out.fixes = std::get< est::FixSet >( item );
    }
    return out;
}

// What of a problem comes from the stations' tracking, its places read in the universe.
struct Tracked
{
    est::Tracking tracking;
    std::vector< est::TrackingBias > biases;
    est::TideRaisersAt raisers;
    std::optional< est::Geocentre > geocentre; // where the dynamics' centre is not the Earth
};

Tracked tracked(
    const Measured& m, const std::vector< PyBias >& biases, bool troposphere, bool station_tides, const Tdb& start,
    const Tdb& end, const UniverseArg& universe, const dyn::Model& model )
{
    Tracked out{ .tracking = placed_tracking( m.tracking, *universe ),
                 .biases = placed_biases( biases, m.tracking ),
                 .raisers = {},
                 .geocentre = m.tracking.measured.empty() ? std::nullopt : geocentre_of( universe, model ) };
    out.tracking.troposphere = troposphere;
    out.tracking.station_tides = station_tides && !m.tracking.measured.empty(); // a receiver's fixes have no station
    if ( out.tracking.station_tides )
    {
        out.raisers = unwrap( est::tide_raisers( *universe, start, end, universe.kept ) );
    }
    return out;
}

est::OdProblem od_problem(
    const dyn::Model& model, const Tdb& t0, const Tdb& t1, const est::FixSet& fixes, Tracked stations,
    const std::optional< lunorbit::Vec6d >& x0, const std::optional< lunorbit::Vec6d >& x0_sigma,
    const std::optional< lunorbit::Mat6d >& x0_covariance, const std::vector< EstimatedItem >& estimated,
    const std::vector< Tdb >& boundaries, const std::vector< est::Manoeuvre >& manoeuvres,
    std::optional< double > segment_length, const est::AntennaOffset& antenna )
{
    if ( !boundaries.empty() && segment_length )
    {
        fail( "give boundaries or segment_length, not both" );
    }
    if ( !x0 && fixes.epochs.empty() && !stations.tracking.measurements.empty() )
    {
        fail( "tracking alone needs `x0`, a first state at the arc's start (fixes give one by themselves)" );
    }
    est::OdProblem p{ .model = &model,
                      .t0 = t0,
                      .t1 = t1,
                      .boundaries =
                          segment_length ? est::segment_boundaries( t0, t1, seconds( *segment_length ) ) : boundaries,
                      .x0 = x0 ? *x0 : unwrap( est::initial_state( model, fixes, t0 ) ),
                      .x0_sigma = x0_sigma.value_or( lunorbit::Vec6d::Zero() ),
                      .x0_covariance = x0_covariance,
                      .estimated = {},
                      .fixes = fixes,
                      .antenna = antenna,
                      .manoeuvres = manoeuvres,
                      .tracking = std::move( stations.tracking ),
                      .biases = std::move( stations.biases ),
                      .raisers = std::move( stations.raisers ),
                      .geocentric = {} };
    if ( stations.geocentre )
    {
        p.geocentric = [from = *stations.geocentre]( est::StateAt orbit ) { return from.seen( std::move( orbit ) ); };
    }
    for ( const auto& e : estimated )
    {
        p.estimated.push_back(
            std::holds_alternative< std::string >( e ) ? est::Estimated{ .name = std::get< std::string >( e ) }
                                                       : std::get< est::Estimated >( e ) );
    }
    return p;
}

// A span's end, an epoch or a duration from its start, as the engine's epoch.
[[nodiscard]] Tdb span_end( const PyEpoch& start, const GivenEnd& end )
{
    const auto at = end_from( start, end );
    if ( !at )
    {
        fail( at.error() );
    }
    return engine_epoch< tf::TimeScale::TDB >( *at );
}

// SP3 files, fix sets, the simulator, the initial state and segment boundaries into lunorbit.od's area; the model's
// rotation (itrf_to_icrf) into lunorbit.model (spec 0042 section 4.5, part 5).
void bind_fixes( nb::module_& model_area, nb::module_& od )
{
    // SP3-c and SP3-d files.
    nb::class_< tf::Sp3Satellite >( od, "Sp3Satellite", "The records of one satellite of an SP3 file." )
        .def_ro( "id", &tf::Sp3Satellite::id )
        .def_prop_ro(
            "epochs",
            []( const tf::Sp3Satellite& s )
            {
                std::vector< Gps > out;
                out.reserve( s.records.size() );
                for ( const auto& r : s.records )
                {
                    out.push_back( r.t );
                }
                return out;
            },
            "GPS epochs." )
        .def_prop_ro(
            "positions",
            []( const tf::Sp3Satellite& s )
            {
                std::vector< lunorbit::Vec3d > r;
                r.reserve( s.records.size() );
                for ( const auto& record : s.records )
                {
                    r.push_back( record.r );
                }
                return rows( r );
            },
            "Positions [km], one row per epoch." )
        .def_prop_ro(
            "velocities",
            []( const tf::Sp3Satellite& s ) -> std::optional< Rows3 >
            {
                const auto f = est::fixes_from_sp3( s, 0.0, 0.0 );
                return f.velocities.empty() ? std::nullopt : std::optional< Rows3 >{ rows( f.velocities ) };
            },
            "Velocities [km/s], one row per epoch; None unless every record has one." )
        .def(
            "fixes", &est::fixes_from_sp3, "sigma_r"_a, "sigma_v"_a = 0.0,
            "The records as fixes in ITRF (the file's frame taken as ITRF), with standard deviations [km, km/s]." );
    nb::class_< tf::Sp3File >( od, "Sp3File", "An SP3-c or SP3-d file: header fields and satellites." )
        .def_static(
            "load",
            []( const std::filesystem::path& path )
            {
                const nb::gil_scoped_release release;
                return unwrap( tf::read_sp3( path ) );
            },
            "path"_a, "An SP3-c or SP3-d file read (positions, velocities, GPS epochs)." )
        .def_ro( "version", &tf::Sp3File::version, "'c' or 'd'." )
        .def_ro( "velocities", &tf::Sp3File::velocities )
        .def_ro( "time_system", &tf::Sp3File::time_system, "Of the epochs in the file; the epochs here are GPS." )
        .def_ro( "frame", &tf::Sp3File::frame )
        .def_ro( "orbit_type", &tf::Sp3File::orbit_type )
        .def_ro( "agency", &tf::Sp3File::agency )
        .def_ro( "satellites", &tf::Sp3File::satellites )
        .def(
            "satellite",
            []( const tf::Sp3File& f, const std::string& id )
            {
                const auto* s = f.satellite( id );
                if ( s == nullptr )
                {
                    fail( std::format( "no satellite '{}' in the file", id ) );
                }
                return *s;
            },
            "id"_a );

    // Fixes.
    nb::class_< est::FixSet >(
        od, "FixSet",
        "The fixes of one receiver: GPS epochs, ITRF positions [km] and optionally velocities [km/s], one row per "
        "epoch, with standard deviations per axis." )
        .def(
            "__init__",
            []( est::FixSet* self, std::vector< Gps > epochs, const Rows3& positions,
                const std::optional< Rows3 >& velocities, double sigma_r, double sigma_v )
            { new ( self ) est::FixSet{ fix_set( std::move( epochs ), positions, velocities, sigma_r, sigma_v ) }; },
            "epochs"_a, "positions"_a, "velocities"_a = nb::none(), nb::kw_only(), "sigma_r"_a = 0.0,
            "sigma_v"_a = 0.0 )
        .def_ro( "epochs", &est::FixSet::epochs )
        .def_prop_ro( "positions", []( const est::FixSet& f ) { return rows( f.positions ); } )
        .def_prop_ro(
            "velocities", []( const est::FixSet& f ) -> std::optional< Rows3 >
            { return f.velocities.empty() ? std::nullopt : std::optional< Rows3 >{ rows( f.velocities ) }; } )
        .def_rw( "sigma_r", &est::FixSet::sigma_r, "Position standard deviation per axis [km]." )
        .def_rw( "sigma_v", &est::FixSet::sigma_v, "Velocity standard deviation per axis [km/s]." )
        .def( "__len__", []( const est::FixSet& f ) { return f.epochs.size(); } )
        .def(
            "seconds",
            []( const est::FixSet& f, const Gps& reference )
            {
                Eigen::VectorXd out( static_cast< Eigen::Index >( f.epochs.size() ) );
                for ( std::size_t i = 0; i < f.epochs.size(); ++i )
                {
                    out[static_cast< Eigen::Index >( i )] = ( f.epochs[i] - reference ).to_seconds();
                }
                return out;
            },
            "reference"_a, "The epochs as seconds after a GPS epoch." )
        .def( "within", &est::fixes_within, "start"_a, "end"_a, "The fixes whose epochs lie in [start, end]." )
        // The fixes file (spec 0018).
        .def_static(
            "load",
            []( const std::filesystem::path& path, double sigma_r, double sigma_v )
            {
                const nb::gil_scoped_release release;
                return unwrap( est::read_fixes_csv( path, sigma_r, sigma_v ) );
            },
            "path"_a, nb::kw_only(), "sigma_r"_a = 0.0, "sigma_v"_a = 0.0,
            "Fixes from a fixes file (comments, a header with epoch, x, y, z and optionally vx, vy, vz; epochs in "
            "GPS, UTC, TAI or TT; ITRF, km and km/s), with the given sigmas." )
        .def(
            "save",
            []( const est::FixSet& fixes, const std::filesystem::path& path )
            {
                const nb::gil_scoped_release release;
                if ( auto r = est::write_fixes_csv( path, fixes ); !r )
                {
                    raise( r.error() );
                }
            },
            "path"_a, "The fixes written as a fixes file, which load reads back." );
    od.def(
        "simulate_fixes",
        []( const UniverseArg& universe, const dyn::OrbitDescription& orbit, const Tdb& epoch, const GpsEpochs& epochs,
            const std::optional< std::string >& dynamics, const std::optional< std::string >& spacecraft,
            std::optional< double > mass, double sigma_r, double sigma_v, bool velocities, double outlier_fraction,
            double outlier_size, const std::optional< lunorbit::Vec3d >& antenna, std::uint64_t seed )
        {
            const UniverseModel in = universe_model( universe, dynamics, spacecraft, mass, "simulate_fixes" );
            // The orbit's state about the dynamics' centre in ICRF: a flight's start (spec 0042 (9)).
            const lunorbit::Vec6d x0 = unwrap(
                                           dyn::orbit_states(
                                               *universe, orbit, in.center, "icrf", in.dynamics,
                                               std::span< const Tdb >{ &epoch, 1 }, universe.kept ) )
                                           .front();
            return unwrap(
                est::simulate_fixes(
                    *in.model, epoch, x0, epochs.epochs,
                    noise_of( sigma_r, sigma_v, velocities, outlier_fraction, outlier_size, antenna ), seed ) );
        },
        "universe"_a, "orbit"_a, "epoch"_a, "epochs"_a, nb::kw_only(), "dynamics"_a = nb::none(),
        "spacecraft"_a = nb::none(), "mass"_a = nb::none(), "sigma_r"_a = 0.0, "sigma_v"_a = 0.0, "velocities"_a = true,
        "outlier_fraction"_a = 0.0, "outlier_size"_a = 0.0, "antenna"_a = nb::none(), "seed"_a = 0,
        nb::call_guard< nb::gil_scoped_release >(),
        "Navigation fixes in ITRF at `epochs` (a list or a grid, not before `epoch`) of an orbit flown from `epoch` "
        "in one of the universe's dynamics: `orbit` a Keplerian, Cartesian or asymptote orbit as "
        "propagate's; `dynamics` and `spacecraft` the universe's first where none is named; `mass` [kg] at `epoch`, "
        "needed where a term of the dynamics has one (drag, radiation pressure). The universe needs "
        "earth_orientation. Gaussian noise per axis (sigma_r [km], sigma_v [km/s]; no velocities with "
        "velocities=False) and optional outliers: a fraction of the fixes moved by outlier_size [km] in a random "
        "direction; `antenna`: the fixes' constant offset [km] in the orbit's RTN axes. Reproducible from the seed." );
    od.def(
        "simulate_fixes",
        []( const dyn::Model& model, const Tdb& epoch, const lunorbit::Vec6d& x0, const GpsEpochs& epochs,
            double sigma_r, double sigma_v, bool velocities, double outlier_fraction, double outlier_size,
            const std::optional< lunorbit::Vec3d >& antenna, std::uint64_t seed )
        {
            return unwrap(
                est::simulate_fixes(
                    model, epoch, x0, epochs.epochs,
                    noise_of( sigma_r, sigma_v, velocities, outlier_fraction, outlier_size, antenna ), seed ) );
        },
        "model"_a, "epoch"_a, "x0"_a, "epochs"_a, nb::kw_only(), "sigma_r"_a = 0.0, "sigma_v"_a = 0.0,
        "velocities"_a = true, "outlier_fraction"_a = 0.0, "outlier_size"_a = 0.0, "antenna"_a = nb::none(),
        "seed"_a = 0, nb::call_guard< nb::gil_scoped_release >(),
        "In a built model (lunorbit.model; Universe.model gives a universe's): the fixes of the state x0 (ICRF) at "
        "`epoch` "
        "propagated on the model, which needs earth_orientation." );
    const char* const initial_doc =
        "The state at `epoch` about the dynamics' centre in ICRF [km, km/s] from the fixes: a "
        "polynomial of degree at most `degree` fitted to the fixes within `window` seconds of the epoch, then the "
        "state alone fitted in the dynamics to the fixes of the `refine` seconds after it (0: the polynomial's "
        "state). `dynamics`, `spacecraft` and `mass` as estimate's.";
    od.def(
        "initial_state",
        []( const UniverseArg& universe, const est::FixSet& fixes, const Tdb& epoch,
            const std::optional< std::string >& dynamics, const std::optional< std::string >& spacecraft,
            std::optional< double > mass, int degree, double window, double refine )
        {
            const UniverseModel in = universe_model( universe, dynamics, spacecraft, mass, "initial_state" );
            return unwrap(
                est::initial_state(
                    *in.model, fixes, epoch,
                    { .degree = degree, .window = seconds( window ), .refine = seconds( refine ) } ) );
        },
        "universe"_a, "fixes"_a, "epoch"_a, nb::kw_only(), "dynamics"_a = nb::none(), "spacecraft"_a = nb::none(),
        "mass"_a = nb::none(), "degree"_a = 8, "window"_a = 600.0, "refine"_a = 1800.0,
        nb::call_guard< nb::gil_scoped_release >(), initial_doc );
    od.def(
        "initial_state",
        []( const dyn::Model& model, const est::FixSet& fixes, const Tdb& epoch, int degree, double window,
            double refine )
        {
            return unwrap(
                est::initial_state(
                    model, fixes, epoch,
                    { .degree = degree, .window = seconds( window ), .refine = seconds( refine ) } ) );
        },
        "model"_a, "fixes"_a, "epoch"_a, nb::kw_only(), "degree"_a = 8, "window"_a = 600.0, "refine"_a = 1800.0,
        nb::call_guard< nb::gil_scoped_release >(), "In a built model (lunorbit.model)." );
    model_area.def(
        "itrf_to_icrf",
        []( const dyn::Model& model, const Tdb& t )
        {
            const auto table = model.earth_orientation();
            if ( table.count == 0 )
            {
                fail( "the model has no earth_orientation" );
            }
            const auto rot = tf::itrf_to_icrf( table, t );
            if ( !rot )
            {
                fail( std::format( "no Earth orientation at {}: {}", t, describe( rot.error() ) ) );
            }
            return std::pair< lunorbit::Mat3d, lunorbit::Mat3d >{ rot->r, rot->r_dot };
        },
        "model"_a, "t"_a,
        "R and dR/dt [1/s] of the IERS 2010 rotation from ITRF to ICRF at t (the model's earth_orientation): r_icrf = "
        "R r_itrf, v_icrf = R v_itrf + dR/dt r_itrf." );
    od.def(
        "segment_boundaries", []( const Tdb& start, const Tdb& end, double length )
        { return est::segment_boundaries( start, end, seconds( length ) ); }, "start"_a, "end"_a, "length"_a,
        "An arc's segment boundaries every `length` seconds from `start`, strictly before `end` (estimate's "
        "`boundaries`; a last segment shorter than half the length joins the one before it)." );
}

// The impulses of an estimate, then those of its prediction.
std::vector< Tdb > impulse_epochs( const est::OdResult& od, std::span< const est::Manoeuvre > planned )
{
    std::vector< Tdb > out;
    out.reserve( od.manoeuvres.size() + planned.size() );
    for ( const est::ManoeuvreResult& m : od.manoeuvres )
    {
        out.push_back( m.epoch );
    }
    for ( const est::Manoeuvre& m : planned )
    {
        out.push_back( m.epoch );
    }
    return out;
}

// What an estimate is asked for and what it says of itself.
void bind_estimated( nb::module_& od )
{
    nb::class_< est::Estimated >(
        od, "Estimated",
        "A parameter of the dynamics to estimate: one value for the arc or one per segment, from `value` (default: "
        "nominal), "
        "with an a priori standard deviation `sigma` (0: none). With per_segment and a `step` [s], one value per "
        "step of that length from the arc's start, for the segments whose middle the step holds." )
        .def(
            "__init__",
            []( est::Estimated* self, std::string name, bool per_segment, std::optional< double > value, double sigma,
                double step )
            {
                new ( self ) est::Estimated{
                    .name = std::move( name ), .per_segment = per_segment, .value = value, .sigma = sigma, .step = step
                };
            },
            "name"_a, nb::kw_only(), "per_segment"_a = false, "value"_a = nb::none(), "sigma"_a = 0.0, "step"_a = 0.0 )
        .def_rw( "name", &est::Estimated::name )
        .def_rw( "per_segment", &est::Estimated::per_segment )
        .def_rw( "value", &est::Estimated::value )
        .def_rw( "sigma", &est::Estimated::sigma )
        .def_rw( "step", &est::Estimated::step )
        .def(
            "__repr__",
            []( const est::Estimated& e )
            {
                return std::format(
                    "Estimated('{}', per_segment={}, value={}, sigma={})", e.name, e.per_segment ? "True" : "False",
                    e.value ? std::format( "{}", *e.value ) : "None", e.sigma );
            } );
    nb::class_< est::Manoeuvre >(
        od, "Manoeuvre",
        "An impulsive manoeuvre at a TDB epoch inside the arc: delta_v in the orbit's RTN axes [km/s], applied as "
        "given (estimated=False) or estimated from it as the initial and a priori value, with a priori sigmas (0: "
        "none). Its mass change: delta_mass [kg], negative, the propellant spent as reported, or specific_impulse "
        "[s], with which the rocket equation gives it from the burn's own delta_v; neither: the mass stays." )
        .def(
            "__init__",
            []( est::Manoeuvre* self, const Tdb& epoch, const std::optional< lunorbit::Vec3d >& delta_v,
                const std::optional< lunorbit::Vec3d >& sigma, bool estimated, double delta_mass,
                double specific_impulse )
            {
                new ( self ) est::Manoeuvre{ .epoch = epoch,
                                             .delta_v = delta_v.value_or( lunorbit::Vec3d::Zero() ),
                                             .sigma = sigma.value_or( lunorbit::Vec3d::Zero() ),
                                             .estimated = estimated,
                                             .delta_mass = delta_mass,
                                             .specific_impulse = specific_impulse };
            },
            "epoch"_a, nb::kw_only(), "delta_v"_a = nb::none(), "sigma"_a = nb::none(), "estimated"_a = true,
            "delta_mass"_a = 0.0, "specific_impulse"_a = 0.0 )
        .def_ro( "epoch", &est::Manoeuvre::epoch )
        .def_ro( "delta_v", &est::Manoeuvre::delta_v )
        .def_ro( "sigma", &est::Manoeuvre::sigma )
        .def_ro( "estimated", &est::Manoeuvre::estimated )
        .def_ro( "delta_mass", &est::Manoeuvre::delta_mass, "kg, negative; 0: none." )
        .def_ro( "specific_impulse", &est::Manoeuvre::specific_impulse, "s; 0: none." );
    nb::class_< est::ManoeuvreResult >( od, "ManoeuvreResult", "A manoeuvre as estimated or applied." )
        .def_ro( "epoch", &est::ManoeuvreResult::epoch )
        .def_ro( "delta_v", &est::ManoeuvreResult::delta_v, "RTN [km/s]." )
        .def_ro( "sigma", &est::ManoeuvreResult::sigma, "Formal, per component [km/s]; 0 when applied as given." )
        .def_ro( "significance", &est::ManoeuvreResult::significance, "|delta_v| / sigma per component." )
        .def_ro( "estimated", &est::ManoeuvreResult::estimated )
        .def_ro(
            "delta_mass", &est::ManoeuvreResult::delta_mass,
            "The mass change of the burn [kg]; 0 where the arc models none." )
        .def_ro(
            "mass", &est::ManoeuvreResult::mass, "The mass after the burn [kg]; 0 where the arc models no change." );
    nb::class_< est::SegmentStatistics >(
        od, "SegmentStatistics", "The position residuals of the fixes used in one segment, in RTN [km]." )
        .def_ro( "start", &est::SegmentStatistics::start )
        .def_ro( "end", &est::SegmentStatistics::end )
        .def_ro( "fixes", &est::SegmentStatistics::fixes )
        .def_ro( "residual_rms_rtn", &est::SegmentStatistics::residual_rms_rtn )
        .def_ro( "residual_mean_rtn", &est::SegmentStatistics::residual_mean_rtn );
    nb::class_< est::Iteration >( od, "Iteration", "One Gauss-Newton iteration." )
        .def_ro( "rms", &est::Iteration::rms, "Weighted RMS of the measurements used at its linearisation point." )
        .def_ro(
            "edited", &est::Iteration::edited, "Fixes and tracking measurements edited at its linearisation point." )
        .def_ro( "step", &est::Iteration::step, "Its largest step in formal standard deviations." );
}

// The result with its prediction.
void bind_result( nb::module_& od )
{
    nb::class_< PyOdResult >(
        od, "OdResult",
        "The result of estimate(): the estimate, its covariance and residuals, the fitted orbit, and its prediction "
        "(predict). It holds the model it was made in." )
        .def_prop_ro(
            "columns", []( const PyOdResult& o ) { return o.r().columns; }, "The names of the columns of q." )
        .def_prop_ro( "q", []( const PyOdResult& o ) { return o.r().q; } )
        .def_prop_ro(
            "start", []( const PyOdResult& o ) { return o.r().arc.epochs.front(); }, "The arc's start." )
        .def_prop_ro(
            "end", []( const PyOdResult& o ) { return o.r().arc.epochs.back(); }, "The arc's end." )
        .def_prop_ro(
            "x0", []( const PyOdResult& o ) { return o.r().x0; },
            "The estimated state at the arc's start, about the dynamics' centre in ICRF [km, km/s]." )
        .def_prop_ro(
            "antenna", []( const PyOdResult& o ) { return o.r().antenna; },
            "The fixes' offset in the orbit's RTN axes [km]: estimated, or the known one." )
        .def_prop_ro(
            "parameters",
            []( const PyOdResult& o )
            {
                std::map< std::string, Eigen::VectorXd > out;
                for ( const auto& [name, values] : o.r().parameters )
                {
                    out[name] = Eigen::Map< const Eigen::VectorXd >(
                        values.data(), static_cast< Eigen::Index >( values.size() ) );
                }
                return out;
            },
            "Estimated parameters by name: one value, or one per segment, or one per step of its own." )
        .def_prop_ro(
            "steps", []( const PyOdResult& o ) { return o.r().steps; },
            "For each parameter with steps of its own: the number of its value in each segment." )
        .def_prop_ro(
            "covariance", []( const PyOdResult& o ) { return o.r().covariance; }, "Formal covariance of q." )
        .def_prop_ro(
            "sigma", []( const PyOdResult& o ) { return Eigen::VectorXd{ o.r().covariance.diagonal().cwiseSqrt() }; },
            "Formal standard deviations of q." )
        .def_prop_ro(
            "correlations",
            []( const PyOdResult& o )
            {
                const Eigen::VectorXd s = o.r().covariance.diagonal().cwiseSqrt().cwiseInverse();
                return Eigen::MatrixXd{ s.asDiagonal() * o.r().covariance * s.asDiagonal() };
            } )
        .def_prop_ro(
            "residuals",
            []( const PyOdResult& o )
            {
                Rows6 out( static_cast< Eigen::Index >( o.r().residuals.size() ), 6 );
                for ( std::size_t i = 0; i < o.r().residuals.size(); ++i )
                {
                    out.row( static_cast< Eigen::Index >( i ) ) = o.r().residuals[i].transpose();
                }
                return out;
            },
            "Per fix, observed minus computed in ITRF [km, km/s]; velocities 0 when not fitted." )
        .def_prop_ro(
            "residuals_rtn", []( const PyOdResult& o ) { return rows( o.r().residuals_rtn ); },
            "The position residuals in radial, along-track and cross-track axes of the estimated orbit [km]." )
        .def_prop_ro(
            "used",
            []( const PyOdResult& o )
            {
                Flags out( static_cast< Eigen::Index >( o.r().used.size() ) );
                for ( std::size_t i = 0; i < o.r().used.size(); ++i )
                {
                    out[static_cast< Eigen::Index >( i )] = o.r().used[i];
                }
                return out;
            },
            "Per fix: False when edited." )
        .def_prop_ro(
            "tracking", []( const PyOdResult& o ) -> std::optional< PyTrackingFit >
            { return o.tracking ? std::optional{ PyTrackingFit{ .od = o } } : std::nullopt; },
            "What is left of the stations' tracking: its residuals, by measurement and by station and kind; None "
            "where the orbit was fitted to fixes alone." )
        .def_prop_ro(
            "biases",
            []( const PyOdResult& o )
            {
                std::map< std::string, est::TrackingBiasResult > out;
                for ( const est::TrackingBiasResult& b : o.r().biases )
                {
                    out[std::format( "{}.{}", b.station, est::tracking_kind_name( b.kind ) )] = b;
                }
                return out;
            },
            "The tracking's biases by station and kind, 'kiruna.range': estimated, or as given." )
        .def_prop_ro(
            "edited", []( const PyOdResult& o ) { return o.r().edited; },
            "How many fixes and tracking measurements were edited." )
        .def_prop_ro(
            "edit_threshold", []( const PyOdResult& o ) { return o.r().edit_threshold; },
            "Of the normalised residual; inf without editing." )
        .def_prop_ro(
            "rms", []( const PyOdResult& o ) { return o.r().rms; },
            "Weighted RMS of the fitted components (1: as their sigma)." )
        .def_prop_ro( "variance_factor", []( const PyOdResult& o ) { return o.r().variance_factor; } )
        .def_prop_ro( "measurements", []( const PyOdResult& o ) { return o.r().measurements; } )
        .def_prop_ro( "iterations", []( const PyOdResult& o ) { return o.r().iterations; } )
        .def_prop_ro(
            "converged", []( const PyOdResult& o ) { return o.r().converged; },
            "Whether the iteration converged; false: the last of max_iterations." )
        .def_prop_ro( "history", []( const PyOdResult& o ) { return o.r().history; } )
        .def_prop_ro(
            "boundaries", []( const PyOdResult& o ) { return o.r().boundaries; },
            "The segment boundaries as used (TDB), the manoeuvres' epochs merged in." )
        .def_prop_ro(
            "manoeuvres", []( const PyOdResult& o ) { return o.r().manoeuvres; }, "The manoeuvres." )
        .def_prop_ro(
            "segments", []( const PyOdResult& o ) { return o.r().segments; },
            "Per segment, the position residuals of the fixes used." )
        .def(
            "state", []( const PyOdResult& o, const Tdb& epoch ) { return unwrap( o.r().arc.values( epoch ) ); },
            "epoch"_a,
            "The estimated orbit's state at an epoch of the arc, about the dynamics' centre in ICRF [km, km/s]; a "
            "list or a grid of epochs gives a row an epoch." )
        .def(
            "state",
            []( const PyOdResult& o, const TdbEpochs& epochs )
            {
                Rows6 out( static_cast< Eigen::Index >( epochs.epochs.size() ), 6 );
                for ( std::size_t i = 0; i < epochs.epochs.size(); ++i )
                {
                    out.row( static_cast< Eigen::Index >( i ) ) =
                        unwrap( o.r().arc.values( epochs.epochs[i] ) ).transpose();
                }
                return out;
            },
            "epoch"_a )
        .def(
            "predict",
            []( const PyOdResult& o, const GivenEnd& until, const std::optional< GivenEpoch >& start,
                const std::map< std::string, double >& values, const std::map< std::string, double >& consider,
                const std::map< std::string, double >& consider_relative, double mean_hours, double covariance_scale,
                const std::string& method, std::optional< double > step, int order, std::optional< double > rtol,
                std::optional< double > atol, std::optional< double > max_step )
            {
                const auto mean_over = tf::Duration::nearest( mean_hours * 3600.0 );
                if ( !mean_over )
                {
                    fail( std::format( "mean_hours {}", mean_hours ) );
                }
                // A duration counts from the start, the engine's default the arc's end, in the scale it was given in.
                const Tdb last = o.r().arc.epochs.empty() ? Tdb{} : o.r().arc.epochs.back();
                const PyEpoch from = start ? start->epoch : in_scale( python_epoch( last ), o.scale );
                const est::PredictionSettings s{
                    .from = start ? std::optional{ engine_epoch< tf::TimeScale::TDB >( start->epoch ) } : std::nullopt,
                    .to = span_end( from, until ),
                    .values = values,
                    .mean_over = *mean_over,
                    .consider = consider,
                    .consider_relative = consider_relative,
                    .covariance_scale = covariance_scale,
                    .integrator = integrator( method, rtol, atol, step, order, max_step )
                };
                // The engine's prediction points at the result and its model: held with it.
                return PyPrediction{ .od = o,
                                     .prediction = std::make_shared< const est::Prediction >(
                                         unwrap( est::predict( *o.model, o.r(), s ) ) ) };
            },
            "until"_a, nb::kw_only(), "start"_a = nb::none(), "values"_a = std::map< std::string, double >{},
            "consider"_a = std::map< std::string, double >{}, "consider_relative"_a = std::map< std::string, double >{},
            "mean_hours"_a = 6.0, "covariance_scale"_a = 1.0, "method"_a = "dop853", "step"_a = nb::none(),
            "order"_a = 10, "rtol"_a = nb::none(), "atol"_a = nb::none(), "max_step"_a = nb::none(),
            nb::keep_alive< 0, 1 >(), nb::call_guard< nb::gil_scoped_release >(),
            "The estimated orbit predicted from `start` (default: the arc's end) to `until`, an epoch or a duration "
            "from there (seconds, or a text with its unit: '6 h'), in the dynamics it was estimated in: parameters in "
            "`values` as given, the others from the estimate (one per segment: the mean over the segments of the last "
            "`mean_hours` before `start`) or nominal; `consider`: standard deviations of consider parameters by name, "
            "`consider_relative`: as shares of their predicted values; the estimate's covariance scaled by "
            "`covariance_scale` squared. method, step, order, rtol, atol and max_step as estimate's." );
    // Where an estimate's or a prediction's velocity jumps (lunorbit.products samples them as messages): the impulses
    // of the arc, and those planned after it.
    od.def(
        "_impulse_epochs", []( const PyOdResult& o ) { return impulse_epochs( o.r(), {} ); }, "orbit"_a,
        "The epochs of the orbit's impulses, in order." );
    od.def(
        "_impulse_epochs", []( const PyPrediction& p ) { return impulse_epochs( p.od.r(), p.p().manoeuvres ); },
        "orbit"_a );
}

void bind_estimate( nb::module_& od )
{
    // The estimate's options after the arc and the fixes, the same in a universe's dynamics and in a built model.
    const auto fitted =
        []( std::shared_ptr< const dyn::Model > model, const GivenEpoch& from, const GivenEnd& to,
            const Measured& measurements, Tracked stations, const std::optional< lunorbit::Vec6d >& x0,
            const std::optional< lunorbit::Vec6d >& x0_sigma, const std::optional< lunorbit::Mat6d >& x0_covariance,
            const std::vector< EstimatedItem >& estimated, const std::vector< Tdb >& boundaries,
            const std::vector< est::Manoeuvre >& manoeuvres, std::optional< double > segment_length,
            bool use_velocities, double edit, int max_iterations, double epsilon, const std::string& method,
            std::optional< double > step, int order, std::optional< double > rtol, std::optional< double > atol,
            std::optional< double > max_step, const std::optional< lunorbit::Vec3d >& antenna,
            const std::string& estimate_antenna, const std::optional< lunorbit::Vec3d >& antenna_sigma,
            int edit_iterations, double edit_cap )
    {
        const Tdb t0 = engine_epoch< tf::TimeScale::TDB >( from.epoch );
        const Tdb t1 = span_end( from.epoch, to );
        const est::OdProblem problem = od_problem(
            *model, t0, t1, measurements.fixes, std::move( stations ), x0, x0_sigma, x0_covariance, estimated,
            boundaries, manoeuvres, segment_length, antenna_offset( antenna, estimate_antenna, antenna_sigma ) );
        const est::OdSettings settings{ .integrator = integrator( method, rtol, atol, step, order, max_step ),
                                        .max_iterations = max_iterations,
                                        .epsilon = epsilon,
                                        .use_velocities = use_velocities,
                                        .edit = edit,
                                        .edit_iterations = edit_iterations,
                                        .edit_cap = edit_cap };
        auto result = std::make_shared< const est::OdResult >( unwrap( est::estimate( problem, settings ) ) );
        return PyOdResult{ .model = std::move( model ),
                           .result = std::move( result ),
                           .tracking = measurements.tracking.measured.empty()
                                           ? nullptr
                                           : std::make_shared< const PyTracking >( measurements.tracking ),
                           .scale = std::holds_alternative< PyEpoch >( to.given )
                                        ? std::get< PyEpoch >( to.given ).scale
                                        : from.epoch.scale };
    };
    // estimate( FIRST..., *, [the universe's options,] the options ): `leading` the positional names, the keyword
    // marker and what the overload has of its own.
    const auto define = [&od]( auto&& function, const char* doc, const auto&... leading )
    {
        od.def(
            "estimate", std::forward< decltype( function ) >( function ), leading..., "x0"_a = nb::none(),
            "x0_sigma"_a = nb::none(), "x0_covariance"_a = nb::none(), "estimated"_a = std::vector< EstimatedItem >{},
            "boundaries"_a = std::vector< Tdb >{}, "manoeuvres"_a = std::vector< est::Manoeuvre >{},
            "segment_length"_a = nb::none(), "use_velocities"_a = false, "edit"_a = 4.0, "max_iterations"_a = 20,
            "epsilon"_a = 1e-2, "method"_a = "dop853", "step"_a = nb::none(), "order"_a = 10, "rtol"_a = nb::none(),
            "atol"_a = nb::none(), "max_step"_a = nb::none(), "antenna"_a = nb::none(), "estimate_antenna"_a = "",
            "antenna_sigma"_a = nb::none(), "edit_iterations"_a = 3, "edit_cap"_a = 0.1,
            nb::call_guard< nb::gil_scoped_release >(), doc );
    };
    define(
        [fitted](
            const UniverseArg& universe, const GivenEpoch& start, const GivenEnd& end,
            const MeasurementsArg& measurements, const std::optional< std::string >& dynamics,
            const std::optional< std::string >& spacecraft, std::optional< double > mass,
            const std::vector< PyBias >& biases, bool troposphere, bool station_tides,
            const std::optional< lunorbit::Vec6d >& x0, const std::optional< lunorbit::Vec6d >& x0_sigma,
            const std::optional< lunorbit::Mat6d >& x0_covariance, const std::vector< EstimatedItem >& estimated,
            const std::vector< Tdb >& boundaries, const std::vector< est::Manoeuvre >& manoeuvres,
            std::optional< double > segment_length, bool use_velocities, double edit, int max_iterations,
            double epsilon, const std::string& method, std::optional< double > step, int order,
            std::optional< double > rtol, std::optional< double > atol, std::optional< double > max_step,
            const std::optional< lunorbit::Vec3d >& antenna, const std::string& estimate_antenna,
            const std::optional< lunorbit::Vec3d >& antenna_sigma, int edit_iterations, double edit_cap )
        {
            const Measured given = measured( measurements );
            const auto model = universe_model( universe, dynamics, spacecraft, mass, "estimate" ).model;
            return fitted(
                model, start, end, given,
                tracked(
                    given, biases, troposphere, station_tides, engine_epoch< tf::TimeScale::TDB >( start.epoch ),
                    span_end( start.epoch, end ), universe, *model ),
                x0, x0_sigma, x0_covariance, estimated, boundaries, manoeuvres, segment_length, use_velocities, edit,
                max_iterations, epsilon, method, step, order, rtol, atol, max_step, antenna, estimate_antenna,
                antenna_sigma, edit_iterations, edit_cap );
        },
        "Batch least-squares orbit determination over [start, end] in one of the universe's dynamics, `end` an epoch "
        "or a duration from `start` (seconds, or a text with its unit: '12 h'), from `measurements`: a receiver's "
        "fixes (FixSet), ground stations' tracking (Tracking), or a list of them. `dynamics` and "
        "`spacecraft` the universe's first where none is named, `mass` [kg] at `start`, needed where a term of the "
        "dynamics has one (drag, radiation pressure); the model is the one a flight of the universe flies in, and the "
        "universe needs earth_orientation. Estimated: x0, the state at `start` about the dynamics' centre in ICRF "
        "(default: from the fixes, initial_state; tracking alone needs it given), and the `estimated` parameters of "
        "the dynamics (names or Estimated; `mass` where a term has one), in segments split at `boundaries` or every "
        "`segment_length` seconds "
        "(x0_sigma: diagonal a priori sigmas, or x0_covariance: a full 6x6 a priori covariance); positions only "
        "unless use_velocities; fixes edited beyond `edit` times the median-scaled normalised residual (0: no "
        "editing), decided in the first `edit_iterations` linearisations after the first and then frozen, at most "
        "`edit_cap` of them; a tracking's by kind, decided again at the orbit found, up to three times, each with "
        "iterations of its own. From a first state far off tracking corrects the state alone until it is near, and a "
        "step that raises the residuals is halved. After "
        "max_iterations the last iterate is the result with `converged` false. method "
        "('dop853' or 'stormer_cowell'), step, order, rtol and atol: the integrator. `antenna`: the fixes' offset "
        "from the centre of mass in the orbit's RTN axes [km], known; the letters of `estimate_antenna` (\"RN\": "
        "radial and cross-track) estimated from it, with `antenna_sigma` as a priori sigmas (the along-track "
        "component is barely observable: known, or with a sigma). `manoeuvres`: impulsive manoeuvres (Manoeuvre) at "
        "epochs inside the arc, applied as given or estimated. `biases`: the tracking's (Bias), by station and kind, "
        "applied as given or estimated. `troposphere`: the tracking is as the antennas measured it, the air's delay "
        "and bending in it, and both are modelled by the climate of each station's place and day; False: they were "
        "taken "
        "off it. `station_tides`: the stations move with the solid tide the Moon and the Sun raise, up to 0.4 m; the "
        "universe needs both and their ephemerides. The tracking is edited by kind, each with its own median.",
        "universe"_a, "start"_a, "end"_a, "measurements"_a, nb::kw_only(), "dynamics"_a = nb::none(),
        "spacecraft"_a = nb::none(), "mass"_a = nb::none(), "biases"_a = std::vector< PyBias >{},
        "troposphere"_a = false, "station_tides"_a = false );
    define(
        [fitted](
            const dyn::Model& model, const GivenEpoch& start, const GivenEnd& end, const MeasurementsArg& measurements,
            const std::optional< lunorbit::Vec6d >& x0, const std::optional< lunorbit::Vec6d >& x0_sigma,
            const std::optional< lunorbit::Mat6d >& x0_covariance, const std::vector< EstimatedItem >& estimated,
            const std::vector< Tdb >& boundaries, const std::vector< est::Manoeuvre >& manoeuvres,
            std::optional< double > segment_length, bool use_velocities, double edit, int max_iterations,
            double epsilon, const std::string& method, std::optional< double > step, int order,
            std::optional< double > rtol, std::optional< double > atol, std::optional< double > max_step,
            const std::optional< lunorbit::Vec3d >& antenna, const std::string& estimate_antenna,
            const std::optional< lunorbit::Vec3d >& antenna_sigma, int edit_iterations, double edit_cap )
        {
            const Measured given = measured( measurements );
            if ( !given.tracking.measured.empty() )
            {
                fail( "tracking needs the universe its stations are in: give it in the model's place" );
            }
            return fitted(
                borrowed( model ), start, end, given, {}, x0, x0_sigma, x0_covariance, estimated, boundaries,
                manoeuvres, segment_length, use_velocities, edit, max_iterations, epsilon, method, step, order, rtol,
                atol, max_step, antenna, estimate_antenna, antenna_sigma, edit_iterations, edit_cap );
        },
        "In a built model (lunorbit.model): the estimated parameters are the model's.", "model"_a, "start"_a, "end"_a,
        "measurements"_a, nb::keep_alive< 0, 1 >(), nb::kw_only() );
}

// Estimated parameters, the result with its prediction, and estimate(), into lunorbit.od's area.
void bind_od( nb::module_& od )
{
    bind_estimated( od );
    bind_result( od );
    bind_estimate( od );
}

} // namespace

void bind_estimation( nb::module_& model_area, nb::module_& od )
{
    bind_fixes( model_area, od );
    bind_od( od );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_estimation( nb::module_& model_area, nb::module_& od )
{
    lunorbit_unity_id::bind_estimation( model_area, od );
}

} // namespace lunorbit_python
