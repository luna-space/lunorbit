// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// One OD run from its description (spec 0018, "run"), tier H: the model and the fixes loaded, the estimate (spec
// 0015), the prediction (spec 0017), and the products written: the result document, the residuals table and the OEM.
//
//   const auto description = estimation::read_run( yaml, "run.yaml" ).value();
//   const auto result = estimation::run( description, { .base_directory = "." } ).value();
//   result.document.statistics.rms, result.od->q, result.prediction ...
//   // or, located errors included: estimation::run_file( "run.yaml" )
//   // or, with the stage of a failure and its error document: estimation::run_file_reporting( "run.yaml" )
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/fixes_file.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/products.hpp"
#include "lunorbit/estimation/host/run_config.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/host/sha256.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/host/oem.hpp"
#include "lunorbit/time_frames/host/sp3.hpp"

// The build defines the project's version for the targets that write documents (python/CMakeLists.txt, the tests).
#ifndef LUNORBIT_VERSION
#define LUNORBIT_VERSION "0.0.0" // NOLINT(cppcoreguidelines-macro-usage)
#endif

namespace lunorbit::estimation
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct RunOptions
{
    std::filesystem::path base_directory{};                      // relative paths of the description resolve against it
    std::filesystem::path run_file{};                            // listed in the document's inputs when given
    std::optional< std::filesystem::path > products_directory{}; // overrides the description's
};

// What a run leaves: the document as written, and behind it the model, the OD result and the prediction (the
// result and the prediction refer to the model and to each other, so they live at fixed addresses).
struct RunResult
{
    RunDocument document{};
    std::unique_ptr< dynamics::Model > model{};
    std::unique_ptr< OdResult > od{};
    std::optional< Prediction > prediction{};
};
// Where a run stopped (spec 0018, "The stage"), in the order of the run.
enum class RunStage : std::uint8_t
{
    Description,
    Model,
    Fixes,
    Previous,
    Estimation,
    Prediction,
    Products,
};

[[nodiscard]] constexpr std::string_view to_string( RunStage stage ) noexcept
{
    switch ( stage )
    {
    case RunStage::Description:
        return "description";
    case RunStage::Model:
        return "model";
    case RunStage::Fixes:
        return "fixes";
    case RunStage::Previous:
        return "previous";
    case RunStage::Estimation:
        return "estimation";
    case RunStage::Prediction:
        return "prediction";
    case RunStage::Products:
        return "products";
    }
    return "description";
}

// A failed run: the stage at which it stopped, the error, and the error document if one was written.
struct RunFailure
{
    RunStage stage{ RunStage::Description };
    Error error{};
    std::filesystem::path document{};
};
// NOLINTEND(readability-redundant-member-init)

// The current UTC time to the second.
[[nodiscard]] inline time_frames::DateTime utc_now()
{
    using namespace std::chrono;
    const auto now = floor< seconds >( system_clock::now() );
    const auto day = floor< days >( now );
    const year_month_day ymd{ day };
    const hh_mm_ss hms{ now - day };
    return { .date = { .year = static_cast< int >( ymd.year() ),
                       .month = static_cast< std::int32_t >( static_cast< unsigned >( ymd.month() ) ),
                       .day = static_cast< std::int32_t >( static_cast< unsigned >( ymd.day() ) ) },
             .time = { .hour = static_cast< std::int32_t >( hms.hours().count() ),
                       .minute = static_cast< std::int32_t >( hms.minutes().count() ),
                       .second = static_cast< std::int32_t >( hms.seconds().count() ) } };
}

namespace detail::run_impl
{

using time_frames::Duration;

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = "estimation.run", .message = std::move( message ), .path = std::move( path ) };
}

[[nodiscard]] inline std::filesystem::path resolve( const std::filesystem::path& p, const std::filesystem::path& base )
{
    return ( p.is_absolute() || base.empty() ? p : base / p ).lexically_normal();
}

[[nodiscard]] inline std::expected< Duration, Error > duration( double seconds, std::string path )
{
    const auto d = Duration::nearest( seconds );
    if ( !d || !( seconds >= 0.0 ) )
    {
        return std::unexpected{ error( std::move( path ), std::format( "{} s is not a valid duration", seconds ) ) };
    }
    return *d;
}

[[nodiscard]] inline std::expected< InputRecord, Error > input(
    std::string role, const std::filesystem::path& path, const std::filesystem::path& base )
{
    std::filesystem::path full = resolve( path, base );
    auto hex = sha256_file( full );
    if ( !hex )
    {
        return std::unexpected{ hex.error() };
    }
    return InputRecord{ .role = std::move( role ), .path = std::move( full ), .sha256 = std::move( *hex ) };
}

// The data files a model description names, with their roles.
[[nodiscard]] inline std::vector< std::pair< std::string, std::filesystem::path > > data_files(
    const dynamics::ModelDescription& d )
{
    std::vector< std::pair< std::string, std::filesystem::path > > out;
    out.reserve( d.ephemerides.size() + 6 );
    for ( const auto& e : d.ephemerides )
    {
        out.emplace_back( "ephemeris", e );
    }
    if ( d.earth_orientation )
    {
        for ( const auto& p : d.earth_orientation->precession_nutation )
        {
            out.emplace_back( "precession_nutation", p );
        }
        out.emplace_back( "eop", d.earth_orientation->eop );
    }
    for ( const auto& force : d.dynamics.forces )
    {
        if ( const auto* f = std::get_if< dynamics::SphericalHarmonics >( &force ) )
        {
            out.emplace_back( "field", f->field );
        }
        else if ( const auto* drag = std::get_if< dynamics::Drag >( &force ) )
        {
            if ( const auto* n = std::get_if< dynamics::Nrlmsise00Atmosphere >( &drag->atmosphere ) )
            {
                out.emplace_back( "space_weather", n->space_weather );
            }
        }
    }
    return out;
}

// The model and its data files (for the document's inputs), the model's relative paths against its own directory.
struct LoadedModel
{
    std::unique_ptr< dynamics::Model > model;
    std::vector< InputRecord > inputs;
};

// The span a model without one takes from the run (spec 0018, "The run description"): two days before the arc (the
// space weather's 57 hours of ap, the EOP's day) to a day after the prediction's end, or the arc's.
[[nodiscard]] inline dynamics::SpanDescription run_span( const RunDescription& d, Tdb t0, Tdb t1 )
{
    Tdb end = t1;
    if ( d.prediction && d.prediction->duration > 0.0 )
    {
        const Tdb from = d.prediction->from ? tdb_of( *d.prediction->from ) : t1;
        end = std::max( end, from + Duration::from_seconds( static_cast< std::int64_t >( d.prediction->duration ) ) );
    }
    return { .start = t0 - Duration::from_days( 2 ), .end = end + Duration::from_days( 1 ) };
}

// Spec 0027, "The model's thrust terms": the parameter of a finite burn's thrust component in its frame.
[[nodiscard]] inline std::string thrust_parameter( std::string_view thruster, bool inertial, std::size_t c )
{
    const std::string_view axes = inertial ? "xyz" : "RTN";
    return std::format( "thrust.{}.{}", thruster, axes[c] );
}

// Spec 0027, "The model's thrust terms": for the run's finite burns, a thrust term for each thruster and frame they
// use, its three parameters "thrust.<thruster>.<R|T|N>" (or x|y|z) at zero, and the spacecraft's mass as the
// parameter "mass" where the spacecraft names none. A finite burn needs the model's spacecraft block and its thruster.
// The thrusters and frames (true: ICRF) of the run's finite burns, each once; each burn's thruster the spacecraft's.
[[nodiscard]] inline std::expected< std::vector< std::pair< std::string, bool > >, Error > burn_thrusters(
    const dynamics::ModelDescription& model, const RunDescription& d )
{
    std::vector< std::pair< std::string, bool > > used;
    for ( std::size_t k = 0; k < d.manoeuvres.size(); ++k )
    {
        const ManoeuvreDescription& m = d.manoeuvres[k];
        if ( m.duration == 0.0 )
        {
            continue;
        }
        const std::string at = std::format( "manoeuvres[{}].thruster", k );
        if ( !model.spacecraft )
        {
            return std::unexpected{ error(
                at, "a finite burn needs the model's spacecraft block with its thrusters" ) };
        }
        if ( std::ranges::find( model.spacecraft->thrusters, m.thruster, &dynamics::ThrusterDescription::name ) ==
             model.spacecraft->thrusters.end() )
        {
            return std::unexpected{ error( at, std::format( "the spacecraft has no thruster '{}'", m.thruster ) ) };
        }
        std::pair< std::string, bool > term{ m.thruster, m.frame == "icrf" };
        if ( std::ranges::find( used, term ) == used.end() )
        {
            used.push_back( std::move( term ) );
        }
    }
    return used;
}

// The thrust terms of `used` (each thruster with its frame, true: ICRF) and the mass parameter, as above; a plan's
// finite burns (spec 0027 increment 4) take them too.
[[nodiscard]] inline std::expected< void, Error > add_thrust_terms(
    dynamics::ModelDescription& model, const std::vector< std::pair< std::string, bool > >& used )
{
    if ( used.empty() || !model.spacecraft )
    {
        return {};
    }
    const auto taken = [&]( const std::string& name )
    {
        return std::ranges::find( model.parameters, name, &dynamics::ParameterDescription::name ) !=
               model.parameters.end();
    };
    dynamics::SpacecraftDescription& spacecraft = *model.spacecraft;
    if ( spacecraft.mass_parameter.empty() )
    {
        if ( taken( "mass" ) )
        {
            return std::unexpected{ error(
                "model", "the parameter 'mass' is not the spacecraft's mass_parameter: name it there" ) };
        }
        model.parameters.push_back( { .name = "mass", .value = spacecraft.mass } );
        spacecraft.mass_parameter = "mass";
    }
    for ( const auto& [thruster, inertial] : used )
    {
        std::array< std::string, 3 > names;
        for ( std::size_t c = 0; c < 3; ++c )
        {
            names[c] = thrust_parameter( thruster, inertial, c );
            if ( taken( names[c] ) )
            {
                return std::unexpected{ error(
                    "model", std::format( "the parameter '{}' is the run's, for its finite burns", names[c] ) ) };
            }
            model.parameters.push_back( { .name = names[c], .value = 0.0 } );
        }
        dynamics::Thrust term{ .body = model.dynamics.center, .thruster = thruster };
        ( inertial ? term.x : term.radial ) = names[0];
        ( inertial ? term.y : term.along_track ) = names[1];
        ( inertial ? term.z : term.cross_track ) = names[2];
        model.dynamics.forces.emplace_back( std::move( term ) );
    }
    return {};
}

[[nodiscard]] inline std::expected< void, Error > add_thrust_terms(
    dynamics::ModelDescription& model, const RunDescription& d )
{
    const auto found = burn_thrusters( model, d );
    if ( !found )
    {
        return std::unexpected{ found.error() };
    }
    return add_thrust_terms( model, *found );
}

// What a caller changes in the model's description before it is built (a run's or a plan's thrust terms).
using ModelAdjustment = std::function< std::expected< void, Error >( dynamics::ModelDescription& ) >;

// The model of `file` with the run's span where it has none, adjusted before it is built (a run's finite burns'
// thrust terms).
[[nodiscard]] inline std::expected< LoadedModel, Error > load(
    const std::filesystem::path& file, const dynamics::SpanDescription& span, const ModelAdjustment& adjust = {} )
{
    const auto text = config::read_file( file );
    if ( !text )
    {
        return std::unexpected{ error( "model", text.error().message ) };
    }
    auto description = dynamics::read_model( *text, file.string() );
    if ( !description )
    {
        return std::unexpected{ description.error() };
    }
    if ( !description->dynamics.span )
    {
        description->dynamics.span = span;
    }
    if ( adjust )
    {
        if ( auto adjusted = adjust( *description ); !adjusted )
        {
            return std::unexpected{ adjusted.error() };
        }
    }
    LoadedModel out;
    const std::filesystem::path base = file.parent_path();
    auto files = data_files( *description );
    files.emplace( files.begin(), "model", file.filename() );
    for ( const auto& [role, path] : files )
    {
        auto r = input( role, path, base );
        if ( !r )
        {
            return std::unexpected{ r.error() };
        }
        out.inputs.push_back( std::move( *r ) );
    }
    auto model = dynamics::build( std::move( *description ), dynamics::BuildOptions{ .base_directory = base } );
    if ( !model )
    {
        return std::unexpected{ model.error() };
    }
    out.model = std::make_unique< dynamics::Model >( std::move( *model ) );
    return out;
}

// One fixes file: SP3 (with the satellite) or the fixes file of spec 0018.
[[nodiscard]] inline std::expected< FixSet, Error > read_part(
    const std::filesystem::path& file, const FixesDescription& d, const std::string& path )
{
    if ( file.extension() == ".sp3" || file.extension() == ".SP3" )
    {
        if ( d.satellite.empty() )
        {
            return std::unexpected{ error( "fixes.satellite", "SP3 files need the satellite's ID" ) };
        }
        const auto sp3 = time_frames::read_sp3( file );
        if ( !sp3 )
        {
            return std::unexpected{ error( path, sp3.error().message ) };
        }
        const auto* satellite = sp3->satellite( d.satellite );
        if ( satellite == nullptr )
        {
            return std::unexpected{ error(
                "fixes.satellite", std::format( "'{}' has no satellite '{}'", file.string(), d.satellite ) ) };
        }
        return fixes_from_sp3( *satellite, d.sigma_r, d.sigma_v );
    }
    auto csv = read_fixes_csv( file, d.sigma_r, d.sigma_v );
    if ( !csv )
    {
        return std::unexpected{ error( path, std::format( "{}", csv.error() ) ) };
    }
    return csv;
}

// The part appended to all, in time order, with or without velocities as the first part.
[[nodiscard]] inline std::expected< void, Error > append(
    FixSet& all, const FixSet& part, bool first, const std::string& path )
{
    if ( !first && ( part.velocities.empty() != all.velocities.empty() ) )
    {
        return std::unexpected{ error( path, "files with and without velocities mixed" ) };
    }
    for ( std::size_t k = 0; k < part.epochs.size(); ++k )
    {
        if ( !all.epochs.empty() && !( all.epochs.back() < part.epochs[k] ) )
        {
            return std::unexpected{ error(
                path, std::format( "epoch {} not after the previous one", part.epochs[k] ) ) };
        }
        all.epochs.push_back( part.epochs[k] );
        all.positions.push_back( part.positions[k] );
        if ( !part.velocities.empty() )
        {
            all.velocities.push_back( part.velocities[k] );
        }
    }
    return {};
}

// The fixes whose GPS seconds from 2000-01-01T00:00:00 GPS are whole multiples of the step (to a millisecond).
[[nodiscard]] inline FixSet sample( const FixSet& all, double step )
{
    if ( !( step > 0.0 ) )
    {
        return all;
    }
    FixSet out{ .sigma_r = all.sigma_r, .sigma_v = all.sigma_v };
    const Gps reference = time_frames::parse_epoch< time_frames::TimeScale::GPS >( "2000-01-01T00:00:00 GPS" ).value();
    for ( std::size_t k = 0; k < all.epochs.size(); ++k )
    {
        const double s = ( all.epochs[k] - reference ).to_seconds();
        if ( std::abs( s - std::round( s / step ) * step ) > 1e-3 )
        {
            continue;
        }
        out.epochs.push_back( all.epochs[k] );
        out.positions.push_back( all.positions[k] );
        if ( !all.velocities.empty() )
        {
            out.velocities.push_back( all.velocities[k] );
        }
    }
    return out;
}

// The fixes of the description's files, concatenated, sampled, in the arc.
[[nodiscard]] inline std::expected< FixSet, Error > load_fixes(
    const FixesDescription& d, const std::filesystem::path& base, const Tdb& t0, const Tdb& t1,
    std::vector< InputRecord >& inputs )
{
    if ( d.files.empty() )
    {
        return std::unexpected{ error( "fixes.files", "no files" ) };
    }
    if ( !( d.sigma_r > 0.0 ) || ( d.use_velocities && !( d.sigma_v > 0.0 ) ) )
    {
        return std::unexpected{ error(
            "fixes.sigma_r", "sigma_r (and, with use_velocities, sigma_v) must be positive" ) };
    }
    if ( d.step < 0.0 )
    {
        return std::unexpected{ error( "fixes.step", "the step must not be negative" ) };
    }
    FixSet all{ .sigma_r = d.sigma_r, .sigma_v = d.sigma_v };
    for ( std::size_t i = 0; i < d.files.size(); ++i )
    {
        const std::string path = std::format( "fixes.files[{}]", i );
        auto record = input( "fixes", d.files[i], base );
        if ( !record )
        {
            return std::unexpected{ error( path, record.error().message ) };
        }
        const auto part = read_part( record->path, d, path );
        inputs.push_back( std::move( *record ) );
        if ( !part )
        {
            return std::unexpected{ part.error() };
        }
        if ( auto ok = append( all, *part, i == 0, path ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    FixSet out = fixes_within( sample( all, d.step ), t0, t1 );
    if ( out.epochs.empty() )
    {
        return std::unexpected{ error( "fixes", "no fixes in the arc" ) };
    }
    return out;
}

[[nodiscard]] inline Vec6d state_of( const StateDescription& s )
{
    Vec6d x;
    x << s.x, s.y, s.z, s.vx, s.vy, s.vz;
    return x;
}

[[nodiscard]] inline std::expected< std::vector< Tdb >, Error > boundaries_of(
    const std::optional< SegmentsDescription >& s, const Tdb& t0, const Tdb& t1 )
{
    if ( !s )
    {
        return std::vector< Tdb >{};
    }
    if ( s->length > 0.0 )
    {
        auto length = duration( s->length, "segments.length" );
        if ( !length )
        {
            return std::unexpected{ length.error() };
        }
        return segment_boundaries( t0, t1, *length );
    }
    std::vector< Tdb > out;
    out.reserve( s->boundaries.size() );
    for ( std::size_t i = 0; i < s->boundaries.size(); ++i )
    {
        const Tdb b = tdb_of( s->boundaries[i] );
        if ( !( t0 < b ) || !( b < t1 ) || ( !out.empty() && !( out.back() < b ) ) )
        {
            return std::unexpected{ error(
                std::format( "segments.boundaries[{}]", i ), "boundaries must increase inside the arc" ) };
        }
        out.push_back( b );
    }
    return out;
}

[[nodiscard]] inline std::expected< AntennaOffset, Error > antenna_of( const std::optional< AntennaDescription >& a )
{
    AntennaOffset out;
    if ( !a )
    {
        return out;
    }
    out.rtn = Vec3d{ a->radial, a->along_track, a->cross_track };
    constexpr std::string_view letters{ "RTN" };
    for ( const char c : a->estimated )
    {
        const std::size_t i = letters.find( c );
        if ( i == std::string_view::npos )
        {
            return std::unexpected{ error( "antenna.estimated", std::format( "'{}': letters of RTN", a->estimated ) ) };
        }
        out.estimated[i] = true;
    }
    if ( a->sigma )
    {
        out.sigma = Vec3d{ a->sigma->radial, a->sigma->along_track, a->sigma->cross_track };
    }
    return out;
}

[[nodiscard]] inline Integrator integrator_of( const IntegratorDescription& i )
{
    if ( const auto* d = std::get_if< Dop853Description >( &i ) )
    {
        return dynamics::Options{ .rtol = d->rtol, .atol = d->atol, .h_max = d->max_step };
    }
    const auto& s = std::get< StormerCowellDescription >( i );
    return dynamics::StormerCowellSettings{ .step = s.step, .order = s.order };
}

[[nodiscard]] inline std::string estimated_letters( const AntennaOffset& a )
{
    std::string out;
    for ( std::size_t i = 0; i < 3; ++i )
    {
        if ( a.estimated[i] )
        {
            out += "RTN"[i];
        }
    }
    return out;
}

// The residuals table (spec 0018, "The result document").
[[nodiscard]] inline std::string residuals_table( const FixSet& fixes, const OdResult& od )
{
    std::string out = "# residuals: observed minus computed in ITRF, and in the orbit's RTN axes\n"
                      "# units: km\n"
                      "epoch,used,x,y,z,radial,along_track,cross_track\n";
    for ( std::size_t i = 0; i < fixes.epochs.size(); ++i )
    {
        const Vec6d& r = od.residuals[i];
        const Vec3d& s = od.residuals_rtn[i];
        out += std::format(
            "{},{},{:.9f},{:.9f},{:.9f},{:.9f},{:.9f},{:.9f}\n", detail::fixes_file_impl::epoch_text( fixes.epochs[i] ),
            od.used[i] ? "true" : "false", r[0], r[1], r[2], s[0], s[1], s[2] );
    }
    return out;
}

[[nodiscard]] inline std::expected< void, Error > write_text( const std::filesystem::path& path, std::string_view text )
{
    std::ofstream out{ path, std::ios::binary };
    out << text;
    if ( !out )
    {
        return std::unexpected{ error( "products", std::format( "cannot write '{}'", path.string() ) ) };
    }
    return {};
}

[[nodiscard]] inline EstimateRecord estimate_record( const OdResult& od, const AntennaOffset& antenna )
{
    EstimateRecord e;
    e.columns = od.columns;
    e.q.assign( od.q.begin(), od.q.end() );
    const auto n = static_cast< std::size_t >( od.q.size() );
    e.sigma.reserve( n );
    e.covariance.reserve( n );
    for ( Eigen::Index j = 0; j < od.q.size(); ++j )
    {
        e.sigma.push_back( std::sqrt( od.covariance( j, j ) ) );
        const auto row = od.covariance.row( j );
        e.covariance.emplace_back( row.begin(), row.end() );
    }
    e.x0.assign( od.x0.begin(), od.x0.end() );
    for ( const auto& [name, values] : od.parameters )
    {
        ParameterRecord record{ .name = name, .values = values };
        if ( const auto own = od.steps.find( name ); own != od.steps.end() )
        {
            // The first segment of each value: the steps are numbered in time without a gap.
            for ( std::size_t i = 0; i < own->second.size(); ++i )
            {
                if ( own->second[i] == record.first_segment.size() )
                {
                    record.first_segment.push_back( static_cast< std::int32_t >( i ) );
                }
            }
        }
        e.parameters.push_back( std::move( record ) );
    }
    e.antenna = { .radial = od.antenna[0],
                  .along_track = od.antenna[1],
                  .cross_track = od.antenna[2],
                  .estimated = estimated_letters( antenna ) };
    return e;
}

[[nodiscard]] inline StatisticsRecord statistics_record( const OdResult& od )
{
    StatisticsRecord s;
    s.rms = od.rms;
    if ( std::isfinite( od.variance_factor ) )
    {
        s.variance_factor = od.variance_factor;
    }
    s.measurements = static_cast< std::int32_t >( od.measurements );
    s.iterations = od.iterations;
    s.converged = od.converged;
    if ( std::isfinite( od.edit_threshold ) )
    {
        s.edit_threshold = od.edit_threshold;
    }
    s.history.reserve( od.history.size() );
    for ( const auto& it : od.history )
    {
        s.history.push_back( { .rms = it.rms, .edited = static_cast< std::int32_t >( it.edited ), .step = it.step } );
    }
    Vec3d squares = Vec3d::Zero();
    Vec3d sum = Vec3d::Zero();
    std::size_t used = 0;
    for ( std::size_t i = 0; i < od.residuals_rtn.size(); ++i )
    {
        if ( od.used[i] )
        {
            squares += od.residuals_rtn[i].cwiseAbs2();
            sum += od.residuals_rtn[i];
            ++used;
        }
    }
    const double n = used > 0 ? static_cast< double >( used ) : 1.0;
    const Vec3d rms = ( squares / n ).cwiseSqrt();
    const Vec3d mean = sum / n;
    s.residual_rms_rtn.assign( rms.begin(), rms.end() );
    s.residual_mean_rtn.assign( mean.begin(), mean.end() );
    return s;
}

// The prediction of the description (spec 0017), or none.
// What the prediction applies after the arc's end (spec 0019, spec 0027), with their places in the description.
struct PlannedInputs
{
    std::span< const Manoeuvre > impulses;
    std::span< const std::size_t > impulse_index;
    std::span< const FiniteBurn > burns;
    std::span< const std::size_t > burn_index;
};

[[nodiscard]] inline std::expected< std::optional< Prediction >, Error > predict_of(
    const std::optional< PredictionDescription >& p, const dynamics::Model& model, const OdResult& od,
    const Gps& arc_end, const Integrator& integrator, const PlannedInputs& planned )
{
    if ( !p )
    {
        return std::optional< Prediction >{};
    }
    auto length = duration( p->duration, "prediction.duration" );
    if ( !length || !( p->duration > 0.0 ) )
    {
        return std::unexpected{ error( "prediction.duration", "the duration must be positive" ) };
    }
    auto mean_over = duration( p->mean_over, "prediction.mean_over" );
    if ( !mean_over )
    {
        return std::unexpected{ mean_over.error() };
    }
    // The duration is counted in GPS time, the description's scale: a day in TDB is some microseconds off a day in
    // GPS time, and the ephemeris's last time tag, a whole step of its own scale, would fall outside the prediction
    // on the days when it is shorter (found in operational runs).
    const Gps from = p->from ? *p->from : arc_end;
    PredictionSettings s{ .from = tdb_of( from ),
                          .to = tdb_of( from + *length ),
                          .mean_over = *mean_over,
                          .covariance_scale = p->covariance_scale,
                          .integrator = integrator,
                          .manoeuvres = { planned.impulses.begin(), planned.impulses.end() },
                          .burns = { planned.burns.begin(), planned.burns.end() } };
    // A planned manoeuvre is named by its place in the description's list.
    for ( std::size_t k = 0; k < planned.impulses.size(); ++k )
    {
        if ( !( planned.impulses[k].epoch < s.to ) )
        {
            return std::unexpected{ error(
                std::format( "manoeuvres[{}].epoch", planned.impulse_index[k] ),
                "after the arc's end it must lie before the prediction's end" ) };
        }
    }
    for ( std::size_t k = 0; k < planned.burns.size(); ++k )
    {
        if ( s.to < planned.burns[k].end || planned.burns[k].start < *s.from )
        {
            return std::unexpected{ error(
                std::format( "manoeuvres[{}].duration", planned.burn_index[k] ),
                "after the arc's end a finite burn must lie between the prediction's start and end" ) };
        }
    }
    for ( const auto& v : p->values )
    {
        s.values[v.name] = v.value;
    }
    for ( std::size_t k = 0; k < p->consider.size(); ++k )
    {
        const ConsiderDescription& c = p->consider[k];
        if ( c.sigma != 0.0 && c.relative != 0.0 )
        {
            return std::unexpected{ error(
                std::format( "prediction.consider[{}]", k ), "a sigma or a relative one, not both" ) };
        }
        if ( c.relative != 0.0 )
        {
            s.consider_relative[c.name] = c.relative;
        }
        else
        {
            s.consider[c.name] = c.sigma;
        }
    }
    auto prediction = predict( model, od, s );
    if ( !prediction )
    {
        return std::unexpected{ error( "prediction", prediction.error().message ) };
    }
    return std::optional< Prediction >{ std::move( *prediction ) };
}

[[nodiscard]] inline std::expected< std::filesystem::path, Error > write_oem_product(
    const OemDescription& o, const Prediction& p, const std::filesystem::path& directory, const Tdb& t0, const Tdb& t1,
    const std::vector< Manoeuvre >& manoeuvres, std::span< const Tdb > burn_epochs = {} )
{
    if ( o.start && o.start_before_end > 0.0 )
    {
        return std::unexpected{ error( "products.oem.start_before_end", "not with start" ) };
    }
    auto before = duration( o.start_before_end, "products.oem.start_before_end" );
    if ( !before )
    {
        return std::unexpected{ before.error() };
    }
    // The grid's first tag is the first whole step at or after the start: a step earlier, so that a tag lies at or
    // before the end minus start_before_end and a consecutive run's t0 is covered.
    Tdb start = p.from;
    if ( o.start )
    {
        start = tdb_of( *o.start );
    }
    else if ( o.start_before_end > 0.0 )
    {
        start = std::max( t0, t1 - *before - Duration::nearest( o.step ).value() );
    }
    if ( o.frame != "GCRF" && o.frame != "ITRF" )
    {
        return std::unexpected{ error( "products.oem.frame", std::format( "'{}': GCRF or ITRF", o.frame ) ) };
    }
    if ( o.covariance_frame != "RTN" && o.covariance_frame != "REF_FRAME" )
    {
        return std::unexpected{ error(
            "products.oem.covariance_frame", std::format( "'{}': RTN or REF_FRAME", o.covariance_frame ) ) };
    }
    if ( !( o.step >= 1.0 ) || std::round( o.step ) != o.step )
    {
        return std::unexpected{ error( "products.oem.step", "the step must be a whole number of seconds" ) };
    }
    if ( o.originator.empty() || o.object_name.empty() || o.file.empty() )
    {
        return std::unexpected{ error( "products.oem", "file, object_name and originator are required" ) };
    }
    OemProductSettings s{ .start = start,
                          .stop = o.stop ? tdb_of( *o.stop ) : p.to,
                          .step = static_cast< std::int64_t >( o.step ),
                          .covariance_every = o.covariance_every,
                          .time_system = o.time_system,
                          .frame = o.frame == "GCRF" ? OemFrame::Gcrf : OemFrame::Itrf,
                          .covariance_frame =
                              o.covariance_frame == "RTN" ? CovarianceFrame::Rtn : CovarianceFrame::Reference,
                          .object_name = o.object_name,
                          .object_id = o.object_id,
                          .originator = o.originator,
                          .creation_date = utc_now(),
                          .interpolation_degree = o.interpolation_degree,
                          .comments = o.comments };
    for ( const Manoeuvre& m : manoeuvres )
    {
        s.breaks.push_back( m.epoch ); // spec 0019: a new OEM segment after each burn
    }
    // Spec 0027: and at a finite burn's start and end, where the thrust switches.
    s.breaks.insert( s.breaks.end(), burn_epochs.begin(), burn_epochs.end() );
    std::ranges::sort( s.breaks );
    auto oem = oem_product( p, s );
    if ( !oem )
    {
        return std::unexpected{ error( "products.oem", oem.error().message ) };
    }
    std::filesystem::path file = directory / o.file;
    if ( auto r = time_frames::write_oem( file, *oem ); !r )
    {
        return std::unexpected{ error( "products.oem", r.error().message ) };
    }
    return file;
}

// What the estimate needs, loaded and checked: the model, the fixes, the arc's boundaries, the antenna, x0.
// NOLINTBEGIN(readability-redundant-member-init)
struct Prepared
{
    std::unique_ptr< dynamics::Model > model{};
    FixSet fixes{};
    std::vector< Tdb > boundaries{};
    AntennaOffset antenna{};
    Vec6d x0{ Vec6d::Zero() };
    Tdb t0{};
    Tdb t1{};
    std::vector< Estimated > estimated{};       // the description's, values from the previous run applied
    std::vector< Manoeuvre > manoeuvres{};      // spec 0019: inside the arc
    std::vector< Manoeuvre > planned{};         // spec 0019: after the arc's end, for the prediction
    std::vector< std::size_t > planned_index{}; // their places in the description
    std::vector< FiniteBurn > burns{};          // spec 0027: inside the arc
    std::vector< std::size_t > burn_index{};
    std::vector< FiniteBurn > planned_burns{}; // spec 0027: after the arc's end
    std::vector< std::size_t > planned_burn_index{};
    std::optional< Mat6d > x0_covariance{};     // from the previous run (spec 0018 (1))
    std::optional< PreviousRecord > previous{}; // what was taken
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0018, "Gaps": boundaries removed, each segment merged into the one before it (the first into the one after),
// until every segment has min_fixes of the fixes' TDB epochs.
[[nodiscard]] inline std::vector< Tdb > merge_segments(
    std::vector< Tdb > boundaries, const std::vector< Tdb >& tau, std::int32_t min_fixes )
{
    while ( !boundaries.empty() )
    {
        std::vector< std::int32_t > counts( boundaries.size() + 1, 0 );
        for ( const Tdb& t : tau )
        {
            // The segment that ends at a boundary holds it (spec 0014).
            const auto k = std::ranges::lower_bound( boundaries, t ) - boundaries.begin();
            ++counts[static_cast< std::size_t >( k )];
        }
        const auto small = std::ranges::find_if( counts, [&]( std::int32_t c ) { return c < min_fixes; } );
        if ( small == counts.end() )
        {
            break;
        }
        const auto i = small - counts.begin();
        boundaries.erase( boundaries.begin() + ( i == 0 ? 0 : i - 1 ) );
    }
    return boundaries;
}

// Spec 0018, "previous": what this run takes from the previous run's document and OEM.
// NOLINTBEGIN(readability-redundant-member-init)
struct PreviousInputs
{
    std::optional< Vec6d > x0{};
    std::optional< Mat6d > covariance{};
    std::map< std::string, double > parameters{};
    std::optional< Vec3d > antenna{};
    PreviousRecord record{};
};
// NOLINTEND(readability-redundant-member-init)

// The OEM's covariance nearest to t0 (within one step of its states), in ICRF.
[[nodiscard]] inline std::expected< Mat6d, Error > oem_covariance_at( const time_frames::OemSegment& s, const Tdb& t0 )
{
    using time_frames::detail::calendar_offset;
    const auto tag = time_frames::oem_time_tag( t0, s.metadata.time_system );
    if ( !tag )
    {
        return std::unexpected{ error( "previous", tag.error().message ) };
    }
    const Duration label = calendar_offset( *tag );
    const time_frames::OemCovariance* nearest = nullptr;
    double best = std::numeric_limits< double >::infinity();
    for ( const auto& c : s.covariances )
    {
        const double distance = std::abs( ( calendar_offset( c.epoch ) - label ).to_seconds() );
        if ( distance < best )
        {
            best = distance;
            nearest = &c;
        }
    }
    const double step =
        s.states.size() > 1
            ? ( calendar_offset( s.states[1].epoch ) - calendar_offset( s.states[0].epoch ) ).to_seconds()
            : 0.0;
    if ( nearest == nullptr || best > step + 1e-6 )
    {
        return std::unexpected{ error( "previous", "the previous OEM has no covariance within a step of t0" ) };
    }
    const std::string frame = time_frames::detail::oem_impl::upper( nearest->frame );
    if ( frame.empty() || frame == time_frames::detail::oem_impl::upper( s.metadata.ref_frame ) )
    {
        return nearest->matrix;
    }
    if ( frame != "RTN" )
    {
        return std::unexpected{ error( "previous", std::format( "the previous OEM's covariance frame '{}'", frame ) ) };
    }
    const auto x = time_frames::interpolate( s, nearest->epoch );
    if ( !x )
    {
        return std::unexpected{ error( "previous", x.error().message ) };
    }
    const Mat6d b = detail::products_impl::rtn_rotation( *x );
    return Mat6d{ b.transpose() * nearest->matrix * b };
}

// The previous estimates of the parameters named, the last segment's.
[[nodiscard]] inline std::expected< void, Error > previous_parameters(
    const PreviousDescription& prev, const RunDescription& d, const RunDocument& document, PreviousInputs& out )
{
    for ( const auto& name : prev.parameters )
    {
        if ( std::ranges::find( d.estimated, name, &Estimated::name ) == d.estimated.end() )
        {
            return std::unexpected{ error( "previous.parameters", std::format( "'{}' is not estimated", name ) ) };
        }
        const auto it = std::ranges::find( document.estimate.parameters, name, &ParameterRecord::name );
        if ( it == document.estimate.parameters.end() || it->values.empty() )
        {
            return std::unexpected{ error(
                "previous.parameters", std::format( "the previous run did not estimate '{}'", name ) ) };
        }
        out.parameters[name] = it->values.back();
        out.record.parameters.push_back( name );
    }
    return {};
}

// The previous ephemeris at t0: the last segment that covers t0 (after a burn at t0 itself, the state after it) and
// the state interpolated in it; or why the first segment tried does not cover t0.
[[nodiscard]] inline std::expected< std::pair< const time_frames::OemSegment*, Vec6d >, std::string > previous_state(
    const time_frames::Oem& oem, const Tdb& t0 )
{
    std::string why;
    for ( const time_frames::OemSegment& segment : oem.segments | std::views::reverse )
    {
        const auto tag = time_frames::oem_time_tag( t0, segment.metadata.time_system );
        const auto x = tag ? time_frames::interpolate( segment, *tag ) : std::unexpected{ tag.error() };
        if ( x )
        {
            return std::pair{ &segment, *x };
        }
        if ( why.empty() )
        {
            why = x.error().message;
        }
    }
    return std::unexpected{ why };
}

[[nodiscard]] inline std::expected< PreviousInputs, Error > previous_of(
    const PreviousDescription& prev, const RunDescription& d, const std::filesystem::path& base, const Tdb& t0,
    std::vector< InputRecord >& inputs )
{
    auto record = input( "previous", prev.result, base );
    if ( !record )
    {
        return std::unexpected{ error( "previous.result", record.error().message ) };
    }
    const auto text = config::read_file( record->path );
    const auto document = text ? read_result( *text, record->path.string() ) : std::unexpected{ text.error() };
    if ( !document )
    {
        return std::unexpected{ error( "previous.result", document.error().message ) };
    }
    PreviousInputs out;
    out.record.result = record->path;
    inputs.push_back( std::move( *record ) );
    if ( document->products.oem.empty() )
    {
        return std::unexpected{ error( "previous.result", "the previous run wrote no OEM" ) };
    }
    auto oem_record = input( "previous_oem", resolve( document->products.oem, out.record.result.parent_path() ), {} );
    if ( !oem_record )
    {
        return std::unexpected{ error( "previous.result", oem_record.error().message ) };
    }
    out.record.oem = oem_record->path;
    inputs.push_back( std::move( *oem_record ) );
    const auto oem = time_frames::read_oem( out.record.oem );
    if ( !oem )
    {
        return std::unexpected{ error( "previous.result", oem.error().message ) };
    }
    if ( oem->segments.empty() )
    {
        return std::unexpected{ error( "previous", "the previous OEM has no segment" ) };
    }
    // A manoeuvre inside the previous ephemeris splits it (spec 0019): the segment that covers t0 is the one read.
    const time_frames::OemSegment* chosen = &oem->segments.back();
    if ( prev.x0 )
    {
        auto at_t0 = previous_state( *oem, t0 );
        if ( !at_t0 )
        {
            return std::unexpected{ error(
                "previous",
                std::format(
                    "the previous OEM does not cover t0 ({}): set products.oem.start_before_end in the previous run",
                    at_t0.error() ) ) };
        }
        chosen = at_t0->first;
        out.x0 = at_t0->second;
        out.record.x0 = true;
    }
    const time_frames::OemSegment& s = *chosen;
    if ( time_frames::detail::oem_impl::upper( s.metadata.ref_frame ) != "GCRF" )
    {
        return std::unexpected{ error( "previous", "the previous OEM must be in GCRF" ) };
    }
    if ( prev.covariance )
    {
        auto c = oem_covariance_at( s, t0 );
        if ( !c )
        {
            return std::unexpected{ c.error() };
        }
        out.covariance = *c;
        out.record.covariance = true;
    }
    if ( auto ok = previous_parameters( prev, d, *document, out ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( prev.antenna )
    {
        const AntennaRecord& a = document->estimate.antenna;
        out.antenna = Vec3d{ a.radial, a.along_track, a.cross_track };
        out.record.antenna = true;
    }
    return out;
}

// What the previous run gives, applied: x0, its covariance, the parameters' values, the antenna's.
inline void apply_previous( const PreviousInputs& prev, Prepared& p )
{
    if ( prev.x0 )
    {
        p.x0 = *prev.x0;
    }
    p.x0_covariance = prev.covariance;
    for ( auto& e : p.estimated )
    {
        if ( const auto v = prev.parameters.find( e.name ); v != prev.parameters.end() )
        {
            e.value = v->second;
        }
    }
    if ( prev.antenna )
    {
        p.antenna.rtn = *prev.antenna;
    }
    p.previous = prev.record;
}

// A manoeuvre's three components in its frame: radial, along-track, cross-track (rtn) or x, y, z (icrf), the other
// frame's zero; none where the frame is neither or the other frame's are given.
template< class V >
[[nodiscard]] std::optional< Vec3d > in_frame( const V& v, bool inertial )
{
    const Vec3d rtn{ v.radial, v.along_track, v.cross_track };
    const Vec3d xyz{ v.x, v.y, v.z };
    if ( !( inertial ? rtn : xyz ).isZero( 0.0 ) )
    {
        return std::nullopt;
    }
    return inertial ? xyz : rtn;
}

// The description's manoeuvres (spec 0019, spec 0027) with their places in it: those inside the arc for the
// estimator, those after its end planned for the prediction.
// NOLINTBEGIN(readability-redundant-member-init)
struct RunManoeuvres
{
    std::vector< Manoeuvre > impulses{};
    std::vector< std::size_t > impulse_index{};
    std::vector< FiniteBurn > burns{};
    std::vector< std::size_t > burn_index{};
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0019: an impulse of the description; `mass` the a priori mass after it.
[[nodiscard]] inline std::expected< Manoeuvre, Error > impulse_of(
    const ManoeuvreDescription& m, std::size_t k, const Tdb& epoch, double& mass )
{
    const bool inertial = m.frame == "icrf";
    const RtnVelocityDescription sigma_given = m.sigma.value_or( RtnVelocityDescription{} );
    const auto dv = in_frame( m, inertial );
    const auto sigma = in_frame( sigma_given, inertial );
    if ( !dv || !sigma )
    {
        return std::unexpected{ error(
            std::format( "manoeuvres[{}]{}", k, dv ? ".sigma" : "" ),
            "frame rtn: radial, along_track, cross_track; frame icrf: x, y, z" ) };
    }
    if ( !( sigma->array() >= 0.0 ).all() )
    {
        return std::unexpected{ error( std::format( "manoeuvres[{}].sigma", k ), "not negative" ) };
    }
    if ( m.thrust || m.thrust_sigma || !m.profile.empty() || m.delta_v || !m.thruster.empty() )
    {
        return std::unexpected{ error(
            std::format( "manoeuvres[{}].duration", k ),
            "thruster, thrust, thrust_sigma, profile and delta_v are a finite burn's: give its duration" ) };
    }
    const Manoeuvre burn{ .epoch = epoch,
                          .delta_v = *dv,
                          .sigma = *sigma,
                          .estimated = m.estimated,
                          .delta_mass = m.delta_mass,
                          .specific_impulse = m.specific_impulse,
                          .rtn = !inertial };
    // Spec 0019 (3), (4): the mass change as given.
    if ( const auto problem = mass_change_problem( burn ) )
    {
        const bool impulse = m.specific_impulse != 0.0 && !( m.delta_mass > 0.0 );
        return std::unexpected{ error(
            std::format( "manoeuvres[{}].{}", k, impulse ? "specific_impulse" : "delta_mass" ), *problem ) };
    }
    if ( m.delta_mass != 0.0 )
    {
        mass += m.delta_mass;
    }
    else if ( m.specific_impulse != 0.0 )
    {
        mass *= std::exp( -dv->norm() / ( standard_gravity * m.specific_impulse ) );
    }
    return burn;
}

// Spec 0027: a finite burn's profile as levels over [start, end]; the last step's `until` absent: the end.
[[nodiscard]] inline std::expected< std::vector< BurnLevel >, Error > levels_of(
    const ManoeuvreDescription& m, std::size_t k, const Tdb& start, const Tdb& end )
{
    std::vector< BurnLevel > out;
    out.reserve( m.profile.size() );
    for ( std::size_t i = 0; i < m.profile.size(); ++i )
    {
        const ProfileStepDescription& step = m.profile[i];
        const std::string at = std::format( "manoeuvres[{}].profile[{}]", k, i );
        Tdb until = end;
        if ( step.until != 0.0 || i + 1 < m.profile.size() )
        {
            auto after = duration( step.until, at + ".until" );
            if ( !after )
            {
                return std::unexpected{ after.error() };
            }
            until = start + *after;
        }
        if ( !( start < until ) || end < until || ( !out.empty() && !( out.back().until < until ) ) )
        {
            return std::unexpected{ error( at + ".until", "the steps' times must increase inside the burn" ) };
        }
        if ( !( step.level >= 0.0 ) || step.level > 1.0 )
        {
            return std::unexpected{ error( at + ".level", "a level in [0, 1]" ) };
        }
        out.push_back( { .until = until, .level = step.level } );
    }
    if ( !out.empty() && out.back().until != end )
    {
        return std::unexpected{ error(
            std::format( "manoeuvres[{}].profile", k ), "the profile must run to the burn's end" ) };
    }
    return out;
}

// Spec 0027: the levels' time [s] of a burn from its start to `until` (its end at most).
[[nodiscard]] inline double level_seconds( const FiniteBurn& b, const Tdb& until )
{
    const Tdb to = std::min( until, b.end );
    if ( !( b.start < to ) )
    {
        return 0.0;
    }
    if ( b.levels.empty() )
    {
        return ( to - b.start ).to_seconds();
    }
    double seconds = 0.0;
    Tdb from = b.start;
    for ( const BurnLevel& v : b.levels )
    {
        const Tdb stop = std::min( v.until, to );
        if ( from < stop )
        {
            seconds += v.level * ( stop - from ).to_seconds();
        }
        from = v.until;
        if ( !( from < to ) )
        {
            break;
        }
    }
    return seconds;
}

// Spec 0027, "The a priori": the thrust as given, or with the dv executed its magnitude by the rocket equation for
// the burn's flow, (10): |F| = g0 Isp m_0 ( 1 - e ) / ( s - s_b ( 1 - e ) ), e = exp( -dv / ( g0 Isp ) ), s the
// levels' time of the whole burn, s_b of its part before t0 and m_0 the mass at max( start, t0 ) (3c's formula where
// s_b = 0), its sigma to first order for each component where the thrust has none given; `mass` the a priori mass,
// then after the burn.
[[nodiscard]] inline std::expected< void, Error > burn_prior(
    const ManoeuvreDescription& m, std::size_t k, const dynamics::Model& model, FiniteBurn& b, double& mass,
    const Tdb& t0 )
{
    const double seconds = level_seconds( b, b.end );
    const double before = level_seconds( b, t0 );
    const dynamics::ForceTerm* term = detail::od_impl::thrust_term( model, b );
    const double c = standard_gravity * ( term != nullptr ? term->thrust.specific_impulse : 0.0 );
    if ( !( seconds > 0.0 ) || !( c > 0.0 ) )
    {
        return std::unexpected{ error(
            std::format( "manoeuvres[{}].profile", k ), "a finite burn must thrust: a level above 0" ) };
    }
    if ( m.delta_v )
    {
        const std::string at = std::format( "manoeuvres[{}].delta_v", k );
        if ( !( m.delta_v->value > 0.0 ) || !( m.delta_v->sigma >= 0.0 ) )
        {
            return std::unexpected{ error( at, "a positive value and a sigma not negative" ) };
        }
        if ( !( b.thrust.norm() > 0.0 ) )
        {
            return std::unexpected{ error( at, "delta_v gives the thrust's size: its direction is the thrust's" ) };
        }
        const double e = std::exp( -m.delta_v->value / c );
        const double divisor = seconds - before * ( 1.0 - e );
        b.thrust = b.thrust.normalized() * ( c * mass * ( 1.0 - e ) / divisor );
        if ( !m.thrust_sigma )
        {
            // d|F| / d dv = m_0 e s / ( s - s_b ( 1 - e ) )^2.
            b.sigma = Vec3d::Constant( mass * e * seconds * m.delta_v->sigma / ( divisor * divisor ) );
        }
    }
    mass -= b.thrust.norm() * ( seconds - before ) / c;
    return {};
}

// Spec 0027: a finite burn of the description over [epoch, epoch + duration], through the run's thrust term of its
// thruster and frame.
[[nodiscard]] inline std::expected< FiniteBurn, Error > finite_burn_of(
    const ManoeuvreDescription& m, std::size_t k, const Tdb& start, const dynamics::Model& model, double& mass,
    const Tdb& t0 )
{
    const std::string at = std::format( "manoeuvres[{}]", k );
    const auto length = duration( m.duration, at + ".duration" );
    if ( !length || !( m.duration > 0.0 ) )
    {
        return std::unexpected{ error( at + ".duration", "a positive duration" ) };
    }
    if ( m.delta_mass != 0.0 || m.specific_impulse != 0.0 || m.sigma ||
         !Vec3d{ m.radial, m.along_track, m.cross_track }.isZero( 0.0 ) || !Vec3d{ m.x, m.y, m.z }.isZero( 0.0 ) )
    {
        return std::unexpected{ error(
            at, "a finite burn gives its thrust (thrust, thrust_sigma, delta_v), not a velocity change or a mass "
                "change: the propellant is its thruster's" ) };
    }
    const bool inertial = m.frame == "icrf";
    const auto thrust = in_frame( m.thrust.value_or( ThrustVectorDescription{} ), inertial );
    const auto sigma = in_frame( m.thrust_sigma.value_or( ThrustVectorDescription{} ), inertial );
    if ( !m.thrust || !thrust || !sigma )
    {
        return std::unexpected{ error(
            at + ( m.thrust && thrust ? ".thrust_sigma" : ".thrust" ),
            "a finite burn's thrust: radial, along_track, cross_track (frame rtn) or x, y, z (frame icrf)" ) };
    }
    if ( !( sigma->array() >= 0.0 ).all() )
    {
        return std::unexpected{ error( at + ".thrust_sigma", "not negative" ) };
    }
    FiniteBurn b{
        .start = start, .end = start + *length, .thrust = *thrust, .sigma = *sigma, .estimated = m.estimated
    };
    for ( std::size_t c = 0; c < 3; ++c )
    {
        b.parameters[c] = model.parameter_index( thrust_parameter( m.thruster, inertial, c ) ).value_or( 0 );
    }
    auto levels = levels_of( m, k, b.start, b.end );
    if ( !levels )
    {
        return std::unexpected{ levels.error() };
    }
    b.levels = std::move( *levels );
    if ( auto prior = burn_prior( m, k, model, b, mass, t0 ); !prior )
    {
        return std::unexpected{ prior.error() };
    }
    return b;
}

// The a priori mass at the arc's start: the model's mass parameter, else its terms' mass; 0: none.
[[nodiscard]] inline double prior_mass( const dynamics::Model& model )
{
    if ( const auto scales = dynamics::mass_scales( model ) )
    {
        return scales->parameter >= 0 ? model.parameters()[static_cast< std::size_t >( scales->parameter )]
                                      : scales->mass;
    }
    return 0.0;
}

// Spec 0027 (8), (9): the part of a finite burn in [ from, to ] (which it overlaps), its profile's levels cut there.
[[nodiscard]] inline FiniteBurn part_of( const FiniteBurn& b, const Tdb& from, const Tdb& to )
{
    FiniteBurn out = b;
    out.start = std::max( b.start, from );
    out.end = std::min( b.end, to );
    out.levels.clear();
    for ( const BurnLevel& v : b.levels )
    {
        if ( !( out.start < v.until ) )
        {
            continue;
        }
        out.levels.push_back( { .until = std::min( v.until, out.end ), .level = v.level } );
        if ( !( v.until < out.end ) )
        {
            break;
        }
    }
    return out;
}

// The prediction's start and end as the description gives them (predict_of checks them); none: no prediction.
[[nodiscard]] inline std::optional< std::pair< Tdb, Tdb > > prediction_span( const RunDescription& d )
{
    if ( !d.prediction )
    {
        return std::nullopt;
    }
    const auto length = duration( d.prediction->duration, "prediction.duration" );
    if ( !length )
    {
        return std::nullopt;
    }
    const Gps from = d.prediction->from ? *d.prediction->from : d.arc.end;
    return std::pair< Tdb, Tdb >{ tdb_of( from ), tdb_of( from + *length ) };
}

// Spec 0027 (8), (9): a finite burn's part in the arc [ t0, t1 ] where it starts before t1, and its part in the
// prediction [ t_p, t_e ] where it ends after t_p (continuing the arc's part where it has one).
[[nodiscard]] inline std::expected< void, Error > place_burn(
    const FiniteBurn& burn, std::size_t k, const Tdb& t0, const Tdb& t1,
    const std::optional< std::pair< Tdb, Tdb > >& span, std::pair< RunManoeuvres, RunManoeuvres >& out )
{
    auto& [inside, planned] = out;
    std::optional< std::size_t > continues;
    if ( burn.start < t1 )
    {
        continues = inside.burns.size();
        inside.burns.push_back( part_of( burn, t0, t1 ) );
        inside.burn_index.push_back( k );
    }
    if ( !span || !( span->first < burn.end ) )
    {
        return {};
    }
    if ( !( burn.start < span->second ) )
    {
        return std::unexpected{ error(
            std::format( "manoeuvres[{}].epoch", k ), "after the arc's end it must lie before the prediction's end" ) };
    }
    FiniteBurn part = part_of( burn, span->first, span->second );
    part.continues = continues;
    planned.burns.push_back( std::move( part ) );
    planned.burn_index.push_back( k );
    return {};
}

// Spec 0019: an impulse lies inside the arc or after its end, after the manoeuvre before.
[[nodiscard]] inline std::optional< Error > impulse_epoch_problem(
    const RunDescription& d, std::size_t k, const Tdb& epoch, const Tdb& t0, const Tdb& t1,
    const std::optional< Tdb >& last )
{
    const std::string at = std::format( "manoeuvres[{}].epoch", k );
    if ( !( t0 < epoch ) || epoch == t1 || ( last && !( *last < epoch ) ) )
    {
        return error( at, "manoeuvre epochs must increase, inside the arc or after its end" );
    }
    if ( t1 < epoch && !d.prediction )
    {
        return error( at, "after the arc's end, and the run has no prediction" );
    }
    return std::nullopt;
}

// Spec 0027 (8): a finite burn ends after the arc's start and starts after the manoeuvre before; after the arc's end
// only with a prediction.
[[nodiscard]] inline std::optional< Error > burn_epoch_problem(
    const RunDescription& d, std::size_t k, const FiniteBurn& b, const Tdb& t0, const Tdb& t1,
    const std::optional< Tdb >& last )
{
    const std::string at = std::format( "manoeuvres[{}].epoch", k );
    if ( !( t0 < b.end ) || ( last && !( *last < b.start ) ) )
    {
        return error( at, "manoeuvres must follow each other, a finite burn ending after the arc's start" );
    }
    if ( !( b.start < t1 ) && !d.prediction )
    {
        return error( at, "after the arc's end, and the run has no prediction" );
    }
    return std::nullopt;
}

// Spec 0019, spec 0027: the description's manoeuvres, their epochs increasing (a finite burn's next after its end):
// impulses inside the arc or after its end; finite burns in their parts in the arc and in the prediction (8), (9).
[[nodiscard]] inline std::expected< std::pair< RunManoeuvres, RunManoeuvres >, Error > manoeuvres_of(
    const RunDescription& d, const Tdb& t0, const Tdb& t1, const dynamics::Model& model )
{
    std::pair< RunManoeuvres, RunManoeuvres > out; // inside the arc, planned
    const auto span = prediction_span( d );
    double mass = prior_mass( model );
    std::optional< Tdb > last; // the previous manoeuvre's epoch, or end
    for ( std::size_t k = 0; k < d.manoeuvres.size(); ++k )
    {
        const ManoeuvreDescription& m = d.manoeuvres[k];
        const Tdb epoch = tdb_of( m.epoch );
        if ( m.frame != "rtn" && m.frame != "icrf" )
        {
            return std::unexpected{ error(
                std::format( "manoeuvres[{}].frame", k ), std::format( "'{}': rtn or icrf", m.frame ) ) };
        }
        if ( m.duration == 0.0 )
        {
            if ( auto problem = impulse_epoch_problem( d, k, epoch, t0, t1, last ) )
            {
                return std::unexpected{ std::move( *problem ) };
            }
            auto impulse = impulse_of( m, k, epoch, mass );
            if ( !impulse )
            {
                return std::unexpected{ impulse.error() };
            }
            // Inside the arc: estimated or applied there. After its end: planned, applied in the prediction (spec
            // 0019, "Planned manoeuvres"), which checks that it lies before the prediction's end.
            RunManoeuvres& into = epoch < t1 ? out.first : out.second;
            into.impulses.push_back( *impulse );
            into.impulse_index.push_back( k );
            last = epoch;
            continue;
        }
        auto burn = finite_burn_of( m, k, epoch, model, mass, t0 );
        if ( !burn )
        {
            return std::unexpected{ burn.error() };
        }
        if ( auto problem = burn_epoch_problem( d, k, *burn, t0, t1, last ) )
        {
            return std::unexpected{ std::move( *problem ) };
        }
        if ( auto placed = place_burn( *burn, k, t0, t1, span, out ); !placed )
        {
            return std::unexpected{ placed.error() };
        }
        last = burn->end;
    }
    return out;
}

// Spec 0019 (5): a manoeuvre that changes the mass needs a model that has one; the error names the first such
// manoeuvre's field.
[[nodiscard]] inline std::expected< void, Error > mass_model( const RunDescription& d, const dynamics::Model& model )
{
    for ( std::size_t k = 0; k < d.manoeuvres.size(); ++k )
    {
        const ManoeuvreDescription& m = d.manoeuvres[k];
        if ( m.delta_mass == 0.0 && m.specific_impulse == 0.0 )
        {
            continue;
        }
        if ( const auto scales = dynamics::mass_scales( model ); !scales )
        {
            return std::unexpected{ error(
                std::format( "manoeuvres[{}].{}", k, m.delta_mass != 0.0 ? "delta_mass" : "specific_impulse" ),
                scales.error().message ) };
        }
        break;
    }
    return {};
}

[[nodiscard]] inline std::unexpected< RunFailure > failed( RunStage stage, Error e )
{
    return std::unexpected{ RunFailure{ .stage = stage, .error = std::move( e ) } };
}

[[nodiscard]] inline std::expected< Prepared, RunFailure > prepare(
    const RunDescription& d, const std::filesystem::path& base, std::vector< InputRecord >& inputs )
{
    Prepared p;
    p.t0 = tdb_of( d.arc.start );
    p.t1 = tdb_of( d.arc.end );
    if ( !( p.t0 < p.t1 ) )
    {
        return failed( RunStage::Description, error( "arc.end", "the arc's end must be after its start" ) );
    }
    auto loaded = load(
        resolve( d.model, base ), run_span( d, p.t0, p.t1 ),
        [&]( dynamics::ModelDescription& m ) { return add_thrust_terms( m, d ); } );
    if ( !loaded )
    {
        Error e = loaded.error();
        if ( e.path.empty() )
        {
            e.path = "model";
        }
        return failed( RunStage::Model, std::move( e ) );
    }
    inputs.insert( inputs.end(), loaded->inputs.begin(), loaded->inputs.end() );
    p.model = std::move( loaded->model );
    auto fixes = load_fixes( d.fixes, base, p.t0, p.t1, inputs );
    if ( !fixes )
    {
        return failed( RunStage::Fixes, fixes.error() );
    }
    p.fixes = std::move( *fixes );
    auto boundaries = boundaries_of( d.segments, p.t0, p.t1 );
    if ( !boundaries )
    {
        return failed( RunStage::Description, boundaries.error() );
    }
    p.boundaries = std::move( *boundaries );
    auto antenna = antenna_of( d.antenna );
    if ( !antenna )
    {
        return failed( RunStage::Description, antenna.error() );
    }
    p.antenna = *antenna;
    // Spec 0018, "Gaps": the boundaries as used.
    const std::int32_t min_fixes = d.segments ? d.segments->min_fixes : 1;
    if ( min_fixes < 1 )
    {
        return failed( RunStage::Description, error( "segments.min_fixes", "at least 1" ) );
    }
    std::vector< Tdb > tau;
    tau.reserve( p.fixes.epochs.size() );
    for ( const Gps& e : p.fixes.epochs )
    {
        tau.push_back( tdb_of( e ) );
    }
    p.boundaries = merge_segments( std::move( p.boundaries ), tau, min_fixes );
    p.estimated = d.estimated;
    auto manoeuvres =
        manoeuvres_of( d, p.t0, p.t1, *p.model )
            .and_then( [&]( auto both )
                       { return mass_model( d, *p.model ).transform( [&] { return std::move( both ); } ); } );
    if ( !manoeuvres )
    {
        return failed( RunStage::Description, manoeuvres.error() );
    }
    // Those inside the arc are the estimator's; those after its end the prediction's.
    auto& [inside, after] = *manoeuvres;
    p.manoeuvres = std::move( inside.impulses );
    p.burns = std::move( inside.burns );
    p.burn_index = std::move( inside.burn_index );
    p.planned = std::move( after.impulses );
    p.planned_index = std::move( after.impulse_index );
    p.planned_burns = std::move( after.burns );
    p.planned_burn_index = std::move( after.burn_index );
    if ( d.x0 )
    {
        p.x0 = state_of( *d.x0 );
    }
    if ( d.previous )
    {
        auto prev = previous_of( *d.previous, d, base, p.t0, inputs );
        if ( !prev )
        {
            return failed( RunStage::Previous, prev.error() );
        }
        apply_previous( *prev, p );
        if ( p.x0_covariance && d.x0_sigma )
        {
            return failed( RunStage::Description, error( "x0_sigma", "not with previous.covariance" ) );
        }
    }
    if ( d.x0 || ( p.previous && p.previous->x0 ) )
    {
        return p;
    }
    auto guess = initial_state( *p.model, p.fixes, p.t0 );
    if ( !guess )
    {
        return failed( RunStage::Estimation, error( "x0", guess.error().message ) );
    }
    p.x0 = *guess;
    return p;
}

// Spec 0027: the record of a finite burn's part `b`, the burn as its description `m` gives it.
[[nodiscard]] inline FiniteBurnRecord burn_record( const BurnResult& b, const ManoeuvreDescription& m, bool planned )
{
    const Tdb start = tdb_of( m.epoch );
    const auto length = duration( m.duration, "duration" );
    return { .start = start,
             .end = length ? start + *length : b.end,
             .thruster = m.thruster,
             .frame = b.inertial ? "icrf" : "rtn",
             .thrust = { b.thrust.begin(), b.thrust.end() },
             .sigma = { b.sigma.begin(), b.sigma.end() },
             .significance = { b.significance.begin(), b.significance.end() },
             .estimated = b.estimated,
             .planned = planned,
             .mass_before = b.mass_before,
             .mass_after = b.mass_after,
             .propellant = b.propellant,
             .delta_v = b.delta_v,
             .part_start = b.start,
             .part_end = b.end };
}

// Spec 0027 (9): the prediction's part of a burn whose part in the arc is `r`, joined to it: to the part's end, with
// the mass after it, the two parts' propellant and the velocity change of both by the rocket equation.
inline void continue_record( FiniteBurnRecord& r, const BurnResult& part, double specific_impulse )
{
    r.part_end = part.end;
    r.mass_after = part.mass_after;
    r.propellant += part.propellant;
    if ( r.mass_after > 0.0 && specific_impulse > 0.0 )
    {
        r.delta_v = standard_gravity * specific_impulse * std::log( r.mass_before / r.mass_after );
    }
    r.continued = true;
}

// The document's records of the arc, the fixes, the estimate, the statistics and the prediction.
inline void fill_document( const RunDescription& d, const Prepared& p, RunResult& out )
{
    RunDocument& doc = out.document;
    doc.arc = { .start = d.arc.start,
                .end = d.arc.end,
                .t0 = p.t0,
                .t1 = p.t1,
                .boundaries = out.od->boundaries, // the manoeuvres' epochs merged in (spec 0019)
                .segments = static_cast< std::int32_t >( out.od->boundaries.size() + 1 ) };
    doc.fixes = { .count = static_cast< std::int32_t >( p.fixes.epochs.size() ),
                  .used = static_cast< std::int32_t >( p.fixes.epochs.size() - out.od->edited ),
                  .edited = static_cast< std::int32_t >( out.od->edited ),
                  .sigma_r = d.fixes.sigma_r,
                  .sigma_v = d.fixes.sigma_v,
                  .use_velocities = d.fixes.use_velocities,
                  .first = p.fixes.epochs.front(),
                  .last = p.fixes.epochs.back(),
                  .largest_gap = 0.0 };
    for ( std::size_t i = 1; i < p.fixes.epochs.size(); ++i )
    {
        doc.fixes.largest_gap =
            std::max( doc.fixes.largest_gap, ( p.fixes.epochs[i] - p.fixes.epochs[i - 1] ).to_seconds() );
    }
    doc.estimate = estimate_record( *out.od, p.antenna );
    doc.estimate.x0_initial.assign( p.x0.begin(), p.x0.end() );
    doc.previous = p.previous;
    for ( std::size_t k = 0; k < out.od->manoeuvres.size(); ++k )
    {
        const ManoeuvreResult& m = out.od->manoeuvres[k];
        doc.manoeuvres.push_back(
            { .epoch = m.epoch,
              .frame = k < p.manoeuvres.size() && !p.manoeuvres[k].rtn ? "icrf" : "rtn",
              .delta_v = { m.delta_v.begin(), m.delta_v.end() },
              .sigma = { m.sigma.begin(), m.sigma.end() },
              .significance = { m.significance.begin(), m.significance.end() },
              .estimated = m.estimated,
              .delta_mass = m.delta_mass,
              .mass = m.mass } );
    }
    for ( std::size_t k = 0; k < out.od->burns.size(); ++k )
    {
        doc.burns.push_back( burn_record( out.od->burns[k], d.manoeuvres[p.burn_index[k]], false ) );
    }
    doc.statistics = statistics_record( *out.od );
    for ( const SegmentStatistics& seg : out.od->segments )
    {
        doc.statistics.segments.push_back(
            { .start = seg.start,
              .end = seg.end,
              .fixes = static_cast< std::int32_t >( seg.fixes ),
              .residual_rms_rtn = { seg.residual_rms_rtn.begin(), seg.residual_rms_rtn.end() },
              .residual_mean_rtn = { seg.residual_mean_rtn.begin(), seg.residual_mean_rtn.end() } } );
    }
    if ( !out.prediction )
    {
        return;
    }
    for ( std::size_t k = 0; k < out.prediction->manoeuvres.size(); ++k )
    {
        const Manoeuvre& m = out.prediction->manoeuvres[k];
        const MassChange change = k < out.prediction->masses.size() ? out.prediction->masses[k] : MassChange{};
        doc.manoeuvres.push_back(
            { .epoch = m.epoch,
              .frame = m.rtn ? "rtn" : "icrf",
              .delta_v = { m.delta_v.begin(), m.delta_v.end() },
              .sigma = { m.sigma.begin(), m.sigma.end() },
              .significance = { 0.0, 0.0, 0.0 },
              .estimated = false,
              .planned = true,
              .delta_mass = change.delta_mass,
              .mass = change.mass } );
    }
    // One record per burn: a part that continues one of the arc (spec 0027 (9)) is joined to that one's record.
    for ( std::size_t k = 0; k < out.prediction->burns.size(); ++k )
    {
        const FiniteBurn& planned = p.planned_burns[k];
        if ( planned.continues && *planned.continues < out.od->burns.size() )
        {
            const dynamics::ForceTerm* term = detail::od_impl::thrust_term( *out.model, planned );
            continue_record(
                doc.burns[*planned.continues], out.prediction->burns[k],
                term != nullptr ? term->thrust.specific_impulse : 0.0 );
            continue;
        }
        doc.burns.push_back( burn_record( out.prediction->burns[k], d.manoeuvres[p.planned_burn_index[k]], true ) );
    }
    PredictionRecord record{ .from = out.prediction->from,
                             .to = out.prediction->to,
                             .covariance_scale = out.prediction->covariance_scale };
    // Spec 0027: the mass at the prediction's end, where the run models it.
    if ( out.prediction->mass > 0.0 )
    {
        record.mass_end = out.prediction->mass * out.prediction->arc.relative_mass_at( out.prediction->to ).v;
    }
    for ( const auto& [name, value] : out.prediction->parameters )
    {
        record.parameters.push_back( { .name = name, .value = value } );
    }
    for ( const auto& [name, sigma] : out.prediction->consider )
    {
        record.consider.push_back( { .name = name, .sigma = sigma } );
    }
    doc.prediction = std::move( record );
}

// The residuals table and the OEM into the products' directory (created if missing); the result document's path.
[[nodiscard]] inline std::expected< void, Error > write_products(
    const RunDescription& d, const RunOptions& options, const Prepared& p, RunResult& out )
{
    const std::filesystem::path directory =
        resolve( options.products_directory.value_or( d.products.directory ), options.base_directory );
    std::error_code ec;
    std::filesystem::create_directories( directory, ec );
    if ( ec )
    {
        return std::unexpected{ error(
            "products.directory", std::format( "cannot create '{}'", directory.string() ) ) };
    }
    ProductsRecord& products = out.document.products;
    products.result = directory / d.products.result;
    if ( !d.products.residuals.empty() )
    {
        products.residuals = directory / d.products.residuals;
        if ( auto r = write_text( products.residuals, residuals_table( p.fixes, *out.od ) ); !r )
        {
            return std::unexpected{ r.error() };
        }
    }
    if ( !d.products.oem )
    {
        return {};
    }
    if ( !out.prediction )
    {
        return std::unexpected{ error(
            "products.oem", "an OEM needs a prediction (products of the arc itself: later)" ) };
    }
    // The ephemeris starts a new segment after every burn in its span, estimated or planned.
    std::vector< Manoeuvre > burns = p.manoeuvres;
    burns.insert( burns.end(), p.planned.begin(), p.planned.end() );
    // A burn continued past the arc's end (spec 0027 (9)) does not switch there.
    std::vector< Tdb > switches;
    for ( std::size_t k = 0; k < p.burns.size(); ++k )
    {
        switches.push_back( p.burns[k].start );
        const bool continued = std::ranges::any_of(
            p.planned_burns, [&]( const FiniteBurn& b ) { return b.continues == std::optional< std::size_t >{ k }; } );
        if ( !continued )
        {
            switches.push_back( p.burns[k].end );
        }
    }
    for ( const FiniteBurn& b : p.planned_burns )
    {
        if ( !b.continues )
        {
            switches.push_back( b.start );
        }
        switches.push_back( b.end );
    }
    auto file = write_oem_product( *d.products.oem, *out.prediction, directory, p.t0, p.t1, burns, switches );
    if ( !file )
    {
        return std::unexpected{ file.error() };
    }
    products.oem = std::move( *file );
    return {};
}

} // namespace detail::run_impl

// Spec 0018, "run": the description run, its products written; errors carry the field's path, and the failure the
// stage at which the run stopped ("The stage").
[[nodiscard]] std::expected< RunResult, RunFailure > run_staged(
    const RunDescription& d, const RunOptions& options = {} );

// run_staged without the stage.
[[nodiscard]] std::expected< RunResult, Error > run( const RunDescription& d, const RunOptions& options = {} );

namespace detail::run_impl
{

// The products' directory of a run file: `directory` when given, else the description's, relative to the file.
[[nodiscard]] inline std::filesystem::path products_directory_of(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& directory,
    const RunDescription* description )
{
    std::filesystem::path chosen{ "." };
    if ( directory )
    {
        chosen = *directory;
    }
    else if ( description != nullptr && !description->products.directory.empty() )
    {
        chosen = description->products.directory;
    }
    return resolve( chosen, file.parent_path() );
}

// A run file read and run; `description` is set once the file is read.
[[nodiscard]] inline std::expected< RunResult, RunFailure > run_file_staged(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory,
    std::optional< RunDescription >& description )
{
    const auto text = config::read_file( file );
    if ( !text )
    {
        return failed( RunStage::Description, text.error() );
    }
    config::ReadContext context{ .file = file.string() };
    auto read = read_run( *text, context );
    if ( !read )
    {
        return failed( RunStage::Description, read.error() );
    }
    description = std::move( *read );
    auto result = run_staged(
        *description,
        { .base_directory = file.parent_path(), .run_file = file, .products_directory = products_directory } );
    if ( !result )
    {
        result.error().error = context.locate( result.error().error );
    }
    return result;
}

} // namespace detail::run_impl

// A run file read and run, errors located in the file (spec 0007's ReadContext).
[[nodiscard]] std::expected< RunResult, Error > run_file(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory = {} );

// The name of the error document in the products' directory.
inline constexpr std::string_view error_document_name = "error.json";

// run_file that reports (spec 0018, "The error document"): a failure leaves error.json in the products' directory
// and removes a result document left there by an earlier run; a success removes an earlier error.json. The
// failure carries the document's path, or none if it could not be written.
[[nodiscard]] std::expected< RunResult, RunFailure > run_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory = {} );

} // namespace lunorbit::estimation
