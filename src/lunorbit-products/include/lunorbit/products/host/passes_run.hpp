// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Ground station passes from their file (spec 0022 increments 2 and 3, "The file contract"): the description read, the
// orbit from an ephemeris or continued from a run's prediction for up to seven days (written as an OEM), each
// station's passes, the pointing table, the passes document. A failure names its stage and, from a file, leaves the
// error document of spec 0018 increment 4 (its stage: description, model, orbit, prediction, passes or products).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <iterator>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/estimation/host/prediction.hpp"
#include "lunorbit/estimation/host/run.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/host/product_name.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/products/host/passes.hpp"
#include "lunorbit/products/host/passes_config.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::products
{

enum class PassesStage : std::uint8_t
{
    Description,
    Model,
    Orbit,
    Prediction,
    Passes,
    Products,
};

[[nodiscard]] constexpr std::string_view to_string( PassesStage s ) noexcept
{
    switch ( s )
    {
    case PassesStage::Description:
        return "description";
    case PassesStage::Model:
        return "model";
    case PassesStage::Orbit:
        return "orbit";
    case PassesStage::Prediction:
        return "prediction";
    case PassesStage::Passes:
        return "passes";
    case PassesStage::Products:
        break;
    }
    return "products";
}

// NOLINTBEGIN(readability-redundant-member-init)
struct PassesFailure
{
    PassesStage stage{ PassesStage::Description };
    Error error{};
    std::filesystem::path document{};
};

struct PassesOptions
{
    std::filesystem::path base_directory{};
    std::filesystem::path passes_file{};
    std::optional< std::filesystem::path > products_directory{};
};

// What a run leaves: the document as written and the products' directory.
struct PassesResult
{
    PassesDocument document{};
    std::filesystem::path directory{};
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0022, "The file contract": a prediction reaches at most a week.
inline constexpr double longest_prediction = 7.0 * 86400.0; // [s]

namespace detail::passes_run_impl
{

namespace run_impl = lunorbit::estimation::detail::run_impl;
using estimation::InputRecord;

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = "products.passes", .message = std::move( message ), .path = std::move( path ) };
}

[[nodiscard]] inline std::unexpected< PassesFailure > failed( PassesStage stage, Error e )
{
    return std::unexpected{ PassesFailure{ .stage = stage, .error = std::move( e ) } };
}

// A TDB epoch as UTC text to the millisecond: "2026-11-20T03:14:15.123 UTC".
[[nodiscard]] inline std::string utc_text( const Tdb& t )
{
    const auto tag = time_frames::oem_time_tag( t, "UTC" );
    return tag ? time_frames::format_time_tag( *tag, 3 ) + " UTC" : std::format( "{}", t );
}

[[nodiscard]] inline std::optional< Error > station_error( const StationDescription& s, const std::string& path )
{
    constexpr double quarter = std::numbers::pi / 2.0;
    if ( s.name.empty() )
    {
        return error( path + ".name", "a station needs a name" );
    }
    if ( !( std::fabs( s.latitude ) <= quarter ) )
    {
        return error( path + ".latitude", "from -90 to 90 degrees" );
    }
    if ( !( std::fabs( s.longitude ) <= 2.0 * std::numbers::pi ) || !( std::fabs( s.height ) < 10.0 ) )
    {
        return error( path, "the longitude within a turn, the height within 10 km of the ellipsoid" );
    }
    if ( !( s.mask >= 0.0 ) || !( s.mask < quarter ) )
    {
        return error( path + ".mask", "from 0 to 90 degrees" );
    }
    if ( s.horizon.size() == 1 )
    {
        return error( path + ".horizon", "a horizon needs at least two points" );
    }
    if ( !( s.downlink_frequency >= 0.0 ) )
    {
        return error( path + ".downlink_frequency", "a frequency is positive (0: none)" );
    }
    return std::nullopt;
}

// The description's own checks.
[[nodiscard]] inline std::optional< Error > description_error( const PassesDescription& d )
{
    const PassesOrbitDescription& o = d.orbit;
    if ( o.ephemeris.has_value() == o.previous.has_value() )
    {
        return error( "orbit", "give either ephemeris or previous" );
    }
    if ( o.previous && !o.model )
    {
        return error( "orbit.model", "a prediction from previous needs the run's model" );
    }
    if ( o.previous && ( !( o.duration > 0.0 ) || !( o.duration <= longest_prediction ) ) )
    {
        return error( "orbit.duration", "more than nothing, at most 7 days" );
    }
    if ( !light_time_of( d.light_time ) )
    {
        return error( "light_time", std::format( "'{}': none, receive or transmit", d.light_time ) );
    }
    if ( !( d.step > 0.0 ) || ( d.pointing && !( d.pointing->step > 0.0 ) ) )
    {
        return error( d.pointing && !( d.pointing->step > 0.0 ) ? "pointing.step" : "step", "a step is positive" );
    }
    if ( d.stations.empty() )
    {
        return error( "stations", "at least one station" );
    }
    std::set< std::string > names;
    for ( std::size_t i = 0; i < d.stations.size(); ++i )
    {
        const std::string path = std::format( "stations[{}]", i );
        if ( auto e = station_error( d.stations[i], path ) )
        {
            return e;
        }
        if ( !names.insert( d.stations[i].name ).second )
        {
            return error( path + ".name", std::format( "'{}' twice", d.stations[i].name ) );
        }
    }
    if ( d.window && !( estimation::tdb_of( d.window->start ) < estimation::tdb_of( d.window->end ) ) )
    {
        return error( "window", "the window must end after it starts" );
    }
    return std::nullopt;
}

// The stations as the method takes them: angles wrapped, the horizon sorted by azimuth, an azimuth named once.
[[nodiscard]] inline std::expected< std::vector< Station >, Error > stations_of( const PassesDescription& d )
{
    constexpr double turn = 2.0 * std::numbers::pi;
    std::vector< Station > out;
    for ( std::size_t i = 0; i < d.stations.size(); ++i )
    {
        const StationDescription& s = d.stations[i];
        Station station{ .name = s.name,
                         .place = { .latitude = s.latitude, .longitude = s.longitude, .height = s.height },
                         .mask = s.mask };
        for ( const HorizonPointDescription& h : s.horizon )
        {
            const double azimuth = h.azimuth - turn * std::floor( h.azimuth / turn );
            station.horizon.push_back( time_frames::HorizonPoint{ .azimuth = azimuth, .elevation = h.elevation } );
        }
        std::ranges::sort( station.horizon, {}, &time_frames::HorizonPoint::azimuth );
        if ( std::ranges::adjacent_find( station.horizon, {}, &time_frames::HorizonPoint::azimuth ) !=
             station.horizon.end() )
        {
            return std::unexpected{ error( std::format( "stations[{}].horizon", i ), "an azimuth named twice" ) };
        }
        out.push_back( std::move( station ) );
    }
    return out;
}

// The Earth orientation of the description over [ start, end ], its files recorded as inputs.
[[nodiscard]] inline std::expected< time_frames::EarthOrientation, Error > earth_orientation_of(
    const dynamics::EarthOrientationDescription& eo, const std::filesystem::path& base, const Tdb& start,
    const Tdb& end, std::vector< InputRecord >& inputs )
{
    if ( eo.precession_nutation.size() != 3 )
    {
        return std::unexpected{ error(
            "earth_orientation.precession_nutation", "needs the three IERS tables 5.2a, 5.2b, 5.2d" ) };
    }
    std::vector< std::filesystem::path > files;
    for ( const auto& f : eo.precession_nutation )
    {
        auto r = run_impl::input( "precession_nutation", f, base );
        if ( !r )
        {
            return std::unexpected{ error( "earth_orientation.precession_nutation", r.error().message ) };
        }
        files.push_back( r->path );
        inputs.push_back( std::move( *r ) );
    }
    auto eop_record = run_impl::input( "eop", eo.eop, base );
    if ( !eop_record )
    {
        return std::unexpected{ error( "earth_orientation.eop", eop_record.error().message ) };
    }
    const auto series = time_frames::read_cip_series( files[0], files[1], files[2] );
    const auto eop = time_frames::read_finals2000a( eop_record->path );
    inputs.push_back( std::move( *eop_record ) );
    if ( !series || !eop )
    {
        return std::unexpected{ error(
            series ? "earth_orientation.eop" : "earth_orientation.precession_nutation",
            series ? eop.error().message : series.error().message ) };
    }
    auto table = time_frames::build_earth_orientation(
        *series, *eop, time_frames::LeapSecondTable::iers(), start - Duration::from_days( 1 ),
        end + Duration::from_days( 1 ) );
    if ( !table )
    {
        return std::unexpected{ error( "earth_orientation", table.error().message ) };
    }
    return std::move( *table );
}

// The orbit's OEM and what it rests on.
// NOLINTBEGIN(readability-redundant-member-init)
struct Source
{
    time_frames::Oem oem{};
    std::unique_ptr< dynamics::Model > model{};             // the prediction's: its Earth orientation
    std::optional< time_frames::EarthOrientation > table{}; // the description's
    std::optional< double > sigma_end{};
    std::filesystem::path written{};
    std::string kind{};
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline std::expected< std::pair< Tdb, Tdb >, Error > span_of( const time_frames::Oem& oem )
{
    const auto o = Orbit::of( oem, time_frames::EarthOrientationTable{} );
    if ( !o )
    {
        return std::unexpected{ error( "orbit", o.error().message ) };
    }
    return std::pair{ o->segments().front().start, o->segments().back().stop };
}

[[nodiscard]] inline std::expected< Source, PassesFailure > from_ephemeris(
    const PassesDescription& d, const std::filesystem::path& base, std::vector< InputRecord >& inputs )
{
    auto record = run_impl::input( "ephemeris", d.orbit.ephemeris.value_or( std::filesystem::path{} ), base );
    if ( !record )
    {
        return failed( PassesStage::Orbit, error( "orbit.ephemeris", record.error().message ) );
    }
    auto oem = time_frames::read_oem( record->path );
    inputs.push_back( std::move( *record ) );
    if ( !oem )
    {
        return failed( PassesStage::Orbit, error( "orbit.ephemeris", oem.error().message ) );
    }
    Source out{ .oem = std::move( *oem ), .kind = "ephemeris" };
    if ( d.earth_orientation )
    {
        const auto span = span_of( out.oem );
        if ( !span )
        {
            return failed( PassesStage::Orbit, span.error() );
        }
        auto table = earth_orientation_of( *d.earth_orientation, base, span->first, span->second, inputs );
        if ( !table )
        {
            return failed( PassesStage::Orbit, table.error() );
        }
        out.table = std::move( *table );
    }
    return out;
}

// The run's prediction settings from its document: the parameters' values, the consider sigmas, the planned burns
// after `from`, each with the mass change recorded (spec 0019 (3)). Not k: the OEM's covariance the continuation
// starts from carries it already.
[[nodiscard]] inline estimation::PredictionSettings settings_of(
    const estimation::RunDocument& run, const Tdb& from, const Tdb& to )
{
    estimation::PredictionSettings s{ .to = to };
    if ( !run.prediction )
    {
        return s;
    }
    const estimation::PredictionRecord& p = *run.prediction;
    for ( const auto& v : p.parameters )
    {
        s.values[v.name] = v.value;
    }
    for ( const auto& c : p.consider )
    {
        s.consider[c.name] = c.sigma;
    }
    for ( const estimation::ManoeuvreRecord& m : run.manoeuvres )
    {
        if ( m.planned && from < m.epoch && m.epoch < to && m.delta_v.size() == 3 )
        {
            Vec3d sigma = Vec3d::Zero();
            if ( m.sigma.size() == 3 )
            {
                sigma = Vec3d{ m.sigma[0], m.sigma[1], m.sigma[2] };
            }
            s.manoeuvres.push_back(
                estimation::Manoeuvre{ .epoch = m.epoch,
                                       .delta_v = Vec3d{ m.delta_v[0], m.delta_v[1], m.delta_v[2] },
                                       .sigma = sigma,
                                       .estimated = false,
                                       .delta_mass = std::min( m.delta_mass, 0.0 ) } );
        }
    }
    return s;
}

// Spec 0019 (5): the mass the run's document has at `from`, the mass after its last burn up to there [kg]; 0 where
// the run models no mass change (the model's mass then).
[[nodiscard]] inline double mass_at( const estimation::RunDocument& run, const Tdb& from )
{
    double mass = 0.0;
    for ( const estimation::ManoeuvreRecord& m : run.manoeuvres )
    {
        if ( !( from < m.epoch ) && m.mass > 0.0 )
        {
            mass = m.mass;
        }
    }
    return mass;
}

// The run's result document and OEM, and the state and covariance where the continued prediction starts.
// NOLINTBEGIN(readability-redundant-member-init)
struct RunStart
{
    estimation::RunDocument run{};
    time_frames::Oem oem{};
    Tdb from{};
    Vec6d x{ Vec6d::Zero() };
    Mat6d covariance{ Mat6d::Zero() };
};
// NOLINTEND(readability-redundant-member-init)

// The first state of the run's OEM at or after its prediction's start `from`: a state of the run's own prediction,
// after any stretch of the fitted arc the OEM begins with (products.oem.start_before_end); the covariance there.
[[nodiscard]] inline std::expected< void, Error > start_at_first_state( RunStart& out, const Tdb& from )
{
    for ( const time_frames::OemSegment& segment : out.oem.segments )
    {
        for ( const time_frames::OemState& state : segment.states )
        {
            const auto t = time_frames::oem_epoch( state.epoch, segment.metadata.time_system );
            if ( !t )
            {
                return std::unexpected{ error( "orbit.previous", t.error().message ) };
            }
            if ( *t < from - Duration::from_microseconds( 1 ) )
            {
                continue;
            }
            if ( time_frames::detail::oem_impl::upper( segment.metadata.ref_frame ) != "GCRF" )
            {
                return std::unexpected{ error( "orbit.previous", "the run's OEM must be in GCRF" ) };
            }
            out.from = *t;
            out.x = state.x;
            if ( segment.covariances.empty() )
            {
                return {};
            }
            const auto c = run_impl::oem_covariance_at( segment, out.from );
            if ( !c )
            {
                return std::unexpected{ error( "orbit.previous", c.error().message ) };
            }
            out.covariance = *c;
            return {};
        }
    }
    return std::unexpected{ error( "orbit.previous", "the run's OEM has no state after its prediction's start" ) };
}

[[nodiscard]] inline std::expected< RunStart, Error > run_start(
    const std::filesystem::path& previous, const std::filesystem::path& base, std::vector< InputRecord >& inputs )
{
    auto record = run_impl::input( "previous", previous, base );
    if ( !record )
    {
        return std::unexpected{ error( "orbit.previous", record.error().message ) };
    }
    const auto text = config::read_file( record->path );
    auto run = text ? estimation::read_result( *text, record->path.string() ) : std::unexpected{ text.error() };
    const std::filesystem::path directory = record->path.parent_path();
    inputs.push_back( std::move( *record ) );
    if ( !run )
    {
        return std::unexpected{ error( "orbit.previous", run.error().message ) };
    }
    if ( !run->prediction || run->products.oem.empty() )
    {
        return std::unexpected{ error( "orbit.previous", "the run made no prediction and OEM to continue" ) };
    }
    auto oem_record = run_impl::input( "previous_oem", run_impl::resolve( run->products.oem, directory ), {} );
    if ( !oem_record )
    {
        return std::unexpected{ error( "orbit.previous", oem_record.error().message ) };
    }
    auto oem = time_frames::read_oem( oem_record->path );
    inputs.push_back( std::move( *oem_record ) );
    if ( !oem )
    {
        return std::unexpected{ error( "orbit.previous", oem.error().message ) };
    }
    const Tdb from = run->prediction.value_or( estimation::PredictionRecord{} ).from;
    RunStart out{ .run = std::move( *run ), .oem = std::move( *oem ) };
    if ( auto r = start_at_first_state( out, from ); !r )
    {
        return std::unexpected{ r.error() };
    }
    return out;
}

// The 3-D position standard deviation at the OEM's last covariance [km].
[[nodiscard]] inline std::optional< double > sigma_at_end( const time_frames::Oem& oem )
{
    std::optional< double > out;
    for ( const time_frames::OemSegment& s : oem.segments )
    {
        if ( !s.covariances.empty() )
        {
            const Mat6d& p = s.covariances.back().matrix;
            out = std::sqrt( std::max( 0.0, p( 0, 0 ) + p( 1, 1 ) + p( 2, 2 ) ) );
        }
    }
    return out;
}

// A run's prediction continued (spec 0022, "The file contract"; spec 0023 revision 5): what is asked, and what it
// gives. Shared by the passes and the TLE.
// NOLINTBEGIN(readability-redundant-member-init)
struct ContinuedRequest
{
    std::filesystem::path previous{};                  // the run's result document
    std::filesystem::path model{};                     // the run's model file
    double duration{ 86400.0 };                        // [s] from the run's prediction start
    std::optional< estimation::OemDescription > oem{}; // none: `file` with the run's object, GCRF and UTC
    std::filesystem::path file{ "orbit.oem" };
};

struct Continued
{
    time_frames::Oem oem{};
    std::unique_ptr< dynamics::Model > model{};
    std::filesystem::path written{};
    Tdb from{};
    Tdb to{};
};
// NOLINTEND(readability-redundant-member-init)

// The run's prediction continued for `duration` from its start and written as an OEM into `directory`. The stage of
// a failure is the passes': description (the duration), orbit (the run's files), model, prediction or products.
[[nodiscard]] inline std::expected< Continued, PassesFailure > continued_prediction(
    const ContinuedRequest& request, const std::filesystem::path& base, const std::filesystem::path& directory,
    std::vector< InputRecord >& inputs )
{
    auto start = run_start( request.previous, base, inputs );
    if ( !start )
    {
        return failed( PassesStage::Orbit, start.error() );
    }
    const auto duration = run_impl::duration( request.duration, "orbit.duration" );
    if ( !duration )
    {
        return failed( PassesStage::Description, duration.error() );
    }
    const Tdb to = start->from + *duration;
    auto loaded = run_impl::load(
        run_impl::resolve( request.model, base ),
        { .start = start->from - Duration::from_days( 2 ), .end = to + Duration::from_days( 1 ) } );
    if ( !loaded )
    {
        return failed( PassesStage::Model, loaded.error() );
    }
    std::ranges::move( loaded->inputs, std::back_inserter( inputs ) );
    const auto settings = settings_of( start->run, start->from, to );
    const estimation::StateStart state{ .epoch = start->from,
                                        .x = start->x,
                                        .covariance = start->covariance,
                                        .parameters = {},
                                        .mass = mass_at( start->run, start->from ) };
    const auto predicted = estimation::predict_from_state( *loaded->model, state, settings );
    if ( !predicted )
    {
        return failed( PassesStage::Prediction, predicted.error() );
    }
    estimation::OemDescription description;
    if ( request.oem )
    {
        description = *request.oem;
    }
    else
    {
        const auto& m = start->oem.segments.front().metadata;
        description =
            estimation::OemDescription{ .file = request.file,
                                        .object_name = m.object_name,
                                        .object_id = m.object_id.empty() ? std::string{ "UNKNOWN" } : m.object_id,
                                        .originator = std::string{ product_originator } };
    }
    auto file = run_impl::write_oem_product(
        description, *predicted, directory, start->from, start->from, settings.manoeuvres );
    if ( !file )
    {
        return failed( PassesStage::Products, file.error() );
    }
    auto oem = time_frames::read_oem( *file );
    if ( !oem )
    {
        return failed( PassesStage::Products, error( "products.oem", oem.error().message ) );
    }
    return Continued{
        .oem = std::move( *oem ), .model = std::move( loaded->model ), .written = *file, .from = start->from, .to = to
    };
}

[[nodiscard]] inline std::expected< Source, PassesFailure > from_prediction(
    const PassesDescription& d, const std::filesystem::path& base, const std::filesystem::path& directory,
    std::vector< InputRecord >& inputs )
{
    auto continued = continued_prediction(
        ContinuedRequest{ .previous = d.orbit.previous.value_or( std::filesystem::path{} ),
                          .model = d.orbit.model.value_or( std::filesystem::path{} ),
                          .duration = d.orbit.duration,
                          .oem = d.products.oem },
        base, directory, inputs );
    if ( !continued )
    {
        return std::unexpected{ continued.error() };
    }
    Source out{ .oem = std::move( continued->oem ),
                .model = std::move( continued->model ),
                .written = continued->written,
                .kind = "prediction" };
    out.sigma_end = sigma_at_end( out.oem );
    if ( d.earth_orientation )
    {
        auto table = earth_orientation_of( *d.earth_orientation, base, continued->from, continued->to, inputs );
        if ( !table )
        {
            return failed( PassesStage::Orbit, table.error() );
        }
        out.table = std::move( *table );
    }
    return out;
}

[[nodiscard]] inline std::optional< time_frames::EarthOrientationTable > table_of( const Source& s )
{
    if ( s.table )
    {
        return s.table->view();
    }
    if ( s.model && s.model->description().earth_orientation )
    {
        return s.model->earth_orientation();
    }
    return std::nullopt;
}

[[nodiscard]] inline PassRecord record_of( const Pass& p )
{
    return PassRecord{ .aos = p.aos ? utc_text( p.aos->epoch ) : std::string{},
                       .tca = utc_text( p.highest.epoch ),
                       .los = p.los ? utc_text( p.los->epoch ) : std::string{},
                       .start = utc_text( p.start.epoch ),
                       .end = utc_text( p.end.epoch ),
                       .start_azimuth = p.start.azimuth,
                       .tca_azimuth = p.highest.azimuth,
                       .end_azimuth = p.end.azimuth,
                       .max_elevation = p.highest.elevation,
                       .min_range = p.closest.range,
                       .duration = ( p.end.epoch - p.start.epoch ).to_seconds(),
                       .cut_start = !p.aos,
                       .cut_end = !p.los };
}

// Spec 0022 increment 3: the pointing table, every pass on a grid from its start, its end the last row; degrees,
// km, km/s, s, Hz; the Doppler where the station has a downlink frequency.
[[nodiscard]] inline std::expected< std::string, Error > pointing_table(
    const Orbit& orbit, const std::vector< Station >& stations, const std::vector< std::vector< Pass > >& passes,
    const PassesDescription& d, LightTime light_time )
{
    constexpr double deg = 180.0 / std::numbers::pi;
    std::string out = "station,epoch,azimuth_deg,elevation_deg,range_km,range_rate_km_s,light_time_s,doppler_hz\n";
    const Duration step = seconds_of( d.pointing.value_or( PointingDescription{} ).step );
    for ( std::size_t i = 0; i < stations.size(); ++i )
    {
        const double frequency = d.stations[i].downlink_frequency;
        for ( const Pass& p : passes[i] )
        {
            std::size_t hint = orbit.covering( p.start.epoch, 0 ).value_or( 0 );
            for ( Tdb t = p.start.epoch;; t = t + step )
            {
                const bool last = !( t < p.end.epoch );
                const Tdb at = last ? p.end.epoch : t;
                hint = orbit.covering( at, hint ).value_or( hint );
                const auto point = look_at( orbit, stations[i], hint, at, light_time );
                if ( !point )
                {
                    return std::unexpected{ point.error() };
                }
                const std::string doppler =
                    frequency > 0.0
                        ? std::format( "{:.3f}", time_frames::doppler_shift( point->range_rate, frequency ) )
                        : std::string{};
                out += std::format(
                    "{},{},{:.6f},{:.6f},{:.6f},{:.9f},{:.12f},{}\n", stations[i].name, utc_text( at ),
                    point->azimuth * deg, point->elevation * deg, point->range, point->range_rate, point->light_time,
                    doppler );
                if ( last )
                {
                    break;
                }
            }
        }
    }
    return out;
}

} // namespace detail::passes_run_impl

// The passes of a description (spec 0022 increments 2 and 3), their products written.
[[nodiscard]] std::expected< PassesResult, PassesFailure > passes_staged(
    const PassesDescription& d, const PassesOptions& options = {} );

// The name of the error document in the products' directory.
inline constexpr std::string_view passes_error_document_name = "error.json";

// A passes file read and run; a failure leaves error.json in the products' directory (spec 0018 increment 4) and
// removes a passes document left there by an earlier run, a success removes an earlier error.json.
[[nodiscard]] std::expected< PassesResult, PassesFailure > passes_file_reporting(
    const std::filesystem::path& file, const std::optional< std::filesystem::path >& products_directory = {} );

} // namespace lunorbit::products
