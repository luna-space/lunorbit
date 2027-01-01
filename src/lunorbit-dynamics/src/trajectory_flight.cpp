// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/trajectory_flight.hpp.
#include "lunorbit/dynamics/host/trajectory_flight.hpp"

#include <algorithm>
#include <expected>
#include <format>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/host/config/codec.hpp"

namespace lunorbit::dynamics
{

namespace
{

using Models = std::shared_ptr< const std::vector< detail::flight_impl::FlownModel > >;

// What named axes are read from: one dynamics' model without the terms that need a mass, and the axes' own files.
struct AxesModels
{
    Model model;
    detail::flight_impl::RotatingChains chains;
};

} // namespace

struct FlightModels::Kept
{
    static constexpr std::size_t capacity = 8; // lists of dynamics: a tool's legs and its solve, the oldest forgotten
    // Universes: a tool's own and those made from it (the resolved one, a copy with axes added, an answer's), which
    // share one store (Python's universes, spec 0042 section 4.5); the one used longest ago forgotten.
    static constexpr std::size_t universes = 4;

    // One thing kept. Who asks first builds it under the slot's own lock, outside the store's, so that the store is
    // free meanwhile for what others ask (a model's build reads its files: hundreds of flights' time); who asks for
    // the same meanwhile waits for it. A build that failed is not kept: the next one asking builds again.
    template< typename T >
    struct Slot
    {
        std::mutex mutex;
        std::optional< T > built{};
    };
    struct Flown
    {
        std::string spacecraft;
        std::vector< std::string > dynamics;
        bool massless{ false }; // no term of its dynamics has a mass: used again at any reference mass
        double reference_mass{ 0.0 };
        std::shared_ptr< Slot< Models > > models;
    };
    struct Axes
    {
        std::string dynamics;
        std::shared_ptr< Slot< std::shared_ptr< const AxesModels > > > models;
    };
    using Ephemerides = Slot< std::shared_ptr< const time_frames::SpkKernels > >;
    // One universe's.
    // NOLINTBEGIN(readability-redundant-member-init)
    struct Of
    {
        UniverseDescription universe;
        std::vector< Flown > flown{};
        std::vector< Axes > axes{};
        std::shared_ptr< Ephemerides > ephemerides{ std::make_shared< Ephemerides >() };
    };
    // NOLINTEND(readability-redundant-member-init)

    std::mutex mutex;       // the lists' alone: never held over a build
    std::vector< Of > kept; // the one used last at the end

    // With the lock held: what is kept of this universe, nothing yet where it is new or was forgotten. The reference
    // holds until the lock is released.
    [[nodiscard]] Of& in( const UniverseDescription& u )
    {
        const auto found = std::ranges::find_if( kept, [&]( const Of& o ) { return config::same( o.universe, u ); } );
        if ( found != kept.end() )
        {
            std::rotate( found, found + 1, kept.end() );
            return kept.back();
        }
        if ( kept.size() == universes )
        {
            kept.erase( kept.begin() );
        }
        kept.push_back( Of{ .universe = u } );
        return kept.back();
    }
};

FlightModels::FlightModels()
    : kept_( std::make_unique< Kept >() )
{
}

FlightModels::~FlightModels() = default;

namespace
{

// What a slot keeps, built by `build` where it has nothing yet (FlightModels::Kept::Slot).
template< typename T, typename Build >
[[nodiscard]] std::expected< T, Error > kept_or_built( FlightModels::Kept::Slot< T >& slot, const Build& build )
{
    const std::scoped_lock lock{ slot.mutex };
    if ( slot.built )
    {
        return *slot.built;
    }
    std::expected< T, Error > made = build();
    if ( made )
    {
        slot.built = *made;
    }
    return made;
}

[[nodiscard]] std::expected< Models, Error > built_models(
    const UniverseDescription& universe, const TrajectoryDescription& t, double reference_mass, bool partials )
{
    auto models = detail::flight_impl::build_models( universe, t, reference_mass, partials );
    if ( !models )
    {
        return std::unexpected{ std::move( models.error() ) };
    }
    return std::make_shared< const std::vector< detail::flight_impl::FlownModel > >( std::move( *models ) );
}

// A flight's models: built, or those kept where nothing they are built from has changed. Kept ones always have what the
// partials need (the terms with a mass as a model of their own), so that a flight with partials finds them too.
[[nodiscard]] std::expected< Models, Error > models_of(
    const UniverseDescription& universe, const TrajectoryDescription& t, double reference_mass, bool partials,
    const std::shared_ptr< FlightModels >& keeper )
{
    if ( !keeper )
    {
        return built_models( universe, t, reference_mass, partials );
    }
    std::vector< std::string > dynamics;
    for ( const TimelineEntry& a : t.timeline )
    {
        if ( a.type == EntryType::Flight && std::ranges::find( dynamics, a.dynamics.name ) == dynamics.end() )
        {
            dynamics.push_back( a.dynamics.name );
        }
    }
    // The reference mass is a model's only where a term has a mass (flown_model): a dynamics without one is used again
    // at any mass, as a capture's alignments move it at every flight (spec 0041 section 4.3).
    const bool massless = std::ranges::none_of(
        dynamics,
        [&]( const std::string& name )
        {
            const auto found = std::ranges::find( universe.dynamics, name, &UniverseDynamics::name );
            return found != universe.dynamics.end() &&
                   std::ranges::any_of( found->forces, detail::flight_impl::has_mass );
        } );
    std::shared_ptr< FlightModels::Kept::Slot< Models > > slot;
    {
        FlightModels::Kept& store = keeper->kept();
        const std::scoped_lock lock{ store.mutex };
        FlightModels::Kept::Of& kept = store.in( universe );
        const auto found = std::ranges::find_if(
            kept.flown,
            [&]( const FlightModels::Kept::Flown& f )
            {
                return f.spacecraft == t.spacecraft.name && f.dynamics == dynamics &&
                       ( f.massless || config::same( f.reference_mass, reference_mass ) );
            } );
        if ( found != kept.flown.end() )
        {
            slot = found->models;
        }
        else
        {
            if ( kept.flown.size() == FlightModels::Kept::capacity )
            {
                kept.flown.erase( kept.flown.begin() );
            }
            slot = std::make_shared< FlightModels::Kept::Slot< Models > >();
            kept.flown.push_back(
                { .spacecraft = t.spacecraft.name,
                  .dynamics = std::move( dynamics ),
                  .massless = massless,
                  .reference_mass = reference_mass,
                  .models = slot } );
        }
    }
    return kept_or_built( *slot, [&] { return built_models( universe, t, reference_mass, true ); } );
}

[[nodiscard]] std::expected< std::shared_ptr< const AxesModels >, Error > built_axes(
    const UniverseDescription& universe, std::string_view dynamics )
{
    auto d = model_description( universe, dynamics );
    if ( !d )
    {
        return std::unexpected{ d.error() };
    }
    std::erase_if( d->dynamics.forces, detail::flight_impl::has_mass );
    auto model = build( std::move( *d ) );
    if ( !model )
    {
        return std::unexpected{ model.error() };
    }
    detail::flight_impl::RotatingChains chains( universe, *model );
    return std::make_shared< const AxesModels >(
        AxesModels{ .model = std::move( *model ), .chains = std::move( chains ) } );
}

[[nodiscard]] std::expected< std::shared_ptr< const AxesModels >, Error > axes_of(
    const UniverseDescription& universe, std::string_view dynamics, FlightModels* models )
{
    if ( models == nullptr )
    {
        return built_axes( universe, dynamics );
    }
    std::shared_ptr< FlightModels::Kept::Slot< std::shared_ptr< const AxesModels > > > slot;
    {
        FlightModels::Kept& store = models->kept();
        const std::scoped_lock lock{ store.mutex };
        FlightModels::Kept::Of& kept = store.in( universe );
        const auto found = std::ranges::find( kept.axes, dynamics, &FlightModels::Kept::Axes::dynamics );
        if ( found != kept.axes.end() )
        {
            slot = found->models;
        }
        else
        {
            slot = std::make_shared< FlightModels::Kept::Slot< std::shared_ptr< const AxesModels > > >();
            kept.axes.push_back( { .dynamics = std::string{ dynamics }, .models = slot } ); // one a dynamics at most
        }
    }
    return kept_or_built( *slot, [&] { return built_axes( universe, dynamics ); } );
}

} // namespace

std::expected< std::shared_ptr< const detail::flight_impl::FlownModel >, Error > kept_model(
    const UniverseDescription& universe, const TrajectoryDescription& t, std::string_view dynamics,
    double reference_mass, const std::shared_ptr< FlightModels >& models )
{
    auto found = models_of( universe, t, reference_mass, false, models );
    if ( !found )
    {
        return std::unexpected{ std::move( found.error() ) };
    }
    const auto m = std::ranges::find( **found, dynamics, &detail::flight_impl::FlownModel::name );
    if ( m == ( *found )->end() )
    {
        return std::unexpected{ detail::universe_impl::error(
            "timeline", std::format( "no arc is flown in {}", dynamics ) ) };
    }
    return std::shared_ptr< const detail::flight_impl::FlownModel >( *found, &*m );
}

std::expected< std::shared_ptr< const Model >, Error > dynamics_model(
    const UniverseDescription& universe, std::string_view dynamics, std::string_view spacecraft, double mass,
    const std::shared_ptr< FlightModels >& models )
{
    if ( std::ranges::find( universe.dynamics, dynamics, &UniverseDynamics::name ) == universe.dynamics.end() )
    {
        return std::unexpected{ detail::universe_impl::not_found(
            "dynamics", "dynamics", dynamics, universe.dynamics ) };
    }
    // One arc in flight in the dynamics: what a flight's models are kept by (models_of).
    TrajectoryDescription t{ .spacecraft = { .name = std::string{ spacecraft } }, .timeline = {} };
    t.timeline.push_back( TimelineEntry{ .type = EntryType::Flight, .dynamics = { .name = std::string{ dynamics } } } );
    auto flown = kept_model( universe, t, dynamics, mass, models );
    if ( !flown )
    {
        return std::unexpected{ std::move( flown.error() ) };
    }
    return std::shared_ptr< const Model >( *flown, &( *flown )->model );
}

std::expected< std::shared_ptr< const Model >, Error > axes_model(
    const UniverseDescription& universe, std::string_view dynamics, const std::shared_ptr< FlightModels >& models )
{
    if ( std::ranges::find( universe.dynamics, dynamics, &UniverseDynamics::name ) == universe.dynamics.end() )
    {
        return std::unexpected{ detail::universe_impl::not_found(
            "dynamics", "dynamics", dynamics, universe.dynamics ) };
    }
    auto found = axes_of( universe, dynamics, models.get() );
    if ( !found )
    {
        return std::unexpected{ std::move( found.error() ) };
    }
    return std::shared_ptr< const Model >( *found, &( *found )->model );
}

std::expected< std::shared_ptr< const time_frames::SpkKernels >, Error > kept_ephemerides(
    const UniverseDescription& universe, FlightModels& models )
{
    std::shared_ptr< FlightModels::Kept::Ephemerides > slot;
    {
        FlightModels::Kept& store = models.kept();
        const std::scoped_lock lock{ store.mutex };
        slot = store.in( universe ).ephemerides;
    }
    return kept_or_built( *slot, [&] { return read_ephemerides( universe ); } );
}

std::expected< TrajectoryFlight, std::vector< Error > > fly_trajectory(
    const UniverseDescription& universe, const TrajectoryDescription& t, const FlightSettings& settings )
{
    namespace impl = detail::flight_impl;
    std::vector< Error > errors = check_trajectory( t, universe );
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    auto plan = arc_plan( t );
    if ( !plan )
    {
        return std::unexpected{ std::move( plan.error() ) };
    }
    const auto found = models_of(
        universe, t, impl::state_at( t, plan->states.front() ).mass.value, settings.partials, settings.models );
    if ( !found )
    {
        return std::unexpected{ std::vector< Error >{ found.error() } };
    }
    const std::vector< impl::FlownModel >& models = **found;
    TrajectoryColumns columns = trajectory_columns( universe, t );
    // Spec 0042 section 4.3 (part 3): the columns asked beyond the variables.
    impl::AskedColumns asked;
    if ( settings.partials )
    {
        auto named = impl::asked_columns( t, models, settings.columns, columns );
        if ( !named )
        {
            return std::unexpected{ std::move( named.error() ) };
        }
        asked = std::move( *named );
    }
    else if ( !settings.columns.empty() )
    {
        return std::unexpected{ std::vector< Error >{
            impl::error( "columns", "columns are asked of a flight with partials (FlightSettings::partials)" ) } };
    }
    const auto arcs = impl::arc_setups( universe, t, *plan, models, columns, asked.parameters );
    if ( !arcs )
    {
        return std::unexpected{ arcs.error() };
    }
    const std::vector< impl::ArcSetup >& setups = *arcs;
    // Spec 0036 section 5: the changes of centre along the chains and at the meetings.
    const auto changes = impl::centre_changes( universe, t, *plan, models, setups );
    if ( !changes )
    {
        return std::unexpected{ changes.error() };
    }
    const auto states = impl::boundary_states( universe, t, *plan, models, columns, settings.partials );
    if ( !states )
    {
        return std::unexpected{ states.error() };
    }

    std::vector< std::optional< FlownArc > > flights( plan->arcs.size() );
    std::vector< std::vector< impl::PieceRecord > > records( plan->arcs.size() );
    std::vector< std::optional< Error > > failed( plan->chains.size() );
    impl::for_each_task(
        plan->chains.size(), settings.threads,
        [&]( std::size_t c )
        {
            impl::fly_chain(
                *states, plan->chains[c], changes->chains[c], setups, settings, flights, records, failed[c] );
        } );
    for ( const auto& e : failed )
    {
        if ( e )
        {
            errors.push_back( *e );
        }
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }

    TrajectoryFlight out;
    for ( auto& f : flights )
    {
        out.arcs.push_back( std::move( f ).value_or( FlownArc{} ) );
    }
    std::vector< impl::PlaceFlight > places( plan->arcs.size() );
    if ( errors = impl::flown_places( t, setups, settings, out.arcs, places ); !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    std::vector< std::vector< EndPartials > > place_rows( plan->arcs.size() );
    if ( settings.partials )
    {
        std::vector< impl::ArcEndRows > rows;
        if ( auto failures =
                 impl::flight_partials( *plan, *states, *changes, models, setups, settings, records, out.arcs, rows );
             !failures.empty() )
        {
            return std::unexpected{ std::move( failures ) };
        }
        if ( auto failures = impl::place_partials( setups, settings, rows, out.arcs, places, place_rows );
             !failures.empty() )
        {
            return std::unexpected{ std::move( failures ) };
        }
    }
    impl::place_results( settings, places, place_rows, out.arcs );
    auto meetings = impl::meeting_gaps( t, *plan, *states, changes->meetings, settings.partials, out.arcs );
    if ( !meetings )
    {
        return std::unexpected{ std::move( meetings.error() ) };
    }
    out.meetings = std::move( *meetings );
    out.variables = columns.variables;
    out.columns = std::move( asked.names );
    return out;
}

std::expected< std::vector< Mat6d >, Error > axes_transforms(
    const UniverseDescription& universe, std::string_view axes, std::string_view dynamics,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models )
{
    namespace impl = detail::flight_impl;
    if ( axes == icrf_axes )
    {
        return std::vector< Mat6d >( epochs.size(), Mat6d{ Mat6d::Identity() } );
    }
    if ( detail::trajectory_impl::named( universe.axes, axes ) == nullptr )
    {
        return std::unexpected{ detail::universe_impl::not_found( "axes", "axes", axes, universe.axes ) };
    }
    const auto found = axes_of( universe, dynamics, models.get() );
    if ( !found )
    {
        return std::unexpected{ found.error() };
    }
    const AxesModels& m = **found;
    const auto view =
        impl::axes_view( universe, config::Ref< UniverseAxes >{ std::string{ axes } }, m.model, m.chains, "axes" );
    if ( !view )
    {
        return std::unexpected{ view.error() };
    }
    std::vector< Mat6d > out;
    out.reserve( epochs.size() );
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        const auto a = impl::state_axes( *view, epochs[k], false, std::format( "epochs[{}]", k ) );
        if ( !a )
        {
            return std::unexpected{ a.error() };
        }
        Mat6d t = Mat6d::Zero();
        t.topLeftCorner< 3, 3 >() = a->rows;
        t.bottomLeftCorner< 3, 3 >() = a->rate;
        t.bottomRightCorner< 3, 3 >() = a->rows;
        out.push_back( t );
    }
    return out;
}

std::expected< std::vector< Vec6d >, Error > body_states(
    const UniverseDescription& universe, std::string_view body, std::string_view center, std::string_view axes,
    std::string_view dynamics, std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models )
{
    std::shared_ptr< const time_frames::SpkKernels > kernels;
    if ( models )
    {
        auto kept = kept_ephemerides( universe, *models );
        if ( !kept )
        {
            return std::unexpected{ std::move( kept.error() ) };
        }
        kernels = std::move( *kept );
    }
    auto states = body_states( universe, body, center, epochs, {}, std::move( kernels ) );
    if ( !states || axes == icrf_axes )
    {
        return states;
    }
    const auto transforms = axes_transforms( universe, axes, dynamics, epochs, models );
    if ( !transforms )
    {
        return std::unexpected{ transforms.error() };
    }
    for ( std::size_t k = 0; k < states->size(); ++k )
    {
        ( *states )[k] = ( *transforms )[k] * Vec6d{ ( *states )[k] };
    }
    return states;
}

namespace
{

// The inverse of [ R 0 ; R_dot R ], which is [ R^T 0 ; R_dot^T R^T ]: R_dot R^T + R R_dot^T = 0.
[[nodiscard]] Mat6d inverse_transform( const Mat6d& t )
{
    Mat6d out = Mat6d::Zero();
    out.topLeftCorner< 3, 3 >() = t.topLeftCorner< 3, 3 >().transpose();
    out.bottomLeftCorner< 3, 3 >() = t.bottomLeftCorner< 3, 3 >().transpose();
    out.bottomRightCorner< 3, 3 >() = t.topLeftCorner< 3, 3 >().transpose();
    return out;
}

// An error of axes_transforms at its `axes`, at the argument that named them.
[[nodiscard]] Error at_argument( Error e, std::string_view key )
{
    if ( e.path == "axes" )
    {
        e.path = std::string{ key };
    }
    return e;
}

// A point of point_states: a body, or a station on its body at its place there [km].
struct StatePoint
{
    std::string_view body;
    const UniverseStation* station{ nullptr };
    Vec3d site{ Vec3d::Zero() };
};

[[nodiscard]] std::expected< StatePoint, Error > state_point(
    const UniverseDescription& universe, std::string_view name, std::string_view key )
{
    namespace impl = detail::universe_impl;
    if ( detail::trajectory_impl::named( universe.bodies, name ) != nullptr )
    {
        return StatePoint{ .body = name };
    }
    const UniverseStation* s = detail::trajectory_impl::named( universe.stations, name );
    if ( s == nullptr )
    {
        std::vector< std::string > names;
        std::string bodies;
        std::string stations;
        for ( const UniverseBody& b : universe.bodies )
        {
            bodies += bodies.empty() ? b.name : ", " + b.name;
            names.push_back( b.name );
        }
        for ( const UniverseStation& e : universe.stations )
        {
            stations += stations.empty() ? e.name : ", " + e.name;
            names.push_back( e.name );
        }
        return std::unexpected{ impl::error(
            std::string{ key },
            std::format(
                "no body or station named '{}' (bodies: {}; stations: {}){}", name, bodies.empty() ? "none" : bodies,
                stations.empty() ? "none" : stations, config::did_you_mean( name, names ) ) ) };
    }
    const UniverseBody* b = detail::trajectory_impl::named( universe.bodies, s->body.name );
    if ( b == nullptr || !b->shape )
    {
        return std::unexpected{ impl::error(
            std::string{ key },
            std::format(
                "the station '{}' stands on its body's shape, and {} has none here: resolving the universe checks it",
                s->name, s->body.name ) ) };
    }
    return StatePoint{ .body = s->body.name,
                       .station = s,
                       .site = time_frames::station_position(
                           time_frames::Geodetic< double >{
                               .latitude = s->latitude, .longitude = s->longitude, .height = s->height },
                           time_frames::StationEllipsoid{ .equatorial_radius = b->shape->equatorial_radius,
                                                          .flattening = b->shape->flattening } ) };
}

} // namespace

std::expected< std::vector< Mat6d >, Error > axes_between(
    const UniverseDescription& universe, std::string_view source, std::string_view target, std::string_view dynamics,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models )
{
    const auto from = axes_transforms( universe, source, dynamics, epochs, models );
    if ( !from )
    {
        return std::unexpected{ at_argument( from.error(), "source" ) };
    }
    auto to = axes_transforms( universe, target, dynamics, epochs, models );
    if ( !to )
    {
        return std::unexpected{ at_argument( to.error(), "target" ) };
    }
    if ( source == target )
    {
        return std::vector< Mat6d >( epochs.size(), Mat6d{ Mat6d::Identity() } );
    }
    if ( source != icrf_axes )
    {
        for ( std::size_t k = 0; k < to->size(); ++k )
        {
            ( *to )[k] = ( *to )[k] * inverse_transform( ( *from )[k] );
        }
    }
    return to;
}

std::expected< std::vector< Vec6d >, Error > point_states(
    const UniverseDescription& universe, std::string_view point, std::string_view center, std::string_view axes,
    std::string_view dynamics, std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models )
{
    const auto p = state_point( universe, point, "point" );
    if ( !p )
    {
        return std::unexpected{ p.error() };
    }
    const auto c = state_point( universe, center, "center" );
    if ( !c )
    {
        return std::unexpected{ c.error() };
    }
    if ( p->station == nullptr && c->station == nullptr )
    {
        return body_states( universe, point, center, axes, dynamics, epochs, models );
    }
    // (2): the bodies' part from the ephemerides, turned into the axes; none where both stand on one body.
    std::vector< Vec6d > out( epochs.size(), Vec6d{ Vec6d::Zero() } );
    if ( p->body != c->body )
    {
        auto bodies = body_states( universe, p->body, c->body, axes, dynamics, epochs, models );
        if ( !bodies )
        {
            return bodies;
        }
        out = std::move( *bodies );
    }
    // (1): each station's place, fixed in its own axes, taken into the axes asked: as it is where they are its own.
    const auto add = [&]( const StatePoint& s, double sign ) -> std::expected< void, Error >
    {
        if ( s.station == nullptr )
        {
            return {};
        }
        Vec6d fixed = Vec6d::Zero();
        fixed.head< 3 >() = s.site;
        const auto between = axes_between( universe, s.station->axes.name, axes, dynamics, epochs, models );
        if ( !between )
        {
            Error e = between.error();
            if ( e.path == "target" )
            {
                e.path = "axes";
            }
            else if ( e.path == "source" )
            {
                e.path = std::format( "stations.{}.axes", s.station->name );
            }
            return std::unexpected{ std::move( e ) };
        }
        for ( std::size_t k = 0; k < out.size(); ++k )
        {
            out[k] += sign * Vec6d{ ( *between )[k] * fixed };
        }
        return {};
    };
    if ( const auto added = add( *p, 1.0 ); !added )
    {
        return std::unexpected{ added.error() };
    }
    if ( const auto added = add( *c, -1.0 ); !added )
    {
        return std::unexpected{ added.error() };
    }
    return out;
}

namespace
{

// An orbit's own six numbers (orbit_state) with its centre's gm: its form checked, the centre one of the universe's
// bodies, its gm there for elements and an asymptote.
[[nodiscard]] std::expected< Vec6d, Error > orbit_numbers(
    const UniverseDescription& universe, const OrbitDescription& orbit )
{
    std::vector< Error > errors;
    detail::trajectory_impl::check_orbit_form( orbit, "orbit", errors );
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors.front() ) };
    }
    const std::string& name = orbit_center( orbit ).name;
    const UniverseBody* body = detail::trajectory_impl::named( universe.bodies, name );
    if ( body == nullptr )
    {
        return std::unexpected{ detail::universe_impl::not_found( "body", "orbit.center", name, universe.bodies ) };
    }
    if ( !body->gm && !std::holds_alternative< CartesianOrbit >( orbit ) )
    {
        return std::unexpected{ detail::universe_impl::error(
            "orbit.center",
            std::format(
                "{} has no gm, which elements about it need: give gm on the body, or resolve the universe", name ) ) };
    }
    return orbit_state( orbit, body->gm.value_or( 0.0 ) );
}

// (9)'s first line: the orbit's six numbers from its frame into ICRF's axes at each epoch, in a control point's own
// expressions (detail::flight_impl::boundary_state), so that the bits are a flight's.
[[nodiscard]] std::expected< std::vector< Vec6d >, Error > orbit_in_icrf(
    const UniverseDescription& universe, const OrbitDescription& orbit, const Vec6d& local, std::string_view dynamics,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs, FlightModels* models )
{
    namespace impl = detail::flight_impl;
    std::vector< Vec6d > out( epochs.size(), local );
    const config::Ref< UniverseAxes >& frame = orbit_frame( orbit );
    if ( frame.name == icrf_axes )
    {
        return out;
    }
    if ( detail::trajectory_impl::named( universe.axes, frame.name ) == nullptr )
    {
        return std::unexpected{ detail::universe_impl::not_found( "axes", "orbit.frame", frame.name, universe.axes ) };
    }
    const auto found = axes_of( universe, dynamics, models );
    if ( !found )
    {
        return std::unexpected{ found.error() };
    }
    const AxesModels& m = **found;
    const auto view = impl::axes_view( universe, frame, m.model, m.chains, "orbit.frame" );
    if ( !view )
    {
        return std::unexpected{ view.error() };
    }
    const bool relative = relative_velocity( orbit );
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        const auto a = impl::state_axes( *view, epochs[k], relative, std::format( "epochs[{}]", k ) );
        if ( !a )
        {
            return std::unexpected{ a.error() };
        }
        out[k].head< 3 >() = a->rows.transpose() * Vec3d{ local.head< 3 >() };
        out[k].tail< 3 >() = a->rows.transpose() * Vec3d{ local.tail< 3 >() };
        if ( relative )
        {
            out[k].tail< 3 >() += a->rate.transpose() * Vec3d{ local.head< 3 >() }; // spec 0032 section 10.1 (1)
        }
    }
    return out;
}

} // namespace

std::expected< std::vector< Vec6d >, Error > orbit_states(
    const UniverseDescription& universe, const OrbitDescription& orbit, std::string_view center, std::string_view axes,
    std::string_view dynamics, std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models )
{
    const auto local = orbit_numbers( universe, orbit );
    if ( !local )
    {
        return std::unexpected{ local.error() };
    }
    auto out = orbit_in_icrf( universe, orbit, *local, dynamics, epochs, models.get() );
    if ( !out )
    {
        return out;
    }
    // About another body: the orbit's centre about it, from the ephemerides.
    const std::string& own = orbit_center( orbit ).name;
    if ( !center.empty() && center != own )
    {
        const auto centres = body_states( universe, own, center, icrf_axes, dynamics, epochs, models );
        if ( !centres )
        {
            return std::unexpected{ centres.error() };
        }
        for ( std::size_t k = 0; k < epochs.size(); ++k )
        {
            ( *out )[k] += ( *centres )[k];
        }
    }
    if ( axes != icrf_axes )
    {
        const auto transforms = axes_transforms( universe, axes, dynamics, epochs, models );
        if ( !transforms )
        {
            return std::unexpected{ transforms.error() };
        }
        for ( std::size_t k = 0; k < epochs.size(); ++k )
        {
            ( *out )[k] = ( *transforms )[k] * Vec6d{ ( *out )[k] };
        }
    }
    return out;
}

} // namespace lunorbit::dynamics
