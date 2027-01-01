// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in the headers below.
#include <array>
#include <variant>

#include "lunorbit/dynamics/host/arc_plan.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"

namespace lunorbit::dynamics
{

std::vector< Error > check_trajectory( const TrajectoryDescription& t, const UniverseDescription& universe )
{
    namespace impl = detail::trajectory_impl;
    std::vector< Error > out;
    const impl::Craft craft{ .found = impl::named( universe.spacecraft, t.spacecraft.name ),
                             .given = !t.spacecraft.name.empty() };
    if ( craft.given && craft.found == nullptr )
    {
        out.push_back(
            impl::error( "spacecraft", impl::unknown( "Spacecraft", t.spacecraft.name, universe.spacecraft ) ) );
    }
    for ( const TimelineEntry& e : t.timeline )
    {
        impl::check_entry( e, craft, universe, out );
    }
    const Timeline timeline = timeline_of( t );
    if ( timeline.size() == 0 || impl::flight_dynamics( timeline, 0 ) == nullptr )
    {
        out.push_back(
            impl::error(
                "timeline", "a trajectory has an arc in flight ('type: flight', the default): its dynamics give the "
                            "states their centre" ) );
        return out;
    }
    std::vector< impl::StateAt > states;
    std::vector< impl::StateAt > matches;
    impl::record_places( t, states, matches, out );
    if ( states.empty() )
    {
        out.push_back( impl::no_state() );
        return out;
    }
    impl::check_matches( states, matches, out );
    return out;
}

} // namespace lunorbit::dynamics

namespace lunorbit::dynamics
{

std::expected< ArcPlan, std::vector< Error > > arc_plan( const TrajectoryDescription& t )
{
    namespace checks = detail::trajectory_impl;
    namespace impl = detail::arc_plan_impl;
    using impl::Boundary;
    std::vector< Error > errors;
    const Timeline timeline = timeline_of( t );
    if ( timeline.size() == 0 )
    {
        errors.push_back( checks::error( "timeline", "a trajectory has at least one arc" ) );
        return std::unexpected{ std::move( errors ) };
    }
    std::vector< checks::StateAt > states;
    std::vector< checks::StateAt > matches;
    checks::record_places( t, states, matches, errors );
    if ( states.empty() )
    {
        errors.push_back( checks::no_state() );
    }
    else
    {
        checks::check_matches( states, matches, errors );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }

    const std::size_t n = timeline.size();
    std::vector< Boundary > kinds( n + 1, Boundary::Open );
    ArcPlan plan;
    for ( const checks::StateAt& s : states )
    {
        kinds[s.boundary] = Boundary::State;
        plan.states.push_back( s.boundary );
    }
    for ( const checks::StateAt& m : matches )
    {
        kinds[m.boundary] = Boundary::Match;
    }
    for ( std::size_t k = 0; k < n; ++k )
    {
        const ArcDirection d = impl::direction_of( k, plan.states, kinds );
        const std::size_t origin = d == ArcDirection::Forward ? k : k + 1;
        plan.arcs.push_back(
            PlannedArc{ .direction = d, .origin = origin, .from_state = kinds[origin] == Boundary::State } );
    }
    for ( const std::size_t s : plan.states )
    {
        impl::chains_from( s, kinds, plan );
    }
    for ( std::size_t b = 1; b <= n; ++b )
    {
        if ( kinds[b] == Boundary::Match )
        {
            plan.meetings.push_back( Meeting{ .boundary = b, .forward_arc = b - 1, .backward_arc = b } );
        }
        else if ( kinds[b] == Boundary::State && plan.arcs[b - 1].direction == ArcDirection::Forward )
        {
            plan.meetings.push_back( Meeting{ .boundary = b, .forward_arc = b - 1 } );
        }
    }
    return plan;
}

} // namespace lunorbit::dynamics

namespace lunorbit::dynamics
{

TrajectoryColumns trajectory_columns( const UniverseDescription& universe, const TrajectoryDescription& t )
{
    std::vector< TrajectoryVariable > variables;
    detail::variables_impl::Collect sink{ .out = &variables };
    TrajectoryColumns out = detail::variables_impl::walk( sink, universe, t );
    out.variables = std::move( variables );
    return out;
}

std::vector< TrajectoryVariable > trajectory_variables(
    const UniverseDescription& universe, const TrajectoryDescription& t )
{
    return trajectory_columns( universe, t ).variables;
}

std::expected< WithValues, Error > with_values(
    const UniverseDescription& universe, const TrajectoryDescription& t, std::span< const double > x )
{
    WithValues out{ .universe = universe, .trajectory = t };
    detail::variables_impl::Assign sink{ .x = x, .next = 0, .failed = std::nullopt };
    (void)detail::variables_impl::walk( sink, out.universe, out.trajectory );
    if ( sink.next != x.size() )
    {
        return std::unexpected{ Error{
            .component = "dynamics.variables",
            .message = std::format( "{} values for the trajectory's {} variables", x.size(), sink.next ) } };
    }
    if ( sink.failed )
    {
        return std::unexpected{ *std::move( sink.failed ) };
    }
    return out;
}

std::expected< WithValues, std::vector< Error > > freed(
    const UniverseDescription& universe, const TrajectoryDescription& t, std::span< const std::string > paths )
{
    WithValues out{ .universe = universe, .trajectory = t };
    detail::variables_impl::Free sink{ .asked = paths,
                                       .found = std::vector< std::size_t >( paths.size(), 0 ),
                                       .met = {} };
    (void)detail::variables_impl::walk( sink, out.universe, out.trajectory );
    std::vector< Error > errors;
    for ( std::size_t i = 0; i < paths.size(); ++i )
    {
        if ( sink.found[i] == 0 )
        {
            errors.push_back(
                Error{
                    .component = "dynamics.variables",
                    .message = std::format(
                        "no value of the trajectory at '{}'{}", paths[i], config::did_you_mean( paths[i], sink.met ) ),
                    .path = paths[i] } );
        }
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

std::vector< std::string > value_paths( const UniverseDescription& universe, const TrajectoryDescription& t )
{
    WithValues copy{ .universe = universe, .trajectory = t };
    detail::variables_impl::Free sink{ .asked = {}, .found = {}, .met = {} };
    (void)detail::variables_impl::walk( sink, copy.universe, copy.trajectory );
    return std::move( sink.met );
}

EndPartials state_partials(
    const StateDescription& s, double gm, const StateColumns& c, const std::optional< StateAxes >& axes,
    const Vec6d& centre_rate )
{
    using D = math::Dual< double, math::Static< 6 > >;
    // The orbit's six values in its order (spec 0036 section 2: the elements, the components or the asymptote's).
    const Vec6< D > x = orbit_state_of< D >(
        s.orbit, gm, []( const config::Adjustable<>& v, int j )
        { return D::variable( v.value, static_cast< std::size_t >( j ) ); } );
    // Section 10.1 (1): a Cartesian state's velocity relative to its axes, v = Qᵀ v_A + Q̇ᵀ r_A; elements take the
    // axes as fixed (section 7.1). `transport` the matrix that carries the position into the velocity.
    const bool relative = relative_velocity( s.orbit );
    const auto turned = [&]( const Mat3d& m, const Mat3d& transport, EndRows v )
    {
        const Vec3d r{ v.head< 3 >() };
        v.head< 3 >() = m.transpose() * r;
        v.segment< 3 >( 3 ) = m.transpose() * Vec3d{ v.segment< 3 >( 3 ) };
        if ( relative )
        {
            v.segment< 3 >( 3 ) += transport.transpose() * r;
        }
        return v;
    };
    PartialsSum sum;
    for ( std::size_t j = 0; j < 6; ++j )
    {
        EndRows v = EndRows::Zero();
        for ( int r = 0; r < 6; ++r )
        {
            v[r] = x[r].d[j];
        }
        sum.add( c.elements[j], axes ? turned( axes->rows, axes->rate, v ) : v );
    }
    sum.add( c.mass, EndRows::Unit( 6 ) );
    EndRows epoch = EndRows::Unit( 7 );
    if ( axes )
    {
        EndRows local = EndRows::Zero();
        for ( int r = 0; r < 6; ++r )
        {
            local[r] = x[r].v;
        }
        // d / dt of ( Qᵀ r_A, Qᵀ v_A [ + Q̇ᵀ r_A ] ) at fixed components.
        epoch += turned( axes->rate, axes->acceleration, local );
    }
    epoch.head< 6 >() += centre_rate;
    sum.add( c.epoch, epoch );
    if ( c.whole )
    {
        // Spec 0042 section 4.3 (part 3): the state itself, whatever its orbit's form.
        for ( std::size_t j = 0; j < 6; ++j )
        {
            sum.add( *c.whole + j, EndRows{ EndRows::Unit( static_cast< Eigen::Index >( j ) ) } );
        }
    }
    return sum.done();
}

} // namespace lunorbit::dynamics
