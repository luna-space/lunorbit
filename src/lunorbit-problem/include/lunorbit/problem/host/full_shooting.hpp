// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A transfer solved again in the full dynamics (spec 0030 increment 3), tier H: multiple shooting over N segments
// whose inner boundaries are epochs fixed at the first guess's (17), the last the transfer's end, each flown in the
// model's own dynamics with the thrust along the law's direction and the
// engine's arcs exact (dynamics/host/arcs.hpp); the unknowns the law's nodes on their spheres, the duration, and the
// osculating equinoctial elements (the last end's true longitude less what the duration's change slides it by, (13))
// and the mass at every segment's end; the rows the segments' defects and the target's
// elements at the coasting mean (spec 0028 (27)) of the last state; the fastest transfer (the objective the duration).
// The segments' partials by two passes with events (spec 0009 revision 3), the mean's by central differences on a fixed
// step; no second derivatives: LUNOPT's quasi-Newton updates (the limited-memory BFGS by default; each function's
// rank-one updates a setting).
// The first guess the averaged design's law flown from the start, segment after segment.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/state_jacobians.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sparse_sqp.hpp"
#include "lunorbit/problem/host/sqp.hpp"
#include "lunorbit/problem/host/sqp_diagnosis.hpp"
#include "lunorbit/problem/host/transfer.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

#include "lunopt/quasi_newton.hpp"

namespace lunorbit::problem
{

using lunopt::QuasiNewtonCounts;
using lunopt::QuasiNewtonUpdate;

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0030 (1) to (8): the transfer from the osculating state x0 [km, km/s] of the mass [kg] at the epoch, in the
// transfer's axes (spec 0028 (18): the elements' pole the z axis), to the target's mean elements, the fastest: the
// engine (thrust [kN], exhaust velocity [km/s]) on within the arcs about the nodes whose share of the angle is the
// fraction (1: on throughout); the first guess's law (unit costates at s_j = j / ( K - 1 )) and duration [s], the
// averaged design's; the segments (0: of `segment` seconds each at the first guess's duration, at least one a node
// interval); the defects' tolerance (p's in the start's, f to k and L as they are, the mass's in the start's); the
// flights' passes; the mean's options (its integration replaced by the fixed step, 0: 1/256 of the start's period).
struct FullShootingSetup
{
    Tdb epoch{};
    Vec6d x0{ Vec6d::Zero() };
    double mass{ 0.0 };
    double mu{ 0.0 };
    double thrust{ 0.0 };
    double exhaust{ 0.0 };
    double fraction{ 1.0 };
    // Spec 0041 (2), (3): the engine off where the model's shadow factor is below `light_threshold` too (the model must
    // have the body's shadow: a radiation pressure term with occulters).
    bool eclipses{ false };
    double light_threshold{ 0.5 };
    TransferTarget target{};
    std::vector< dynamics::Costates< double > > nodes{};
    double duration{ 0.0 };
    std::size_t segments{ 0 };
    double segment{ 86400.0 };
    // (14): the start's node free (the design's was: the whole transfer turned about the pole by an unknown angle,
    // the start with it); the target's node must then be given.
    bool free_node{ false };
    // (16): the segments' boundaries moved to the first guess's nearest passes of a node (the middle of a thrust arc),
    // where the engine has arcs: an arc's edge at a boundary is a kink of the rows.
    bool node_boundaries{ true };
    // (17): false, the inner boundaries are epochs fixed at the first guess's, and the duration moves the last one
    // alone (and stretches the law). True, revision 4's form: every boundary at its share of the duration, so that a
    // second of the duration moves each along its orbit, where the osculating elements swing with the orbit's phase
    // (the short-period terms, 1e-3 of them): the rows are then far from linear in the duration beyond a few seconds
    // of it. For comparison.
    bool sliding_boundaries{ false };
    // (15): the target approached in this many stages from where the first guess arrives (1: at once): each stage's
    // target that share of the way, solved from the stage before (to the optimality `stage_optimality` but the last).
    std::size_t stages{ 1 };
    double stage_optimality{ 1e-3 };
    // (18): feasibility first. Every stage is solved for its rows alone, without the objective (the solver's
    // least-norm corrections from the stage before's answer, ended at the first point that meets the rows), the last
    // stage's rows the target's own; then the optimisation, from that answer in the same problem, so that the
    // result meets the target whether the optimisation converges or not. False: every stage the fastest transfer to
    // its target (the stages before the last to `stage_optimality`): its steps along the rows' valley leave it by a
    // few tolerances each, and a stage of a LEO raise in a full model ran its iterations out a few tolerances off
    // with the stationarity long within the stage's.
    bool feasible_stages{ true };
    // (20): the arrival kept inside a thrust arc, this share of an arc from its edges at least (0: left where it is).
    // In a coast the duration moves nothing of the target's rows, and across an arc's edge their partials to it jump:
    // before the first stage and between the stages the first guess's duration is moved into the arc (the same one, or
    // across the coast into the next one the way the stage before went, where less than twice its change is left).
    double arrival_margin{ 0.05 };
    bool diagnose{ false }; // LUNOPT's diagnosis of the last stage at its answer, in the result
    double tolerance{ 1e-8 };
    dynamics::TwoPassOptions flight{};
    dynamics::EventSettings events{};
    dynamics::EquinoctialMeanOptions means{};
    double mean_step{ 0.0 };
    unsigned threads{ 0 };
    // Spec 0030 increment 5: where the partials' pass 2 takes the model's node Jacobians. None: each segment's two
    // passes on a thread of their own. A batch: every segment's pass 1 on the threads, then the model's Jacobians at
    // all their nodes in one call of the batch (the host's threads, or a device's: dynamics/host/state_jacobians.hpp),
    // then each segment's pass 2 from them on the threads, the thrust's columns added: the same partials (bitwise
    // where the batch's Jacobians are the host's). It must outlive the solve.
    dynamics::StateJacobianBatch* batch{ nullptr };
    // Spec 0030 increment 5: the values' flights kept (pass 1 with each piece's arc and pass 2's nodes on it) for the
    // partials at the same point, which the solver asks for where it has just evaluated the rows: pass 1 once a
    // point. The same partials; a long LEO raise holds some 125 MB.
    bool keep_flights{ true };
    // The Hessian's quasi-Newton updates (spec 0030, "The updates measured"): the limited-memory BFGS of `memory`
    // pairs by default; each function's own rank-one updates and the dense damped BFGS as settings.
    QuasiNewtonUpdate update{ QuasiNewtonUpdate::LimitedBfgs };
    std::size_t memory{ 6 };
};

// What the solve's evaluations cost: the calls of the rows' values (pass 1 alone) and of their partials (both
// passes), and the seconds in each.
struct FullShootingCounts
{
    int values{ 0 };
    int derivatives{ 0 };
    double values_seconds{ 0.0 };
    double derivatives_seconds{ 0.0 };
    // With a batch (FullShootingSetup::batch), the partials' parts: every segment's pass 1, the model's node Jacobians
    // in the batch (and how many), the segments' pass 2 from them (the thrust's columns, the steps' solves, the
    // pieces chained).
    double pass1_seconds{ 0.0 };
    double jacobian_seconds{ 0.0 };
    double pass2_seconds{ 0.0 };
    std::size_t nodes{ 0 };
    int kept{ 0 }; // the partials calls that took the values call's flights (pass 1 not flown again)
};

// What the solve found: the SQP's result, the duration [s], the law's nodes (unit costates), the osculating states and
// the masses at the N + 1 segment ends, the last state's mean elements ( p [km], f, g, h, k ), the propellant [kg],
// the time with the engine on [s] and its switches, the evaluations and the quasi-Newton updates.
struct FullShootingResult
{
    SqpResult sqp{};
    double duration{ 0.0 };
    std::vector< dynamics::Costates< double > > nodes{};
    std::vector< double > times{}; // the segments' ends [s from the start]
    std::vector< Vec6d > states{};
    std::vector< double > masses{};
    Vec< double, 5 > arrival{ Vec< double, 5 >::Zero() };
    double propellant{ 0.0 };
    double node{ 0.0 };                    // (14): the angle the start's node moved by [rad]; 0 where it is given
    std::size_t stages{ 0 };               // (15): the stages solved (the setup's where every one met its target)
    std::vector< int > stage_iterations{}; // each stage's iterations
    double on_time{ 0.0 };
    std::size_t switches{ 0 };
    // The rows by name with each one's violation over its tolerance at the answer (1 or less: met), in the last
    // stage's targets.
    std::vector< std::string > rows{};
    std::vector< double > violations{};
    std::optional< SqpDiagnosis > diagnosis{}; // where asked: what holds the last stage back at its answer
    FullShootingCounts counts{};
    QuasiNewtonCounts updates{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::full_shooting_impl
{

namespace ci = collocation_impl;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.full_shooting", .message = std::move( message ) };
}

// The duals of a segment's pass 2: its start (6), three nodes' costates (15), the duration, the mass, the start's
// epoch.
inline constexpr std::size_t columns = 6 + 5 * dynamics::max_arc_nodes + 2 + 1;

// The problem's data: the model's dynamics, the setup, the nodes' spheres about the first guess's law, the scales, the
// arcs' threshold (4) and the engine's flow, the mean's fixed steps, and the unknowns' and rows' places: the nodes' w
// (4 each), the duration, the node's angle where the start's node is free (14), then the elements ( p, f, g, h, k, L;
// scaled) and the mass of the ends of segments 1 to N; the defects (7 a segment), then the target's rows.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// The last values call's flights and the point they are of (FullShootingSetup::keep_flights).
template< class F >
struct KeptFlights
{
    bool valid{ false };
    Eigen::VectorXd z{};
    std::vector< dynamics::ArcSegment > segments{};
    std::vector< dynamics::ArcFlight< F > > flights{};
};

template< class F >
struct Data
{
    const F* f{ nullptr };
    FullShootingSetup setup{};
    std::size_t segments{ 0 };
    std::vector< dynamics::Costates< double > > centres{};
    std::vector< ci::Basis > bases{};
    Vec< double, 7 > scale{ Vec< double, 7 >::Ones() }; // of the elements ( p, f, g, h, k, L ) and the mass
    // What the thrust moves the scaled unknowns by over the transfer: the solver's scales of them.
    Vec< double, 7 > spread{ Vec< double, 7 >::Ones() };
    // (13): what each segment end's true longitude moves by for a second of the duration [rad/s], end 0 the start's
    // (zero): its rate on the first guess's orbit there times what its epoch moves by (17). The longitude unknown is
    // the longitude less that times T - T0, so that a change of the duration carries the end along its orbit.
    std::vector< double > slide{};
    // (1), (16): the segments' boundaries in the first guess's normalised time, s_0 = 0 to s_N = 1.
    std::vector< double > share{};
    // (17): what boundary j's epoch moves by for a second of the duration: the last one's 1 and the others' 0, or
    // (the setup's sliding boundaries) each one's share.
    [[nodiscard]] double rate( std::size_t j ) const noexcept
    {
        if ( setup.sliding_boundaries )
        {
            return share[j];
        }
        return j == segments ? 1.0 : 0.0;
    }
    // (17): boundary j's time from the start [s] at the duration T.
    [[nodiscard]] double time( std::size_t j, double duration ) const noexcept
    {
        return ( share[j] * setup.duration ) + ( rate( j ) * ( duration - setup.duration ) );
    }
    double threshold{ 0.0 };
    double flow{ 0.0 };
    dynamics::EquinoctialMeanOptions means{};
    std::size_t targets{ 0 };
    std::shared_ptr< FullShootingCounts > counts{ std::make_shared< FullShootingCounts >() };
    std::shared_ptr< KeptFlights< F > > kept{ std::make_shared< KeptFlights< F > >() };

    [[nodiscard]] std::size_t nodes() const noexcept { return centres.size(); }
    [[nodiscard]] Eigen::Index w( std::size_t n ) const noexcept { return static_cast< Eigen::Index >( 4 * n ); }
    [[nodiscard]] Eigen::Index duration() const noexcept { return static_cast< Eigen::Index >( 4 * nodes() ); }
    // (14): the node's angle, where the start's node is free (after the duration).
    [[nodiscard]] Eigen::Index node() const noexcept { return duration() + 1; }
    [[nodiscard]] std::size_t extra() const noexcept { return setup.free_node ? 1 : 0; }
    [[nodiscard]] double node_of( const Eigen::VectorXd& z ) const noexcept
    {
        return setup.free_node ? z[node()] : 0.0;
    }
    // The state at the end of segment j - 1 (the start of segment j), j = 1 .. N - 1: the inner boundaries'. The last
    // segment's end is no unknown (19): the target's rows read its flight's end.
    [[nodiscard]] Eigen::Index state( std::size_t j ) const noexcept
    {
        return static_cast< Eigen::Index >( 4 * nodes() + 1 + extra() + 7 * ( j - 1 ) );
    }
    [[nodiscard]] Eigen::Index unknowns() const noexcept
    {
        return static_cast< Eigen::Index >( 4 * nodes() + 1 + extra() + 7 * ( segments - 1 ) );
    }
    // Segment j's defect rows, j = 0 .. N - 2.
    [[nodiscard]] Eigen::Index defect( std::size_t j ) const noexcept { return static_cast< Eigen::Index >( 7 * j ); }
    [[nodiscard]] Eigen::Index target_row( std::size_t r ) const noexcept
    {
        return static_cast< Eigen::Index >( 7 * ( segments - 1 ) + r );
    }
    [[nodiscard]] Eigen::Index equations() const noexcept
    {
        return static_cast< Eigen::Index >( 7 * ( segments - 1 ) + targets );
    }
};
// NOLINTEND(readability-redundant-member-init)

// Runs task( k ) for k in [ 0, count ) over the threads (0: the hardware's), each into its own place.
template< class Task >
void over_threads( std::size_t count, unsigned threads, const Task& task )
{
    const unsigned available = threads > 0 ? threads : std::max( 1U, std::thread::hardware_concurrency() );
    const std::size_t workers = std::min< std::size_t >( available, count );
    if ( workers <= 1 )
    {
        for ( std::size_t k = 0; k < count; ++k )
        {
            task( k );
        }
        return;
    }
    std::vector< std::jthread > pool;
    pool.reserve( workers );
    for ( std::size_t t = 0; t < workers; ++t )
    {
        pool.emplace_back(
            [&task, t, workers, count]
            {
                for ( std::size_t k = t; k < count; k += workers )
                {
                    task( k );
                }
            } );
    }
}

// The first failure's message among the tasks', or none.
[[nodiscard]] inline std::expected< void, Error > first_failure(
    const std::vector< std::string >& failures, const std::string& what )
{
    for ( const auto& failure : failures )
    {
        if ( !failure.empty() )
        {
            return std::unexpected{ error( std::format( "{}: {}", what, failure ) ) };
        }
    }
    return {};
}

// The law's nodes at z: the costates on their spheres, and their partials to w.
template< class F >
[[nodiscard]] std::vector< ci::Node > law_nodes( const Data< F >& d, const Eigen::VectorXd& z )
{
    std::vector< ci::Node > out;
    out.reserve( d.nodes() );
    for ( std::size_t n = 0; n < d.nodes(); ++n )
    {
        out.push_back( ci::node_at( d.centres[n], d.bases[n], Eigen::Vector4d{ z.segment< 4 >( d.w( n ) ) } ) );
    }
    return out;
}

// (1), (17): the epoch of segment j's start at the duration T.
template< class F >
[[nodiscard]] std::expected< Tdb, Error > epoch_of( const Data< F >& d, std::size_t j, double duration )
{
    const auto offset = time_frames::Duration::nearest( d.time( j, duration ) );
    if ( !offset )
    {
        return std::unexpected{ error( "the duration is out of range" ) };
    }
    return d.setup.epoch + *offset;
}

// The nodes segment j reads at the duration T: those of the node intervals it spans in the normalised time (a
// boundary fixed in time (17) moves in it with the duration; within a rounding of a node, the interval either side).
template< class F >
[[nodiscard]] std::vector< std::size_t > active_nodes( const Data< F >& d, std::size_t j, double duration )
{
    const std::size_t intervals = d.nodes() - 1;
    const auto places = static_cast< double >( intervals );
    const double from = std::clamp( d.time( j, duration ) / duration, 0.0, 1.0 ) * places;
    const double to = std::clamp( d.time( j + 1, duration ) / duration, 0.0, 1.0 ) * places;
    constexpr double rounding = 1e-9;
    const auto first = std::min( intervals - 1, static_cast< std::size_t >( std::floor( from + rounding ) ) );
    const auto last =
        std::max( first + 1, std::min( intervals, static_cast< std::size_t >( std::ceil( to - rounding ) ) ) );
    std::vector< std::size_t > out;
    for ( std::size_t n = first; n <= last; ++n )
    {
        out.push_back( n );
    }
    return out;
}

using D6 = math::Dual< double, math::Static< 6 > >;
using Mat6d = Eigen::Matrix< double, 6, 6 >;

// A state's elements ( p [km], f, g, h, k, L [rad] ) and their partials to the state.
struct Elements
{
    Vec6d value{ Vec6d::Zero() };
    Mat6d to_state{ Mat6d::Zero() };
};

// The elements ( p [km], f, g, h, k, L [rad] ) at a segment's start as the unknowns place them: scaled, turned about
// the pole by the node's angle (14), the longitude slid with the duration (13); and their partials to the six
// unknowns there (zero at the transfer's start), to the node's angle and to the duration.
struct Placed
{
    Vec6d value{ Vec6d::Zero() };
    Mat6d to_unknowns{ Mat6d::Zero() };
    Vec6d to_node{ Vec6d::Zero() };
    Vec6d to_duration{ Vec6d::Zero() };
};

// (14): the elements `raw` turned about the pole by theta: ( f, g ) and ( h, k ) turn, the longitude gains it.
[[nodiscard]] inline Placed turned_elements( const Vec6d& raw, double theta, const Vec6d& scale, bool unknowns )
{
    const double c = std::cos( theta );
    const double s = std::sin( theta );
    Placed out;
    out.value << raw[0], raw[1] * c - raw[2] * s, raw[1] * s + raw[2] * c, raw[3] * c - raw[4] * s,
        raw[3] * s + raw[4] * c, raw[5] + theta;
    out.to_node << 0.0, -out.value[2], out.value[1], -out.value[4], out.value[3], 1.0;
    if ( unknowns )
    {
        out.to_unknowns( 0, 0 ) = scale[0];
        for ( const int a : { 1, 3 } )
        {
            out.to_unknowns( a, a ) = c * scale[a];
            out.to_unknowns( a, a + 1 ) = -s * scale[a + 1];
            out.to_unknowns( a + 1, a ) = s * scale[a];
            out.to_unknowns( a + 1, a + 1 ) = c * scale[a + 1];
        }
        out.to_unknowns( 5, 5 ) = scale[5];
    }
    return out;
}

[[nodiscard]] inline Elements elements_of( const Vec6d& x, double mu );

// The elements at segment j's start: the setup's start turned (j = 0), or z's there.
template< class F >
[[nodiscard]] Placed placed( const Data< F >& d, const Eigen::VectorXd& z, std::size_t j )
{
    const Vec6d scale = d.scale.template head< 6 >();
    if ( j == 0 )
    {
        return turned_elements( elements_of( d.setup.x0, d.setup.mu ).value, d.node_of( z ), scale, false );
    }
    const Vec6d raw = z.segment< 6 >( d.state( j ) ).cwiseProduct( scale );
    Placed out = turned_elements( raw, d.node_of( z ), scale, true );
    out.value[5] += d.slide[j] * ( z[d.duration()] - d.setup.duration ); // (13)
    out.to_duration[5] = d.slide[j];
    return out;
}

// A segment's start: the state [km, km/s] and the mass [kg], and the state's partials to its six unknowns (zero at
// the transfer's start), to the node's angle (14) and to the duration (13).
struct Start
{
    Vec6d x{ Vec6d::Zero() };
    double mass{ 0.0 };
    Mat6d to_unknowns{ Mat6d::Zero() };
    Vec6d to_node{ Vec6d::Zero() };
    Vec6d to_duration{ Vec6d::Zero() };
};

// The state and the mass at segment j's start: the setup's (j = 0; turned where its node is free), or of z's elements
// there.
template< class F >
[[nodiscard]] Start start_of( const Data< F >& d, const Eigen::VectorXd& z, std::size_t j )
{
    if ( j == 0 && !d.setup.free_node )
    {
        return Start{ .x = d.setup.x0, .mass = d.setup.mass };
    }
    const Placed at = placed( d, z, j );
    const auto seeded = [&]( int c ) { return D6::variable( at.value[c], static_cast< std::size_t >( c ) ); };
    const dynamics::Equinoctial< D6 > el{
        .p = seeded( 0 ), .f = seeded( 1 ), .g = seeded( 2 ), .h = seeded( 3 ), .k = seeded( 4 ), .L = seeded( 5 )
    };
    const Vec6< D6 > x = dynamics::state( el, d.setup.mu );
    Mat6d to_elements;
    Start out{ .mass = j == 0 ? d.setup.mass : z[d.state( j ) + 6] * d.scale[6] };
    for ( int r = 0; r < 6; ++r )
    {
        out.x[r] = x[r].v;
        for ( int c = 0; c < 6; ++c )
        {
            to_elements( r, c ) = x[r].d[static_cast< std::size_t >( c )];
        }
    }
    out.to_unknowns = to_elements * at.to_unknowns;
    out.to_node = to_elements * at.to_node;
    out.to_duration = to_elements * at.to_duration;
    return out;
}

[[nodiscard]] inline Elements elements_of( const Vec6d& x, double mu )
{
    Vec6< D6 > seeded;
    for ( int c = 0; c < 6; ++c )
    {
        seeded[c] = D6::variable( x[c], static_cast< std::size_t >( c ) );
    }
    const dynamics::Equinoctial< D6 > el = dynamics::equinoctial( seeded, mu );
    const std::array< D6, 6 > all{ el.p, el.f, el.g, el.h, el.k, el.L };
    Elements out;
    for ( int r = 0; r < 6; ++r )
    {
        out.value[r] = all[static_cast< std::size_t >( r )].v;
        for ( int c = 0; c < 6; ++c )
        {
            out.to_state( r, c ) = all[static_cast< std::size_t >( r )].d[static_cast< std::size_t >( c )];
        }
    }
    return out;
}

// (3) to (5): segment j to fly at z under the law.
template< class F >
[[nodiscard]] std::expected< dynamics::ArcSegment, Error > segment_of(
    const Data< F >& d, const Eigen::VectorXd& z, const std::vector< ci::Node >& law, std::size_t j )
{
    const double duration = z[d.duration()];
    const auto start = epoch_of( d, j, duration );
    const auto end = epoch_of( d, j + 1, duration );
    if ( !start || !end )
    {
        return std::unexpected{ start ? end.error() : start.error() };
    }
    const Start x = start_of( d, z, j );
    dynamics::ArcSegment s{ .start = *start,
                            .end = *end,
                            .start_rate = d.rate( j ),
                            .end_rate = d.rate( j + 1 ),
                            .x = x.x,
                            .mass = x.mass,
                            .thrust = d.setup.thrust,
                            .flow = d.flow,
                            .mu = d.setup.mu,
                            .threshold = d.threshold,
                            .law = { .start = d.setup.epoch, .duration = duration },
                            .active = active_nodes( d, j, duration ),
                            .eclipses = d.setup.eclipses,
                            .light = d.setup.light_threshold };
    for ( const auto& node : law )
    {
        s.law.values.push_back( node.value );
    }
    return s;
}

// (7): the coasting mean of the state x at t: p [km], f, g, h, k.
template< class F >
[[nodiscard]] std::expected< Vec< double, 5 >, Error > mean_of( const Data< F >& d, const Tdb& t, const Vec6d& x )
{
    const auto m = dynamics::coasting_mean( *d.f, t, x, d.setup.mu, d.means );
    if ( !m )
    {
        return std::unexpected{ m.error() };
    }
    return m->elements;
}

// The target's rows of the mean elements after the duration, in the scalar T.
template< class T, class F >
[[nodiscard]] std::vector< T > target_rows(
    const Data< F >& d, const Vec< T, 5 >& mean, const T& duration, double mass )
{
    dynamics::AveragedState< T > y;
    for ( int c = 0; c < 5; ++c )
    {
        y[c] = mean[c];
    }
    y[5] = T{ mass };
    return transfer_targets( d.setup.target, y, duration );
}

// A segment's defect rows (6): the next start's elements and mass less the flight's end's, scaled; the true
// longitude's within half a turn. `flown`: the end's elements with their partials; `next`: the next start's.
template< class F >
void defect_values(
    const Data< F >& d, const Eigen::VectorXd& z, std::size_t j, const dynamics::ArcSegmentEnd& end, Eigen::VectorXd& g,
    Elements& flown, Placed& next )
{
    flown = elements_of( end.x, d.setup.mu );
    next = placed( d, z, j + 1 );
    const Eigen::Index row = d.defect( j );
    for ( int c = 0; c < 6; ++c )
    {
        g[row + c] = ( next.value[c] - flown.value[c] ) / d.scale[c];
    }
    g[row + 5] = std::remainder( g[row + 5], 2.0 * std::numbers::pi );
    g[row + 6] = z[d.state( j + 1 ) + 6] - end.mass / d.scale[6];
}

// Spec 0030 increment 5: every segment's pass 1 on the threads, each piece's arc and pass 2's nodes kept.
template< class F >
[[nodiscard]] std::expected< void, Error > flights_of(
    const Data< F >& d, const Eigen::VectorXd& z, const std::vector< ci::Node >& law,
    const dynamics::TwoPassOptions& flight, std::vector< dynamics::ArcSegment >& segments,
    std::vector< dynamics::ArcFlight< F > >& flights, std::vector< std::string >& failures )
{
    over_threads(
        d.segments, d.setup.threads,
        [&]( std::size_t j )
        {
            auto s = segment_of( d, z, law, j );
            if ( !s )
            {
                failures[j] = s.error().message;
                return;
            }
            segments[j] = std::move( *s );
            auto one = dynamics::fly_arcs_pass1( *d.f, segments[j], typename F::Mode{}, flight, d.setup.events );
            one ? void( flights[j] = std::move( *one ) ) : void( failures[j] = one.error().message );
        } );
    return first_failure( failures, "a segment's flight" );
}

// Spec 0030 increment 5: the segments' pass 2 from their flights: the model's node Jacobians at every segment's nodes
// in one call of the setup's batch (without one, each segment's on its thread), then each segment's pass 2 on the
// threads, the thrust's columns added.
template< class F >
[[nodiscard]] std::expected< void, Error > partials_from(
    const Data< F >& d, const std::vector< dynamics::ArcSegment >& segments,
    std::vector< dynamics::ArcFlight< F > >& flights, std::vector< dynamics::ArcSegmentEnd >& ends,
    std::vector< std::string >& failures )
{
    using Clock = std::chrono::steady_clock;
    const auto seconds = []( Clock::time_point from )
    { return std::chrono::duration< double >( Clock::now() - from ).count(); };
    if ( d.setup.batch == nullptr )
    {
        const auto clock = Clock::now();
        over_threads(
            d.segments, d.setup.threads,
            [&]( std::size_t j )
            {
                const auto jacobians = dynamics::base_jacobians( *d.f, flights[j] );
                if ( !jacobians )
                {
                    failures[j] = jacobians.error().message;
                    return;
                }
                auto end = dynamics::fly_arcs_from< columns >(
                    *d.f, segments[j], std::move( flights[j] ), *jacobians, d.setup.events );
                end ? void( ends[j] = std::move( *end ) ) : void( failures[j] = end.error().message );
            } );
        d.counts->pass2_seconds += seconds( clock );
        return {};
    }
    if constexpr ( !std::is_empty_v< typename F::Mode > )
    {
        return std::unexpected{ error( "a batch's node Jacobians carry no mode: dynamics with modes take none" ) };
    }
    else
    {
        auto clock = Clock::now();
        std::vector< std::size_t > offsets( d.segments + 1, 0 );
        for ( std::size_t j = 0; j < d.segments; ++j )
        {
            offsets[j + 1] = offsets[j] + flights[j].node_count();
        }
        std::vector< dynamics::StateJacobianBatch::Node > nodes;
        nodes.reserve( offsets.back() );
        for ( const auto& one : flights )
        {
            one.for_each_node( [&]( const auto& node, const auto& /*mode*/ ) { nodes.push_back( node ); } );
        }
        std::vector< dynamics::StateJacobian > jacobians( nodes.size() );
        if ( auto ok = d.setup.batch->evaluate( nodes, jacobians ); !ok )
        {
            return std::unexpected{ error( "the model's node Jacobians: " + ok.error().message ) };
        }
        d.counts->jacobian_seconds += seconds( clock );
        d.counts->nodes += nodes.size();
        clock = Clock::now();
        over_threads(
            d.segments, d.setup.threads,
            [&]( std::size_t j )
            {
                const std::span< const dynamics::StateJacobian > mine{ jacobians.data() + offsets[j],
                                                                       offsets[j + 1] - offsets[j] };
                auto end = dynamics::fly_arcs_from< columns >(
                    *d.f, segments[j], std::move( flights[j] ), mine, d.setup.events );
                end ? void( ends[j] = std::move( *end ) ) : void( failures[j] = end.error().message );
            } );
        d.counts->pass2_seconds += seconds( clock );
        return {};
    }
}

// The rows' values at z: the defects (the segments over the threads, pass 1 alone), then the target's.
template< class F >
[[nodiscard]] std::expected< Eigen::VectorXd, Error > values( const Data< F >& d, const Eigen::VectorXd& z )
{
    const auto clock = std::chrono::steady_clock::now();
    const std::vector< ci::Node > law = law_nodes( d, z );
    std::vector< dynamics::ArcSegmentEnd > ends( d.segments );
    std::vector< std::string > failures( d.segments );
    KeptFlights< F >& kept = *d.kept;
    kept.valid = false;
    if ( d.setup.keep_flights )
    {
        kept.segments.resize( d.segments );
        kept.flights.resize( d.segments );
        if ( auto ok = flights_of( d, z, law, d.setup.flight, kept.segments, kept.flights, failures ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        for ( std::size_t j = 0; j < d.segments; ++j )
        {
            ends[j] = kept.flights[j].end;
        }
        kept.z = z;
        kept.valid = true;
    }
    else
    {
        over_threads(
            d.segments, d.setup.threads,
            [&]( std::size_t j )
            {
                const auto s = segment_of( d, z, law, j );
                if ( !s )
                {
                    failures[j] = s.error().message;
                    return;
                }
                auto end = dynamics::fly_arcs_values( *d.f, *s, typename F::Mode{}, d.setup.flight, d.setup.events );
                end ? void( ends[j] = std::move( *end ) ) : void( failures[j] = end.error().message );
            } );
        if ( auto ok = first_failure( failures, "a segment's flight" ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    Eigen::VectorXd g( d.equations() );
    for ( std::size_t j = 0; j + 1 < d.segments; ++j )
    {
        Elements flown;
        Placed next;
        defect_values( d, z, j, ends[j], g, flown, next );
    }
    const double duration = z[d.duration()];
    const auto t = epoch_of( d, d.segments, duration );
    if ( !t )
    {
        return std::unexpected{ t.error() };
    }
    const dynamics::ArcSegmentEnd& last = ends.back(); // (19)
    const auto mean = mean_of( d, *t, last.x );
    if ( !mean )
    {
        return std::unexpected{ error( "the arrival's mean: " + mean.error().message ) };
    }
    const auto rows = target_rows< double >( d, *mean, duration, last.mass );
    for ( std::size_t r = 0; r < d.targets; ++r )
    {
        g[d.target_row( r )] = rows[r];
    }
    ++d.counts->values;
    d.counts->values_seconds += std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    return g;
}

// The steps of the mean's central differences: 1e-6 of the position's or the velocity's size along a component of the
// state, a minute along the epoch.
[[nodiscard]] inline double mean_step( const Vec6d& x, int c )
{
    return 1e-6 * ( c < 3 ? x.head< 3 >().norm() : x.tail< 3 >().norm() );
}
inline constexpr double mean_epoch_step = 60.0;

// (12): the mean's partials to the state (columns 0 to 5) and to its epoch (column 6), by central differences, the
// fourteen means over the threads.
template< class F >
[[nodiscard]] std::expected< Eigen::Matrix< double, 5, 7 >, Error > mean_partials(
    const Data< F >& d, const Tdb& t, const Vec6d& x )
{
    std::vector< Vec< double, 5 > > means( 14, Vec< double, 5 >::Zero() );
    std::vector< std::string > failures( 14 );
    over_threads(
        14, d.setup.threads,
        [&]( std::size_t task )
        {
            const auto c = static_cast< int >( task / 2 );
            const double sign = task % 2 == 0 ? 1.0 : -1.0;
            Vec6d moved = x;
            Tdb at = t;
            if ( c < 6 )
            {
                moved[c] += sign * mean_step( x, c );
            }
            else
            {
                at = t + time_frames::Duration::nearest( sign * mean_epoch_step ).value();
            }
            const auto mean = mean_of( d, at, moved );
            mean ? void( means[task] = *mean ) : void( failures[task] = mean.error().message );
        } );
    if ( auto ok = first_failure( failures, "the arrival's mean" ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    Eigen::Matrix< double, 5, 7 > out;
    for ( int c = 0; c < 7; ++c )
    {
        const std::size_t up = 2 * static_cast< std::size_t >( c );
        const double step = c < 6 ? mean_step( x, c ) : mean_epoch_step;
        out.col( c ) = ( means[up] - means[up + 1] ) / ( 2.0 * step );
    }
    return out;
}

using Triplets = std::vector< Eigen::Triplet< double > >;

// A segment's defect rows' entries on the next start (its elements' turn (14) on its unknowns, the mass's own) and,
// for j > 0, on its own start's unknowns and mass, through the flight's partials `all` (in the rows' scales).
template< class F >
void state_entries(
    const Data< F >& d, std::size_t j, const Eigen::MatrixXd& all, Eigen::Index mass, const Start& from,
    const Placed& next, Triplets& e )
{
    const Eigen::Index row = d.defect( j );
    for ( int r = 0; r < 6; ++r )
    {
        for ( int c = 0; c < 6; ++c )
        {
            if ( next.to_unknowns( r, c ) != 0.0 )
            {
                e.emplace_back( row + r, d.state( j + 1 ) + c, next.to_unknowns( r, c ) / d.scale[r] );
            }
        }
    }
    e.emplace_back( row + 6, d.state( j + 1 ) + 6, 1.0 );
    if ( j == 0 )
    {
        return;
    }
    const Eigen::Matrix< double, 7, 6 > to_start = all.leftCols< 6 >() * from.to_unknowns;
    for ( int r = 0; r < 7; ++r )
    {
        for ( int c = 0; c < 6; ++c )
        {
            e.emplace_back( row + r, d.state( j ) + c, -to_start( r, c ) );
        }
        e.emplace_back( row + r, d.state( j ) + 6, -all( r, mass ) * d.scale[6] );
    }
}

// A segment's defect rows' entries (9) to (11): on its start (j > 0), the nodes it reads, the duration, the node's
// angle and the next start. `flown`: the end's elements with their partials; `from`: the segment's start; `next`: the
// next start's elements.
template< class F >
void defect_entries(
    const Data< F >& d, const std::vector< ci::Node >& law, std::size_t j, const dynamics::ArcSegment& s,
    const dynamics::ArcSegmentEnd& end, const Elements& flown, const Start& from, const Placed& next, Triplets& e )
{
    const Eigen::Index row = d.defect( j );
    const auto q = static_cast< Eigen::Index >( s.columns() );
    // The flown end's partials (its elements', then the mass's) to the segment's columns, in the rows' scales.
    Eigen::MatrixXd all( 7, q );
    all.topRows< 6 >() = flown.to_state * end.dx;
    all.row( 6 ) = end.dmass;
    for ( int r = 0; r < 7; ++r )
    {
        all.row( r ) /= d.scale[r];
    }
    state_entries( d, j, all, static_cast< Eigen::Index >( s.mass_column() ), from, next, e );
    for ( std::size_t a = 0; a < s.active.size(); ++a )
    {
        const Eigen::Matrix< double, 7, 4 > block =
            all.middleCols( static_cast< Eigen::Index >( 6 + 5 * a ), 5 ) * law[s.active[a]].first;
        for ( int c = 0; c < 4; ++c )
        {
            for ( int r = 0; r < 7; ++r )
            {
                e.emplace_back( row + r, d.w( s.active[a] ) + c, -block( r, c ) );
            }
        }
    }
    // The duration: the flight's own partial, the start's slide (13) through the flight, and the next start's slide;
    // the node's angle (14): the next start's turn less the start's through the flight.
    const auto duration = static_cast< Eigen::Index >( s.duration_column() );
    const Vec< double, 7 > slid = all.leftCols< 6 >() * from.to_duration;
    const Vec< double, 7 > turned = all.leftCols< 6 >() * from.to_node;
    for ( int r = 0; r < 7; ++r )
    {
        const double own = r < 6 ? next.to_duration[r] / d.scale[r] : 0.0;
        e.emplace_back( row + r, d.duration(), own - all( r, duration ) - slid[r] );
        if ( d.setup.free_node )
        {
            e.emplace_back( row + r, d.node(), ( r < 6 ? next.to_node[r] / d.scale[r] : 0.0 ) - turned[r] );
        }
    }
}

// The target's rows' values and entries (19): on what the last segment's flight depends on (its start's unknowns and
// mass where it is not the transfer's, the nodes it reads, the node's angle (14)) through its end and the mean (12),
// and on the duration (the flight's own partial with the end's epoch, the mean's epoch, the target's drift).
template< class F >
[[nodiscard]] std::expected< void, Error > target_entries(
    const Data< F >& d, const Eigen::VectorXd& z, const std::vector< ci::Node >& law, const dynamics::ArcSegment& s,
    const dynamics::ArcSegmentEnd& end, const Start& from, Eigen::VectorXd& g, Triplets& e )
{
    const double duration = z[d.duration()];
    const auto t = epoch_of( d, d.segments, duration );
    if ( !t )
    {
        return std::unexpected{ t.error() };
    }
    const Vec6d& x = end.x;
    const auto mean = mean_of( d, *t, x );
    if ( !mean )
    {
        return std::unexpected{ error( "the arrival's mean: " + mean.error().message ) };
    }
    const auto partials = mean_partials( d, *t, x );
    if ( !partials )
    {
        return std::unexpected{ partials.error() };
    }
    Vec< D6, 5 > seeded;
    for ( int c = 0; c < 5; ++c )
    {
        seeded[c] = D6::variable( ( *mean )[c], static_cast< std::size_t >( c ) );
    }
    const auto rows = target_rows< D6 >( d, seeded, D6::variable( duration, 5 ), end.mass );
    const std::size_t j = d.segments - 1;
    const auto mass = static_cast< Eigen::Index >( s.mass_column() );
    const auto own = static_cast< Eigen::Index >( s.duration_column() );
    for ( std::size_t r = 0; r < d.targets; ++r )
    {
        const Eigen::Index row = d.target_row( r );
        g[row] = rows[r].v;
        Eigen::Matrix< double, 1, 5 > to_mean;
        for ( int c = 0; c < 5; ++c )
        {
            to_mean[c] = rows[r].d[static_cast< std::size_t >( c )];
        }
        const Eigen::Matrix< double, 1, 7 > chained = to_mean * *partials;
        const Eigen::RowVectorXd flown = chained.head< 6 >() * end.dx; // on the segment's columns
        if ( j > 0 )
        {
            const Eigen::Matrix< double, 1, 6 > to_start = flown.leftCols< 6 >() * from.to_unknowns;
            for ( int c = 0; c < 6; ++c )
            {
                e.emplace_back( row, d.state( j ) + c, to_start[c] );
            }
            e.emplace_back( row, d.state( j ) + 6, flown[mass] * d.scale[6] );
        }
        for ( std::size_t a = 0; a < s.active.size(); ++a )
        {
            const Eigen::Matrix< double, 1, 4 > block =
                flown.middleCols( static_cast< Eigen::Index >( 6 + 5 * a ), 5 ) * law[s.active[a]].first;
            for ( int c = 0; c < 4; ++c )
            {
                e.emplace_back( row, d.w( s.active[a] ) + c, block[c] );
            }
        }
        e.emplace_back(
            row, d.duration(), rows[r].d[5] + chained[6] + flown[own] + flown.leftCols< 6 >().dot( from.to_duration ) );
        if ( d.setup.free_node )
        {
            e.emplace_back( row, d.node(), flown.leftCols< 6 >().dot( from.to_node ) );
        }
    }
    return {};
}

// The rows' values and their Jacobian at z: the segments over the threads, both passes each on one thread.
template< class F >
[[nodiscard]] std::expected< SparseEvaluation, Error > derivatives( const Data< F >& d, const Eigen::VectorXd& z )
{
    const auto clock = std::chrono::steady_clock::now();
    const std::vector< ci::Node > law = law_nodes( d, z );
    std::vector< dynamics::ArcSegment > segments( d.segments );
    std::vector< dynamics::ArcSegmentEnd > ends( d.segments );
    std::vector< std::string > failures( d.segments );
    dynamics::TwoPassOptions flight = d.setup.flight;
    flight.threads = 1;
    // The values call's flights where it was at this point (FullShootingSetup::keep_flights).
    std::vector< dynamics::ArcFlight< F > > flights;
    KeptFlights< F >& kept = *d.kept;
    const bool reused = kept.valid && kept.z.size() == z.size() && ( kept.z.array() == z.array() ).all();
    if ( reused )
    {
        segments = std::move( kept.segments );
        flights = std::move( kept.flights );
        ++d.counts->kept;
    }
    kept.valid = false;
    if ( reused || d.setup.batch != nullptr )
    {
        if ( !reused )
        {
            const auto pass1 = std::chrono::steady_clock::now();
            flights.resize( d.segments );
            if ( auto ok = flights_of( d, z, law, flight, segments, flights, failures ); !ok )
            {
                return std::unexpected{ ok.error() };
            }
            d.counts->pass1_seconds +=
                std::chrono::duration< double >( std::chrono::steady_clock::now() - pass1 ).count();
        }
        if ( auto ok = partials_from( d, segments, flights, ends, failures ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    else
    {
        over_threads(
            d.segments, d.setup.threads,
            [&]( std::size_t j )
            {
                auto s = segment_of( d, z, law, j );
                if ( !s )
                {
                    failures[j] = s.error().message;
                    return;
                }
                segments[j] = std::move( *s );
                auto end =
                    dynamics::fly_arcs< columns >( *d.f, segments[j], typename F::Mode{}, flight, d.setup.events );
                end ? void( ends[j] = std::move( *end ) ) : void( failures[j] = end.error().message );
            } );
    }
    if ( auto ok = first_failure( failures, "a segment's flight" ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    Eigen::VectorXd g( d.equations() );
    Triplets e;
    e.reserve( static_cast< std::size_t >( 7 * 28 ) * d.segments + 7 * d.targets );
    for ( std::size_t j = 0; j + 1 < d.segments; ++j )
    {
        Elements flown;
        Placed next;
        defect_values( d, z, j, ends[j], g, flown, next );
        defect_entries( d, law, j, segments[j], ends[j], flown, start_of( d, z, j ), next, e );
    }
    const std::size_t last = d.segments - 1;
    if ( auto ok = target_entries( d, z, law, segments[last], ends[last], start_of( d, z, last ), g, e ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    SparseMatrix jacobian( d.equations(), d.unknowns() );
    jacobian.setFromTriplets( e.begin(), e.end() );
    ++d.counts->derivatives;
    d.counts->derivatives_seconds +=
        std::chrono::duration< double >( std::chrono::steady_clock::now() - clock ).count();
    return SparseEvaluation{ .g = std::move( g ), .jacobian = std::move( jacobian ) };
}

[[nodiscard]] inline std::expected< void, Error > check( const FullShootingSetup& s )
{
    const bool valid = s.mass > 0.0 && s.mu > 0.0 && s.thrust > 0.0 && s.exhaust > 0.0 && s.fraction > 0.0 &&
                       s.fraction <= 1.0 && s.nodes.size() >= 2 && s.duration > 0.0 && s.segment > 0.0 &&
                       s.tolerance > 0.0 && s.x0.head< 3 >().norm() > 0.0;
    if ( !valid )
    {
        return std::unexpected{ error(
            "a start, a mass, an engine, a fraction within ( 0, 1 ], a first guess of two nodes or more over a "
            "positive duration, a tolerance" ) };
    }
    if ( has_ranges( s.target ) )
    {
        return std::unexpected{ error( "a target without ranges, for now (spec 0030)" ) };
    }
    if ( s.stages < 1 || !( s.stage_optimality > 0.0 ) )
    {
        return std::unexpected{ error( "one stage or more, a positive optimality of the stages" ) };
    }
    if ( s.free_node && std::isnan( s.target.raan ) )
    {
        return std::unexpected{ error( "the start's node free: the target's node must be given" ) };
    }
    if ( s.eclipses && !( s.light_threshold > 0.0 && s.light_threshold < 1.0 ) )
    {
        return std::unexpected{ error( "the light's threshold within ( 0, 1 ) (spec 0041 (2))" ) };
    }
    return {};
}

// Spec 0041 (2): the engine off in the shadow needs a model with the body's shadow.
template< class F >
[[nodiscard]] std::expected< void, Error > check_shadow( const F& f, const FullShootingSetup& s )
{
    if ( !s.eclipses )
    {
        return {};
    }
    if constexpr ( dynamics::Shaded< F > )
    {
        if ( f.has_contacts() )
        {
            return {};
        }
    }
    return std::unexpected{ error(
        "the engine off in the shadow needs a model with the body's shadow (a radiation "
        "pressure term with occulters; spec 0041 (2))" ) };
}

// The data of the setup: the segments (as many as asked, or of the setup's length; at least the node intervals, so
// that a segment reads three nodes at most), the spheres, the scales, the arcs, the mean's fixed steps.
template< class F >
[[nodiscard]] std::expected< std::shared_ptr< Data< F > >, Error > data_of( const F& f, const FullShootingSetup& s )
{
    if ( auto ok = check( s ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    auto d = std::make_shared< Data< F > >();
    d->f = &f;
    d->setup = s;
    const std::size_t asked =
        s.segments > 0 ? s.segments : static_cast< std::size_t >( std::ceil( s.duration / s.segment ) );
    d->segments = std::max( asked, s.nodes.size() - 1 );
    for ( const auto& node : s.nodes )
    {
        const dynamics::Costates< double > u = node / node.norm();
        d->centres.push_back( u );
        d->bases.push_back( ci::complement( u ) );
    }
    d->scale << dynamics::equinoctial( s.x0, s.mu ).p, 1.0, 1.0, 1.0, 1.0, 1.0, s.mass;
    // The thrust's authority: its velocity change over the first guess's duration against a circle's speed at the
    // start (the elements' spread; the longitude's that times the revolutions' angle), and the propellant's share.
    // (The authority over one segment was tried: the solver's steps, about a scale long, were then too short, and
    // three days' raise ended at its iterations from two starts of three.)
    const double speed = std::sqrt( s.mu / s.x0.head< 3 >().norm() );
    const double authority = std::min( 1.0, s.thrust / s.mass * s.duration * s.fraction / speed );
    const double turned = speed / s.x0.head< 3 >().norm() * s.duration;
    d->spread << authority, authority, authority, authority, authority, std::min( 1.0, authority * turned ),
        std::min( 1.0, s.thrust / s.exhaust * s.duration * s.fraction / s.mass );
    d->slide.assign( d->segments + 1, 0.0 );
    for ( std::size_t j = 0; j <= d->segments; ++j )
    {
        d->share.push_back( static_cast< double >( j ) / static_cast< double >( d->segments ) );
    }
    const double half = std::cos( 0.5 * std::numbers::pi * s.fraction );
    d->threshold = s.fraction < 1.0 ? half * half : 0.0;
    d->flow = s.thrust / s.exhaust;
    const double period = dynamics::keplerian_period( s.x0, s.mu );
    if ( !std::isfinite( period ) )
    {
        return std::unexpected{ error( "the start is not on a bound orbit" ) };
    }
    const double step = s.mean_step > 0.0 ? s.mean_step : period / 256.0;
    d->means = s.means;
    d->means.integration =
        dynamics::Options{ .rtol = 1.0, .atol = 1.0, .h_max = step, .h_initial = step, .max_steps = 10'000'000 };
    d->targets = target_constraints( s.target ).size();
    return d;
}

// The law flown from the start, segment after segment, into z's states and masses (every defect zero), with each
// boundary's longitude rate [rad/s] (0: the start, not needed).
template< class F >
[[nodiscard]] std::expected< std::vector< double >, Error > fly_guess(
    const Data< F >& d, const std::vector< ci::Node >& law, Eigen::VectorXd& z )
{
    std::vector< double > rates( d.segments + 1, 0.0 );
    for ( std::size_t j = 0; j < d.segments; ++j )
    {
        const auto s = segment_of( d, z, law, j );
        if ( !s )
        {
            return std::unexpected{ s.error() };
        }
        const auto end = dynamics::fly_arcs_values( *d.f, *s, typename F::Mode{}, d.setup.flight, d.setup.events );
        if ( !end )
        {
            return std::unexpected{ error( "the first guess's flight: " + end.error().message ) };
        }
        Vec< double, 7 > flown;
        flown.head< 6 >() = elements_of( end->x, d.setup.mu ).value;
        flown[6] = end->mass;
        if ( j + 1 < d.segments )
        {
            z.segment< 7 >( d.state( j + 1 ) ) = flown.cwiseQuotient( d.scale );
        }
        // The longitude's rate there: sqrt( mu / p^3 ) ( 1 + f cos L + g sin L )^2.
        const double w = 1.0 + flown[1] * std::cos( flown[5] ) + flown[2] * std::sin( flown[5] );
        rates[j + 1] = std::sqrt( d.setup.mu / ( flown[0] * flown[0] * flown[0] ) ) * w * w;
    }
    return rates;
}

// (16): the inner boundaries moved to the nearest pass of a node of the states z holds there: by the argument of
// latitude's distance from a node over the longitude's rate (two bodies' estimate over a quarter of a revolution at
// most: the arcs' edges are their half-width from a node).
template< class F >
void boundaries_to_nodes( Data< F >& d, const Eigen::VectorXd& z, const std::vector< double >& rates )
{
    for ( std::size_t j = 1; j < d.segments; ++j )
    {
        const Vec< double, 7 > e = z.segment< 7 >( d.state( j ) ).cwiseProduct( d.scale );
        const double latitude = e[5] - std::atan2( e[4], e[3] );
        const double to_node = -std::remainder( latitude, std::numbers::pi );
        d.share[j] += to_node / rates[j] / d.setup.duration;
    }
}

// The first guess: the law's own nodes ( w = 0 ), the duration, and the states and masses of the law flown from the
// start, segment after segment (every defect zero), the boundaries at the flight's node passes where asked (16); and
// the data's slides (13) from those states.
template< class F >
[[nodiscard]] std::expected< Eigen::VectorXd, Error > start( Data< F >& d )
{
    Eigen::VectorXd z = Eigen::VectorXd::Zero( d.unknowns() );
    z[d.duration()] = d.setup.duration;
    const std::vector< ci::Node > law = law_nodes( d, z );
    auto rates = fly_guess( d, law, z );
    if ( rates && d.setup.node_boundaries && d.threshold > 0.0 )
    {
        boundaries_to_nodes( d, z, *rates );
        rates = fly_guess( d, law, z );
    }
    if ( !rates )
    {
        return std::unexpected{ rates.error() };
    }
    for ( std::size_t j = 1; j < d.segments; ++j )
    {
        d.slide[j] = ( *rates )[j] * d.rate( j );
    }
    return z;
}

// The unknowns and the rows by name, with their scales, bounds and tolerances.
template< class F >
void names( const Data< F >& d, SparseProblem& p )
{
    for ( std::size_t n = 0; n < d.nodes(); ++n )
    {
        for ( int c = 0; c < 4; ++c )
        {
            p.variables.push_back( Variable{ .name = std::format( "w[{}][{}]", n, c ) } );
        }
    }
    p.variables.push_back(
        Variable{ .name = "duration",
                  .scale = 0.01 * d.setup.duration,
                  .lower = 0.5 * d.setup.duration,
                  .upper = 2.0 * d.setup.duration } );
    if ( d.setup.free_node )
    {
        p.variables.push_back( Variable{ .name = "start.node", .scale = d.spread[3] } ); // set from the first guess
    }
    for ( std::size_t j = 1; j < d.segments; ++j )
    {
        int c = 0;
        for ( const char* name : { "p", "f", "g", "h", "k", "L" } )
        {
            p.variables.push_back( Variable{ .name = std::format( "x[{}].{}", j, name ), .scale = d.spread[c] } );
            ++c;
        }
        p.variables.push_back( Variable{ .name = std::format( "m[{}]", j ), .scale = d.spread[6], .lower = 0.0 } );
    }
    for ( std::size_t j = 0; j + 1 < d.segments; ++j )
    {
        for ( const char* name : { "p", "f", "g", "h", "k", "L", "m" } )
        {
            p.constraints.push_back(
                Constraint{
                    .name = std::format( "defect[{}].{}", j, name ), .target = 0.0, .tolerance = d.setup.tolerance } );
        }
    }
    const auto targets = target_constraints( d.setup.target );
    p.constraints.insert( p.constraints.end(), targets.begin(), targets.end() );
}

} // namespace detail::full_shooting_impl

// Spec 0030's problem: its data, the sparse problem without a Hessian (first derivatives alone) and the first guess.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
template< class F >
struct FullShootingProblem
{
    std::shared_ptr< detail::full_shooting_impl::Data< F > > data{};
    SparseProblem problem{};
    Eigen::VectorXd z{};
    Eigen::VectorXd g{}; // the rows at the first guess
};
// NOLINTEND(readability-redundant-member-init)

// The problem of the setup in the dynamics f (a model's, in the transfer's axes; it must outlive the problem).
template< class F >
[[nodiscard]] std::expected< FullShootingProblem< F >, Error > full_shooting_problem(
    const F& f, const FullShootingSetup& s )
{
    namespace impl = detail::full_shooting_impl;
    if ( const auto shaded = impl::check_shadow( f, s ); !shaded )
    {
        return std::unexpected{ shaded.error() };
    }
    auto data = impl::data_of( f, s );
    if ( !data )
    {
        return std::unexpected{ data.error() };
    }
    const std::shared_ptr< impl::Data< F > > d = *data;
    SparseProblem p;
    impl::names( *d, p );
    const Eigen::Index duration = d->duration();
    p.objective = [duration]( const Eigen::VectorXd& x ) -> std::expected< ObjectiveValue, Error >
    {
        ObjectiveValue out{ .f = x[duration], .gradient = Eigen::VectorXd::Zero( x.size() ) };
        out.gradient[duration] = 1.0;
        return out;
    };
    p.values = [d]( const Eigen::VectorXd& x ) { return lunopt::with_error( impl::values( *d, x ) ); };
    p.derivatives = [d]( const Eigen::VectorXd& x ) { return lunopt::with_error( impl::derivatives( *d, x ) ); };
    auto z = impl::start( *d );
    if ( !z )
    {
        return std::unexpected{ z.error() };
    }
    auto g = impl::values( *d, *z );
    if ( !g )
    {
        return std::unexpected{ g.error() };
    }
    if ( s.free_node )
    {
        // (14): the angle's scale is what the first guess's arrival asks of it, the plane's miss over tan( i / 2 )
        // (the rows h and k), and the elements' spread at least: at the spread alone a start 0.5 deg from the
        // target's plane was a hundred scales away and the solve ended at its iterations; at a radian the angle's
        // column was a thousand times the elements' in those rows and the solver's regularised steps left them unmet.
        double miss = 0.0;
        double size = 0.0;
        for ( std::size_t r = 0; r < d->targets; ++r )
        {
            const auto row = static_cast< std::size_t >( d->target_row( r ) );
            if ( p.constraints[row].name == "h" || p.constraints[row].name == "k" )
            {
                const double off = ( *g )[d->target_row( r )] - p.constraints[row].target;
                miss += off * off;
                size += p.constraints[row].target * p.constraints[row].target;
            }
        }
        const double asked = size > 0.0 ? std::sqrt( miss / size ) : 0.0;
        p.variables[static_cast< std::size_t >( d->node() )].scale = std::max( d->spread[3], asked );
    }
    return FullShootingProblem< F >{ .data = d, .problem = std::move( p ), .z = std::move( *z ), .g = std::move( *g ) };
}

namespace detail::full_shooting_impl
{

// (15): what the stages leave: the last stage's problem (re-centred on the stage before's answer), the result so far
// (the last stage's SQP result with every stage's iterations and history, the stages solved, the evaluations), and
// the angle the start's node was turned by before the last stage.
template< class F >
struct Staged
{
    FullShootingProblem< F > problem;
    FullShootingResult out;
    double turned{ 0.0 };
    SparseProblem aimed{}; // the last stage's problem with its targets
};

// The setup of the next stage: the answer z of this one as its first guess (its law, its duration, its start turned).
template< class F >
[[nodiscard]] FullShootingSetup recentred( const Data< F >& d, const Eigen::VectorXd& z )
{
    FullShootingSetup next = d.setup;
    next.nodes.clear();
    for ( const auto& node : law_nodes( d, z ) )
    {
        next.nodes.push_back( node.value );
    }
    next.duration = z[d.duration()];
    next.x0 = start_of( d, z, 0 ).x;
    next.segments = d.segments;
    return next;
}

// (20): what to move the duration by so that the arrival, the last segment's end at z, is inside a thrust arc with
// room for the next stage: `change` the stage before's change of the duration [s] (0: none yet). By two bodies'
// rate of the longitude there.
template< class F >
[[nodiscard]] std::expected< double, Error > arc_move( const Data< F >& d, const Eigen::VectorXd& z, double change )
{
    if ( !( d.threshold > 0.0 ) || !( d.setup.arrival_margin > 0.0 ) )
    {
        return 0.0;
    }
    const std::vector< ci::Node > law = law_nodes( d, z );
    const auto s = segment_of( d, z, law, d.segments - 1 );
    if ( !s )
    {
        return std::unexpected{ s.error() };
    }
    const auto end = dynamics::fly_arcs_values( *d.f, *s, typename F::Mode{}, d.setup.flight, d.setup.events );
    if ( !end )
    {
        return std::unexpected{ error( "the arrival's flight: " + end.error().message ) };
    }
    const Vec6d e = elements_of( end->x, d.setup.mu ).value;
    const double w = 1.0 + e[1] * std::cos( e[5] ) + e[2] * std::sin( e[5] );
    const double rate = std::sqrt( d.setup.mu / ( e[0] * e[0] * e[0] ) ) * w * w;
    const double half = 0.5 * std::numbers::pi * d.setup.fraction;
    const double arc = 2.0 * half / rate;
    const double coast = ( std::numbers::pi - ( 2.0 * half ) ) / rate;
    // The time since the nearest node's arc began: negative in the coast before it, beyond `arc` in the one after.
    const double since = ( std::remainder( e[5] - std::atan2( e[4], e[3] ), std::numbers::pi ) + half ) / rate;
    const double margin = std::min( d.setup.arrival_margin, 0.25 ) * arc;
    const double room = std::min( margin + ( 2.0 * std::fabs( change ) ), 0.5 * arc );
    if ( change >= 0.0 )
    {
        if ( since < margin )
        {
            return margin - since; // into this arc
        }
        return since > arc - room ? ( arc - since ) + coast + margin : 0.0; // on to the next arc
    }
    if ( since > arc - margin )
    {
        return ( arc - margin ) - since; // back into this arc
    }
    return since < room ? -( since + coast + margin ) : 0.0; // back to the arc before
}

// Spec 0041 (2) with (20): what to move the duration by so that the arrival, the last segment's end at z, is out of
// the shadow, where the engine is off and the duration moves nothing of the target's rows: on to where the light
// comes back (the flight from the arrival with the engine off, as it is in the shadow), and a margin beyond, the
// setup's share of half a revolution there.
template< class F >
[[nodiscard]] std::expected< double, Error > shadow_move( const Data< F >& d, const Eigen::VectorXd& z )
{
    if ( !d.setup.eclipses || !( d.setup.arrival_margin > 0.0 ) )
    {
        return 0.0;
    }
    const std::vector< ci::Node > law = law_nodes( d, z );
    const auto s = segment_of( d, z, law, d.segments - 1 );
    if ( !s )
    {
        return std::unexpected{ s.error() };
    }
    const auto end = dynamics::fly_arcs_values( *d.f, *s, typename F::Mode{}, d.setup.flight, d.setup.events );
    if ( !end )
    {
        return std::unexpected{ error( "the arrival's flight: " + end.error().message ) };
    }
    const auto lit = dynamics::detail::arcs_impl::lit_at( *d.f, *s, s->end, end->x );
    if ( !lit )
    {
        return std::unexpected{ lit.error() };
    }
    if ( *lit )
    {
        return 0.0;
    }
    const Vec6d e = elements_of( end->x, d.setup.mu ).value;
    const double period = 2.0 * std::numbers::pi * std::sqrt( e[0] * e[0] * e[0] / d.setup.mu );
    if constexpr ( dynamics::Shaded< F > )
    {
        const dynamics::StopCondition< dynamics::ShadowEdge< F > > out{
            .g = { .f = d.f, .light = d.setup.light_threshold }, .crossing = dynamics::Crossing::Rising
        };
        const auto settings = dynamics::detail::two_pass_impl::pass1_settings( d.setup.flight.state );
        const auto coast = dynamics::propagate_events(
            *d.f, settings, d.setup.events, out, s->end, end->x,
            s->end + time_frames::Duration::nearest( period ).value(), 0.0, typename F::Mode{},
            d.setup.flight.state.reserve );
        if ( !coast || !coast->state.stopped )
        {
            return std::unexpected{ error( "the arrival in the shadow: no light within a revolution after it" ) };
        }
        const double margin = std::min( d.setup.arrival_margin, 0.25 ) * 0.5 * period;
        return ( coast->trajectory.end.t - s->end ).to_seconds() + margin;
    }
    else
    {
        return 0.0;
    }
}

// (20) and spec 0041 (2): the arrival moved into a thrust arc and out of the shadow, each move from where the one
// before left it, until neither moves it (four rounds at most).
template< class F >
[[nodiscard]] std::expected< double, Error > arrival_move( const Data< F >& d, const Eigen::VectorXd& z, double change )
{
    double total = 0.0;
    Eigen::VectorXd moved = z;
    for ( int round = 0; round < 4; ++round )
    {
        const auto arc = arc_move( d, moved, change );
        if ( !arc )
        {
            return arc;
        }
        moved[d.duration()] += *arc;
        const auto light = shadow_move( d, moved );
        if ( !light )
        {
            return light;
        }
        moved[d.duration()] += *light;
        total += *arc + *light;
        if ( *arc == 0.0 && *light == 0.0 )
        {
            break;
        }
    }
    return total;
}

// (15): the transfer solved in the setup's stages. Each stage's target is that share of the way from the rows the
// first guess leaves to the target's own; each stage after the first is a problem of its own about the stage before's
// answer (its nodes' spheres, its slides (13), its scales: with one problem for every stage a LEO raise's later
// stages started with steps of a hundredth and ran out of iterations, with the updates kept across them too). A stage
// whose target is not met ends the solve.
// (20): the setup's problem with its first guess's arrival moved into a thrust arc.
template< class F >
[[nodiscard]] std::expected< FullShootingProblem< F >, Error > first_problem( const F& f, const FullShootingSetup& s )
{
    auto problem = full_shooting_problem( f, s );
    if ( !problem )
    {
        return problem;
    }
    const auto move = arrival_move( *problem->data, problem->z, 0.0 );
    if ( !move )
    {
        return std::unexpected{ move.error() };
    }
    if ( *move == 0.0 )
    {
        return problem;
    }
    FullShootingSetup moved = s;
    moved.duration += *move;
    return full_shooting_problem( f, moved );
}

// (15), (20): the next stage's problem, about this one's answer z, its arrival in a thrust arc with room for the stage.
template< class F >
[[nodiscard]] std::expected< FullShootingProblem< F >, Error > next_problem(
    const F& f, const Data< F >& d, const Eigen::VectorXd& z )
{
    FullShootingSetup centred = recentred( d, z );
    const auto move = arrival_move( d, z, centred.duration - d.setup.duration );
    if ( !move )
    {
        return std::unexpected{ move.error() };
    }
    centred.duration += *move;
    return full_shooting_problem( f, centred );
}

// (15), (18): the problem with a stage's rows (that share of the way from `reached`, the rows the first guess left, to
// the target's own; the last stage's the target's) and, where the stages are for their rows alone, no objective.
template< class F >
[[nodiscard]] SparseProblem stage_problem(
    const FullShootingProblem< F >& problem, const Eigen::VectorXd& reached, std::size_t stage,
    const FullShootingSetup& s )
{
    const auto& d = *problem.data;
    const double share = static_cast< double >( stage ) / static_cast< double >( s.stages );
    SparseProblem aimed = problem.problem;
    for ( std::size_t r = 0; stage < s.stages && r < d.targets; ++r )
    {
        auto& row = aimed.constraints[static_cast< std::size_t >( d.target_row( r ) )];
        const double from = reached[static_cast< Eigen::Index >( r )];
        row.target = from + share * ( row.target - from );
    }
    if ( s.feasible_stages )
    {
        aimed.objective = []( const Eigen::VectorXd& x ) -> std::expected< ObjectiveValue, Error >
        { return ObjectiveValue{ .f = 0.0, .gradient = Eigen::VectorXd::Zero( x.size() ) }; };
    }
    return aimed;
}

template< class F >
[[nodiscard]] std::expected< Staged< F >, Error > solve_stages(
    const F& f, const FullShootingSetup& s, const SqpOptions& options,
    const std::shared_ptr< QuasiNewtonCounts >& updates )
{
    auto problem = first_problem( f, s );
    if ( !problem )
    {
        return std::unexpected{ problem.error() };
    }
    Staged< F > staged{ .problem = std::move( *problem ), .out = {} };
    const Eigen::VectorXd reached =
        staged.problem.g.tail( static_cast< Eigen::Index >( staged.problem.data->targets ) );
    FullShootingResult& out = staged.out;
    std::vector< SqpIteration > history;
    FullShootingCounts seen; // the current problem's evaluations counted so far
    int iterations = 0;
    // One solve of the current problem with the rows and the objective of `aimed`, from `from`.
    const auto run = [&]( SparseProblem aimed, const Eigen::VectorXd& from,
                          const SqpOptions& o ) -> std::expected< SqpResult, Error >
    {
        const auto& d = *staged.problem.data;
        staged.aimed = aimed;
        auto updated = lunopt::with_hessian_by_updates(
            std::move( aimed ), lunopt::QuasiNewtonOptions{ .update = s.update, .memory = s.memory }, {}, updates );
        if ( !updated )
        {
            return std::unexpected{ Error( updated.error() ) };
        }
        auto sqp = minimise_sparse( *updated, from, o );
        if ( !sqp )
        {
            return std::unexpected{ Error( sqp.error() ) };
        }
        out.stage_iterations.push_back( sqp->iterations );
        iterations += sqp->iterations;
        history.insert( history.end(), sqp->history.begin(), sqp->history.end() );
        out.counts.values += d.counts->values - seen.values;
        out.counts.derivatives += d.counts->derivatives - seen.derivatives;
        out.counts.values_seconds += d.counts->values_seconds - seen.values_seconds;
        out.counts.derivatives_seconds += d.counts->derivatives_seconds - seen.derivatives_seconds;
        out.counts.pass1_seconds += d.counts->pass1_seconds - seen.pass1_seconds;
        out.counts.jacobian_seconds += d.counts->jacobian_seconds - seen.jacobian_seconds;
        out.counts.pass2_seconds += d.counts->pass2_seconds - seen.pass2_seconds;
        out.counts.nodes += d.counts->nodes - seen.nodes;
        out.counts.kept += d.counts->kept - seen.kept;
        seen = *d.counts;
        return std::move( *sqp );
    };
    for ( std::size_t stage = 1; stage <= s.stages; ++stage )
    {
        SqpOptions stage_options = options;
        stage_options.optimality =
            stage < s.stages ? std::max( options.optimality, s.stage_optimality ) : options.optimality;
        auto sqp = run( stage_problem( staged.problem, reached, stage, s ), staged.problem.z, stage_options );
        if ( !sqp )
        {
            return std::unexpected{ sqp.error() };
        }
        out.sqp = std::move( *sqp );
        if ( !out.sqp.met )
        {
            break; // the stage's target not met: the answer is this stage's, as far as it came
        }
        ++out.stages;
        if ( stage == s.stages )
        {
            break;
        }
        const auto& d = *staged.problem.data;
        staged.turned += d.node_of( out.sqp.z );
        auto next = next_problem( f, d, out.sqp.z );
        if ( !next )
        {
            return std::unexpected{ next.error() };
        }
        staged.problem = std::move( *next );
        seen = {};
    }
    if ( s.feasible_stages && out.stages == s.stages )
    {
        // (18): the optimisation, in the last stage's own problem from its answer, which meets the rows: the solver's
        // answer is then never worse than it. Its answer where it meets the rows.
        const Eigen::VectorXd feasible = out.sqp.z;
        auto best = run( staged.problem.problem, feasible, options );
        if ( !best )
        {
            return std::unexpected{ best.error() };
        }
        if ( best->met )
        {
            out.sqp = std::move( *best );
        }
        else
        {
            out.sqp.converged = false;
            out.sqp.stop = best->stop;
        }
    }
    out.sqp.iterations = iterations;
    out.sqp.history = std::move( history );
    out.sqp.converged = out.sqp.converged && out.stages == s.stages; // of the target itself
    return staged;
}

} // namespace detail::full_shooting_impl

// Spec 0030: the transfer solved in the full dynamics from the first guess, by LUNOPT's sparse SQP on the quasi-Newton
// updates of the setup.
template< class F >
[[nodiscard]] std::expected< FullShootingResult, Error > full_shooting(
    const F& f, const FullShootingSetup& s, const SqpOptions& options = { .optimality = 1e-6 } )
{
    namespace impl = detail::full_shooting_impl;
    auto updates = std::make_shared< QuasiNewtonCounts >();
    auto solved = impl::solve_stages( f, s, options, updates );
    if ( !solved )
    {
        return std::unexpected{ solved.error() };
    }
    const auto& d = *solved->problem.data;
    FullShootingResult out = std::move( solved->out );
    const Eigen::VectorXd& z = out.sqp.z;
    out.duration = z[d.duration()];
    out.node = solved->turned + ( out.stages == s.stages ? d.node_of( z ) : 0.0 );
    const auto law = impl::law_nodes( d, z );
    for ( const auto& node : law )
    {
        out.nodes.push_back( node.value );
    }
    for ( std::size_t j = 0; j < d.segments; ++j )
    {
        const impl::Start x = impl::start_of( d, z, j );
        out.times.push_back( d.time( j, out.duration ) );
        out.states.push_back( x.x );
        out.masses.push_back( x.mass );
    }
    out.times.push_back( d.time( d.segments, out.duration ) );
    for ( std::size_t j = 0; j < d.segments; ++j )
    {
        const auto segment = impl::segment_of( d, z, law, j );
        if ( !segment )
        {
            return std::unexpected{ segment.error() };
        }
        const auto end = dynamics::fly_arcs_values( f, *segment, typename F::Mode{}, d.setup.flight, d.setup.events );
        if ( !end )
        {
            return std::unexpected{ end.error() };
        }
        out.on_time += end->on_time;
        out.switches += end->switches;
        if ( j + 1 == d.segments ) // (19): the arrival is the last flight's end
        {
            out.states.push_back( end->x );
            out.masses.push_back( end->mass );
        }
    }
    const auto t = impl::epoch_of( d, d.segments, out.duration );
    if ( !t )
    {
        return std::unexpected{ t.error() };
    }
    const auto mean = impl::mean_of( d, *t, out.states.back() );
    if ( !mean )
    {
        return std::unexpected{ mean.error() };
    }
    out.arrival = *mean;
    out.propellant = s.mass - out.masses.back();
    const auto& constraints = solved->problem.problem.constraints;
    for ( std::size_t r = 0; r < constraints.size() && std::cmp_less( r, out.sqp.residual.size() ); ++r )
    {
        out.rows.push_back( constraints[r].name );
        out.violations.push_back( out.sqp.residual[static_cast< Eigen::Index >( r )] / constraints[r].tolerance );
    }
    out.updates = *updates;
    if ( s.diagnose )
    {
        auto diagnosis = diagnose( solved->aimed, out.sqp );
        if ( !diagnosis )
        {
            return std::unexpected{ Error( diagnosis.error() ) };
        }
        out.diagnosis = std::move( *diagnosis );
    }
    return out;
}

// Compiled once for the model's dynamics, plain and turned (ADR-0033; src/transfers.cpp).
extern template std::expected< FullShootingResult, Error > full_shooting(
    const dynamics::ModelDynamics< double >&, const FullShootingSetup&, const SqpOptions& );
extern template std::expected< FullShootingResult, Error > full_shooting(
    const dynamics::Rotated< dynamics::ModelDynamics< double > >&, const FullShootingSetup&, const SqpOptions& );

} // namespace lunorbit::problem
