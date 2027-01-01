// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Python bindings of low-thrust transfers on the averaged dynamics (spec 0028 increments 1, 2 and 4): the averaged
// model, the transfer's setup and target, the averaged state of mean elements and back, the averaged start of an
// osculating state, Edelbaum's transfer, the fastest transfer by collocation on the sparse SQP, and the law flown by
// increment 1's integrator; the transfer's frame, the mean elements by numerical averaging and back ((27), (28)), and
// the law flown in a model's dynamics ((29)). Units as in C++: km, km/s, kN, kg, seconds, radians.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <numbers>
#include <optional>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/sample_batch.hpp"
#include "lunorbit/dynamics/host/state_jacobians.hpp"
#include "lunorbit/dynamics/host/steered.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/sample_flight.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/attitude.hpp"
#include "lunorbit/problem/host/attitude_transfer.hpp"
#include "lunorbit/problem/host/collocation.hpp"
#include "lunorbit/problem/host/design_law.hpp"
#include "lunorbit/problem/host/full_shooting.hpp"
#include "lunorbit/problem/host/hybrid.hpp"
#include "lunorbit/problem/host/phases.hpp"
#include "lunorbit/problem/host/samples.hpp"
#include "lunorbit/problem/host/sqp_diagnosis.hpp"
#include "lunorbit/problem/host/transfer.hpp"
#include "lunorbit/problem/host/transfer_config.hpp"

#include "common.hpp"
#include "described.hpp"

#ifdef LUNORBIT_PYTHON_CUDA
#include "lunorbit/gpu/host/attitude.hpp"
#include "lunorbit/gpu/host/averaged.hpp"
#include "lunorbit/gpu/host/device.hpp"
#include "lunorbit/gpu/host/samples.hpp"
#endif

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
namespace pr = lunorbit::problem;
using namespace nb::literals;
using Vector5 = Eigen::Matrix< double, 5, 1 >;
using Vector6 = Eigen::Matrix< double, 6, 1 >;

[[noreturn]] void fail( std::string message )
{
    raise( lunorbit::Error{ .component = "problem.python", .message = std::move( message ) } );
}

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0028 (44): the optimum's partials to q = ( p [km], f, g, h, k, m [kg] of the start, ln thrust ).
struct TransferSensitivity
{
    std::vector< Eigen::MatrixXd > nodes{};  // K of 5 x 7
    Eigen::VectorXd duration{};              // 7
    Eigen::MatrixXd fractions{};             // F x 7
    std::vector< Eigen::MatrixXd > states{}; // 2 N + 1 of 6 x 7
    double residual{ 0.0 };
};

// What a collocated transfer found, with numpy arrays.
struct CollocatedTransfer
{
    bool converged{ false };
    bool met{ false };
    std::string stop{}; // LUNOPT's stop_name: converged, iterations, stalled, infeasible, feasible, time
    int iterations{ 0 };
    int evaluations{ 0 };
    double stationarity{ 0.0 };
    double duration{ 0.0 };
    double delta_v{ 0.0 };
    double propellant{ 0.0 };
    Vector6 end{ Vector6::Zero() };
    Eigen::MatrixXd nodes{};           // K x 5: the unit costates of ( ln p, f, g, h, k ) at s_j = j / ( K - 1 )
    Eigen::VectorXd fractions{};       // the free fractions: one, or one per node; none where the model's
    Eigen::VectorXd times{};           // 2 N + 1: seconds from the start, the mesh points and midpoints
    Eigen::MatrixXd states{};          // ( 2 N + 1 ) x 6: p [km], f, g, h, k, the mass [kg]
    Eigen::VectorXd path_excursions{}; // spec 0028 (83): each path constraint's worst excursion between the points
    std::vector< std::vector< double > > places{}; // spec 0028 (91), (92): each path constraint's places as solved
    std::size_t place_rounds{ 0 };                 // (92): the rounds that added places
    std::optional< TransferSensitivity > sensitivity{};
    std::vector< pr::SqpIteration > history{};     // spec 0028 revision 14: the SQP's iterations
    std::optional< pr::SqpDiagnosis > diagnosis{}; // spec 0028 (53), where asked
};

// Spec 0028 (46) to (48): what a transfer of phases found, each phase's as a CollocatedTransfer (its times from the
// transfer's start).
struct PhasedTransfer
{
    bool converged{ false };
    bool met{ false };
    std::string stop{};
    int iterations{ 0 };
    int evaluations{ 0 };
    double stationarity{ 0.0 };
    double duration{ 0.0 };
    double delta_v{ 0.0 };
    double propellant{ 0.0 };
    Vector6 end{ Vector6::Zero() };
    std::vector< CollocatedTransfer > phases{};
    std::vector< pr::SqpIteration > history{};
    std::optional< pr::SqpDiagnosis > diagnosis{};
};
// NOLINTEND(readability-redundant-member-init)

TransferSensitivity convert( const pr::CollocationSensitivity& s )
{
    TransferSensitivity out{ .duration = s.duration.transpose(), .residual = s.residual };
    for ( const auto& n : s.nodes )
    {
        out.nodes.emplace_back( n );
    }
    out.fractions.resize( static_cast< Eigen::Index >( s.fractions.size() ), pr::CollocationSensitivity::parameters );
    for ( std::size_t j = 0; j < s.fractions.size(); ++j )
    {
        out.fractions.row( static_cast< Eigen::Index >( j ) ) = s.fractions[j];
    }
    for ( const auto& y : s.states )
    {
        out.states.emplace_back( y );
    }
    return out;
}

CollocatedTransfer convert( const pr::CollocationResult& r )
{
    CollocatedTransfer out{ .converged = r.sqp.converged,
                            .met = r.sqp.met,
                            .stop = std::string( pr::stop_name( r.sqp.stop ) ),
                            .iterations = r.sqp.iterations,
                            .evaluations = r.sqp.evaluations,
                            .stationarity = r.sqp.stationarity,
                            .duration = r.outcome.duration,
                            .delta_v = r.outcome.delta_v,
                            .propellant = r.outcome.propellant,
                            .end = r.outcome.end };
    out.fractions =
        Eigen::Map< const Eigen::VectorXd >( r.fractions.data(), static_cast< Eigen::Index >( r.fractions.size() ) );
    out.path_excursions = Eigen::Map< const Eigen::VectorXd >(
        r.path_excursions.data(), static_cast< Eigen::Index >( r.path_excursions.size() ) );
    out.places = r.places;
    out.place_rounds = r.place_rounds;
    const auto k = static_cast< Eigen::Index >( r.nodes.size() );
    out.nodes.resize( k, 5 );
    for ( Eigen::Index j = 0; j < k; ++j )
    {
        out.nodes.row( j ) = r.nodes[static_cast< std::size_t >( j )].transpose();
    }
    const auto points = static_cast< Eigen::Index >( r.states.size() );
    out.times.resize( points );
    out.states.resize( points, 6 );
    for ( Eigen::Index i = 0; i < points; ++i )
    {
        out.times[i] = r.outcome.duration * static_cast< double >( i ) / static_cast< double >( points - 1 );
        out.states.row( i ) = r.states[static_cast< std::size_t >( i )].transpose();
    }
    out.history = r.sqp.history;
    return out;
}

// Spec 0028 revision 14: a Python callable as the SQP's report of each iteration, the GIL taken for each call (the
// solve runs without it); none: quiet.
std::function< void( const pr::SqpIteration& ) > reporter( const std::optional< nb::callable >& progress )
{
    if ( !progress )
    {
        return {};
    }
    return [&f = *progress]( const pr::SqpIteration& it )
    {
        const nb::gil_scoped_acquire gil;
        f( it );
    };
}

PhasedTransfer convert( const pr::PhasedResult& r )
{
    PhasedTransfer out{ .converged = r.sqp.converged,
                        .met = r.sqp.met,
                        .stop = std::string( pr::stop_name( r.sqp.stop ) ),
                        .iterations = r.sqp.iterations,
                        .evaluations = r.sqp.evaluations,
                        .stationarity = r.sqp.stationarity,
                        .duration = r.outcome.duration,
                        .delta_v = r.outcome.delta_v,
                        .propellant = r.outcome.propellant,
                        .end = r.outcome.end,
                        .history = r.sqp.history };
    double start = 0.0;
    for ( const auto& phase : r.phases )
    {
        CollocatedTransfer t = convert( phase );
        t.converged = out.converged;
        t.met = out.met;
        t.stop = out.stop;
        t.times.array() += start;
        start += phase.outcome.duration;
        out.phases.push_back( std::move( t ) );
    }
    return out;
}

std::vector< dyn::Costates< double > > nodes_of( const Eigen::MatrixXd& nodes )
{
    if ( nodes.cols() != 5 || nodes.rows() < 2 )
    {
        fail( std::format( "nodes of {} x {}: at least two rows of five costates", nodes.rows(), nodes.cols() ) );
    }
    std::vector< dyn::Costates< double > > out;
    out.reserve( static_cast< std::size_t >( nodes.rows() ) );
    for ( Eigen::Index j = 0; j < nodes.rows(); ++j )
    {
        out.emplace_back( nodes.row( j ).transpose() );
    }
    return out;
}

// The transfer's frame (spec 0028 (18)): the Earth's equator at t0 from the model's Earth orientation; a model without
// one (J2 about ICRF's z) flies in ICRF's axes. About another centre than the Earth the axes are the caller's (spec
// 0041 section 3.2: about the Moon `lunorbit.transfer.moon_equator_axes`).
lunorbit::Mat3d transfer_axes( const dyn::Model& model, const Tdb& t0 )
{
    const dyn::ModelDescription& d = model.description();
    for ( const dyn::BodyDescription& b : d.bodies )
    {
        if ( b.name == d.dynamics.center && b.naif_id != 399 )
        {
            fail(
                std::format(
                    "axes: required about {} (the transfer's frame; about the Moon "
                    "lunorbit.transfer.moon_equator_axes( universe, epoch ))",
                    b.name ) );
        }
    }
    if ( !d.earth_orientation )
    {
        return lunorbit::Mat3d::Identity();
    }
    return unwrap( pr::equator_axes( model.earth_orientation(), t0 ) );
}

lunorbit::Mat3d axes_or( const dyn::Model& model, const Tdb& t, const std::optional< lunorbit::Mat3d >& axes )
{
    if ( !axes )
    {
        return transfer_axes( model, t );
    }
    const lunorbit::Mat3d& q = *axes;
    // The determinant by the triple product of the rows (Eigen's needs its LU module).
    const double handed = q( 0, 0 ) * ( q( 1, 1 ) * q( 2, 2 ) - q( 1, 2 ) * q( 2, 1 ) ) -
                          q( 0, 1 ) * ( q( 1, 0 ) * q( 2, 2 ) - q( 1, 2 ) * q( 2, 0 ) ) +
                          q( 0, 2 ) * ( q( 1, 0 ) * q( 2, 1 ) - q( 1, 1 ) * q( 2, 0 ) );
    if ( !( q * q.transpose() - lunorbit::Mat3d::Identity() ).isZero( 1e-12 ) || !( handed > 0.0 ) )
    {
        fail( "axes: a rotation (orthonormal rows, right-handed)" );
    }
    return *axes;
}

dyn::EquinoctialMeanOptions mean_options( double rtol, double atol, double tolerance, int max_iterations )
{
    if ( !( rtol > 0.0 ) || !( atol > 0.0 ) || !( tolerance > 0.0 ) || max_iterations < 1 )
    {
        fail( "positive rtol, atol and tolerance, at least one iteration" );
    }
    return dyn::EquinoctialMeanOptions{ .integration = dyn::Options{ .rtol = rtol, .atol = atol },
                                        .tolerance = tolerance,
                                        .max_iterations = max_iterations };
}

// The model's dynamics in the transfer's axes, passed to `run`.
template< class R >
auto in_axes( const dyn::Model& model, const lunorbit::Mat3d& q, R&& run )
{
    const auto f = model.dynamics();
    using Fm = std::remove_cvref_t< decltype( f ) >;
    const dyn::Rotated< Fm > turned{ .f = &f, .q = q };
    return std::forward< R >( run )( turned );
}

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// The law flown (spec 0028 (29)), with numpy arrays.
struct FlownTransfer
{
    Tdb end_epoch{};
    Vector6 end{ Vector6::Zero() };
    double end_mass{ 0.0 };
    Eigen::VectorXd times{};    // the revolutions' epochs, seconds from the start
    Eigen::MatrixXd means{};    // n x 6: the flight's mean ( p, f, g, h, k ) and the mass
    Eigen::MatrixXd designed{}; // n x 6: the averaged arc there
    Vector6 designed_end{ Vector6::Zero() };
    std::int64_t steps{ 0 };
    std::int64_t evaluations{ 0 };
    double on_time{ 0.0 };
    std::size_t switches{ 0 };
};
// NOLINTEND(readability-redundant-member-init)

FlownTransfer convert( const pr::FlownTransfer& f, const Tdb& t0 );

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0031: a law flown by many samples, as Python sees them: each one's end (the state, the design's mass, the
// integrator's steps), why it failed (empty: it flew).
struct FlownSamples
{
    Eigen::MatrixXd ends{}; // N x 6
    Eigen::VectorXd masses{};
    Eigen::VectorXd steps{};
    std::vector< std::string > failures{};
};
// NOLINTEND(readability-redundant-member-init)

// The samples of Python's arrays: starts (N x 6), masses (N), spacecraft (N x 5: the thrust's and the exhaust's
// scales, the pointing error R, T, N [rad]), until (N; None: 0, the law's end).
std::vector< pr::FlightSample > samples_of(
    const Eigen::MatrixXd& starts, const Eigen::VectorXd& masses, const Eigen::MatrixXd& spacecraft,
    const std::optional< Eigen::VectorXd >& until )
{
    const auto n = starts.rows();
    if ( starts.cols() != 6 || masses.size() != n || spacecraft.rows() != n || spacecraft.cols() != 5 ||
         ( until && until->size() != n ) )
    {
        fail( "fly_samples: starts N x 6, masses N, spacecraft N x 5 (thrust, exhaust, R, T, N), until N" );
    }
    std::vector< pr::FlightSample > out( static_cast< std::size_t >( n ) );
    for ( Eigen::Index k = 0; k < n; ++k )
    {
        auto& sample = out[static_cast< std::size_t >( k )];
        sample.x0 = starts.row( k ).transpose();
        sample.mass = masses[k];
        sample.spacecraft = pr::SampleSpacecraft{ .thrust = spacecraft( k, 0 ),
                                                  .exhaust = spacecraft( k, 1 ),
                                                  .pointing = lunorbit::Vec3d{ spacecraft( k, 2 ), spacecraft( k, 3 ),
                                                                               spacecraft( k, 4 ) } };
        sample.until = until ? ( *until )[k] : 0.0;
    }
    return out;
}

// Spec 0031 increment 3: a batch's ends (its refused samples, its ends' errors) as Python sees them.
FlownSamples convert( const pr::SampleBatchOf& batch, const std::vector< dyn::SampleOutcome >& ends )
{
    const auto n = static_cast< Eigen::Index >( ends.size() );
    FlownSamples out{ .ends = Eigen::MatrixXd::Zero( n, 6 ),
                      .masses = Eigen::VectorXd::Zero( n ),
                      .steps = Eigen::VectorXd::Zero( n ),
                      .failures = std::vector< std::string >( ends.size() ) };
    for ( Eigen::Index k = 0; k < n; ++k )
    {
        const auto i = static_cast< std::size_t >( k );
        const auto& refused = batch.refused[i];
        if ( refused || ends[i].error.status != dyn::IntegrationStatus::Ok )
        {
            out.failures[i] = refused ? refused->message : dyn::to_error( ends[i].error ).message;
            out.ends.row( k ).setConstant( std::numeric_limits< double >::quiet_NaN() );
            out.masses[k] = std::numeric_limits< double >::quiet_NaN();
            continue;
        }
        out.ends.row( k ) = ends[i].x.transpose();
        out.masses[k] = batch.masses[i];
        out.steps[k] = static_cast< double >( ends[i].steps );
    }
    return out;
}

FlownSamples convert( const std::vector< std::expected< pr::FlownTransfer, lunorbit::Error > >& flown )
{
    const auto n = static_cast< Eigen::Index >( flown.size() );
    FlownSamples out{ .ends = Eigen::MatrixXd::Zero( n, 6 ),
                      .masses = Eigen::VectorXd::Zero( n ),
                      .steps = Eigen::VectorXd::Zero( n ),
                      .failures = std::vector< std::string >( flown.size() ) };
    for ( Eigen::Index k = 0; k < n; ++k )
    {
        const auto& f = flown[static_cast< std::size_t >( k )];
        if ( !f )
        {
            out.failures[static_cast< std::size_t >( k )] = f.error().message;
            out.ends.row( k ).setConstant( std::numeric_limits< double >::quiet_NaN() );
            out.masses[k] = std::numeric_limits< double >::quiet_NaN();
            continue;
        }
        out.ends.row( k ) = f->end.transpose();
        out.masses[k] = f->end_mass;
        out.steps[k] = static_cast< double >( f->steps );
    }
    return out;
}

// Spec 0028 (61): the hybrid transfer as Python sees it.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct HybridTransfer
{
    PhasedTransfer design{};
    Vector6 start{ Vector6::Zero() };
    FlownTransfer flight{};
    Vector6 flown_end{ Vector6::Zero() };
    std::array< double, 5 > bias{};
    std::vector< pr::HybridStep > steps{};
    bool agreed{ false };
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0030: the transfer solved again in the full dynamics, as Python sees it.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct FullShootingTransfer
{
    bool converged{ false };
    bool met{ false };
    std::string stop{};
    int iterations{ 0 };
    double duration{ 0.0 };
    double propellant{ 0.0 };
    double node{ 0.0 };      // the angle the start's node moved by [rad]
    std::size_t stages{ 0 }; // the stages solved
    std::vector< int > stage_iterations{};
    std::vector< std::string > rows{};
    std::vector< double > violations{};
    std::optional< pr::SqpDiagnosis > diagnosis{};
    Eigen::MatrixXd nodes{};  // K x 5
    Eigen::VectorXd times{};  // the segments' ends, seconds from the start
    Eigen::MatrixXd states{}; // ( N + 1 ) x 6, osculating, in the transfer's frame
    Eigen::VectorXd masses{};
    Vector6 arrival{ Vector6::Zero() }; // the last state's mean ( p, f, g, h, k ) and the mass
    double on_time{ 0.0 };
    std::size_t switches{ 0 };
    int values{ 0 };
    int derivatives{ 0 };
    double values_seconds{ 0.0 };
    double derivatives_seconds{ 0.0 };
    double pass1_seconds{ 0.0 };
    double jacobian_seconds{ 0.0 };
    double pass2_seconds{ 0.0 };
    std::size_t nodes_evaluated{ 0 };
    int kept_flights{ 0 };
    std::vector< pr::SqpIteration > history{};
};
// NOLINTEND(readability-redundant-member-init)

std::vector< dyn::Costates< double > > guess_of( const std::optional< Eigen::MatrixXd >& nodes );

// Spec 0030's setup from the averaged setup (its engine, its fraction, its target, its x0's mass) and the first guess.
pr::FullShootingSetup full_shooting_setup(
    const Tdb& t0, const Vector6& x0, const pr::TransferSetup& setup, const Eigen::MatrixXd& nodes, double duration,
    const std::string& update )
{
    const auto& m = setup.model;
    if ( setup.duration > 0.0 || setup.fraction != pr::FractionForm::Given || setup.start || !setup.path.empty() ||
         m.placement != dyn::Placement::Nodes || m.sun_exclusion > 0.0 )
    {
        fail(
            "full_shooting: the fastest transfer of the model's fraction, the arcs at the nodes, a fixed start, no "
            "path constraints and no zone about the Sun's line, for now (spec 0030)" );
    }
    pr::FullShootingSetup s{ .epoch = t0,
                             .x0 = lunorbit::Vec6d{ x0 },
                             .mass = setup.x0[5],
                             .mu = m.mu,
                             .thrust = m.thrust,
                             .exhaust = m.exhaust,
                             .fraction = std::min( m.fraction, 1.0 ),
                             .eclipses = m.eclipses,
                             .target = setup.target,
                             .nodes = guess_of( nodes ),
                             .duration = duration };
    if ( update == "rank_one" )
    {
        s.update = pr::QuasiNewtonUpdate::SymmetricRankOne;
    }
    else if ( update == "limited_bfgs" )
    {
        s.update = pr::QuasiNewtonUpdate::LimitedBfgs;
    }
    else if ( update == "damped_bfgs" )
    {
        s.update = pr::QuasiNewtonUpdate::DampedBfgs;
    }
    else
    {
        fail( std::format( "update: 'rank_one', 'limited_bfgs' or 'damped_bfgs', not '{}'", update ) );
    }
    return s;
}

FullShootingTransfer convert( const pr::FullShootingResult& r )
{
    FullShootingTransfer out{ .converged = r.sqp.converged,
                              .met = r.sqp.met,
                              .stop = std::string( pr::stop_name( r.sqp.stop ) ),
                              .iterations = r.sqp.iterations,
                              .duration = r.duration,
                              .propellant = r.propellant,
                              .node = r.node,
                              .stages = r.stages,
                              .stage_iterations = r.stage_iterations,
                              .rows = r.rows,
                              .violations = r.violations,
                              .diagnosis = r.diagnosis,
                              .on_time = r.on_time,
                              .switches = r.switches,
                              .values = r.counts.values,
                              .derivatives = r.counts.derivatives,
                              .values_seconds = r.counts.values_seconds,
                              .derivatives_seconds = r.counts.derivatives_seconds,
                              .pass1_seconds = r.counts.pass1_seconds,
                              .jacobian_seconds = r.counts.jacobian_seconds,
                              .pass2_seconds = r.counts.pass2_seconds,
                              .nodes_evaluated = r.counts.nodes,
                              .kept_flights = r.counts.kept,
                              .history = r.sqp.history };
    const auto k = static_cast< Eigen::Index >( r.nodes.size() );
    const auto n = static_cast< Eigen::Index >( r.states.size() );
    out.nodes.resize( k, 5 );
    for ( Eigen::Index j = 0; j < k; ++j )
    {
        out.nodes.row( j ) = r.nodes[static_cast< std::size_t >( j )].transpose();
    }
    out.states.resize( n, 6 );
    out.masses.resize( n );
    out.times.resize( n );
    for ( Eigen::Index j = 0; j < n; ++j )
    {
        out.states.row( j ) = r.states[static_cast< std::size_t >( j )].transpose();
        out.masses[j] = r.masses[static_cast< std::size_t >( j )];
        out.times[j] = r.times[static_cast< std::size_t >( j )];
    }
    out.arrival.head< 5 >() = r.arrival;
    out.arrival[5] = r.masses.back();
    return out;
}

// Spec 0028 (62): the joint hybrid transfer as Python sees it.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct JointTransfer
{
    bool converged{ false };
    bool met{ false };
    int iterations{ 0 };
    double duration{ 0.0 };
    double propellant{ 0.0 };
    Eigen::MatrixXd horizon_nodes{};
    Vector6 horizon_end{ Vector6::Zero() };
    Vector6 flown_end{ Vector6::Zero() };
    CollocatedTransfer rest{};
    HybridTransfer first{};
    std::vector< pr::SqpIteration > history{};
};
// NOLINTEND(readability-redundant-member-init)

FlownTransfer convert( const pr::FlownTransfer& f, const Tdb& t0 )
{
    FlownTransfer out{ .end_epoch = f.end_epoch,
                       .end = f.end,
                       .end_mass = f.end_mass,
                       .designed_end = f.designed_end,
                       .steps = f.steps,
                       .evaluations = f.evaluations,
                       .on_time = f.on_time,
                       .switches = f.switches };
    const auto n = static_cast< Eigen::Index >( f.revolutions.size() );
    out.times.resize( n );
    out.means.resize( n, 6 );
    out.designed.resize( n, 6 );
    for ( Eigen::Index j = 0; j < n; ++j )
    {
        const auto& r = f.revolutions[static_cast< std::size_t >( j )];
        out.times[j] = ( r.epoch - t0 ).to_seconds();
        out.means.row( j ).head< 5 >() = r.flown.transpose();
        out.means( j, 5 ) = r.mass;
        out.designed.row( j ) = r.designed.transpose();
    }
    return out;
}

// Spec 0028 (36): a fraction form by its name.
pr::FractionForm fraction_form( const std::string& name )
{
    if ( name == "given" )
    {
        return pr::FractionForm::Given;
    }
    if ( name == "one" )
    {
        return pr::FractionForm::One;
    }
    if ( name != "nodes" )
    {
        fail( std::format( "fraction '{}': 'given', 'one' or 'nodes'", name ) );
    }
    return pr::FractionForm::PerNode;
}

const char* fraction_name( pr::FractionForm form )
{
    switch ( form )
    {
    case pr::FractionForm::Given:
        return "given";
    case pr::FractionForm::One:
        return "one";
    case pr::FractionForm::PerNode:
        break;
    }
    return "nodes";
}

// Spec 0028 (82): a path constraint's function by its Python name.
pr::PathFunction path_function( const std::string& name )
{
    if ( name == "perigee_radius" )
    {
        return pr::PathFunction::PerigeeRadius;
    }
    if ( name == "apogee_radius" )
    {
        return pr::PathFunction::ApogeeRadius;
    }
    if ( name == "semi_major_axis" )
    {
        return pr::PathFunction::SemiMajorAxis;
    }
    if ( name == "eccentricity" )
    {
        return pr::PathFunction::Eccentricity;
    }
    if ( name == "sun_angle" )
    {
        return pr::PathFunction::SunAngle;
    }
    if ( name != "inclination" )
    {
        fail(
            std::format(
                "path constraint '{}': 'perigee_radius', 'apogee_radius', 'semi_major_axis', 'eccentricity', "
                "'inclination' or 'sun_angle'",
                name ) );
    }
    return pr::PathFunction::Inclination;
}

const char* path_function_name( pr::PathFunction f )
{
    switch ( f )
    {
    case pr::PathFunction::PerigeeRadius:
        return "perigee_radius";
    case pr::PathFunction::ApogeeRadius:
        return "apogee_radius";
    case pr::PathFunction::SemiMajorAxis:
        return "semi_major_axis";
    case pr::PathFunction::Eccentricity:
        return "eccentricity";
    case pr::PathFunction::SunAngle:
        return "sun_angle";
    case pr::PathFunction::Inclination:
        break;
    }
    return "inclination";
}

// A transfer's setup, checked (spec 0028 (21), (36) to (38)).
pr::TransferSetup transfer_setup(
    const dyn::AveragedModel& model, const Vector6& x0, const pr::TransferTarget& target, std::size_t nodes,
    double rtol, double atol, double duration, const std::string& fraction, double fraction_min, double fraction_max,
    const std::optional< pr::TransferTarget >& start, const std::vector< pr::PathConstraint >& path )
{
    if ( nodes < 2 || !( x0[0] > 0.0 ) || !( x0[5] > 0.0 ) || duration < 0.0 )
    {
        fail( "a transfer of at least two nodes from a positive p and mass, its duration 0 (free) or positive" );
    }
    return pr::TransferSetup{ .model = model,
                              .x0 = x0,
                              .target = target,
                              .start = start,
                              .nodes = nodes,
                              .integration = dyn::Options{ .rtol = rtol, .atol = atol },
                              .duration = duration,
                              .fraction = fraction_form( fraction ),
                              .fraction_min = fraction_min,
                              .fraction_max = fraction_max,
                              .path = path };
}

// The target, checked (spec 0028 (14), (25), (39)).
// A value, or None where it is NaN (free, or no bound).
std::optional< double > given( double v )
{
    return std::isnan( v ) ? std::optional< double >{} : std::optional{ v };
}

// A target's or a start's element: given, free (None) or within a range (spec 0028 (58)), checked.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct ElementSpec
{
    const char* name{ "" };
    std::optional< double > value{};
    std::optional< double > lower{};
    std::optional< double > upper{};
    double low{ 0.0 };  // the smallest value allowed
    double high{ 0.0 }; // the largest (not reached)
    bool low_open{ false };
};
// NOLINTEND(readability-redundant-member-init)

void check_element( const ElementSpec& x )
{
    const auto inside = [&]( double v ) { return ( x.low_open ? v > x.low : v >= x.low ) && v < x.high; };
    if ( x.value && ( x.lower || x.upper ) )
    {
        fail( std::format( "{}: a value or a range (its min and max), not both", x.name ) );
    }
    const bool valid = ( !x.value || inside( *x.value ) ) && ( !x.lower || inside( *x.lower ) ) &&
                       ( !x.upper || inside( *x.upper ) ) && ( !x.lower || !x.upper || *x.lower <= *x.upper );
    if ( !valid )
    {
        fail( std::format( "{}: within its domain, the range's min not above its max", x.name ) );
    }
}

// The target, checked (spec 0028 (14), (25), (39), (58)).
pr::TransferTarget transfer_target(
    std::optional< double > a, std::optional< double > i, std::optional< double > e, std::optional< double > aop,
    std::optional< double > raan, double tolerance_a, double tolerance_e, double tolerance_i, double node_rate,
    double perigee_rate, const std::array< std::optional< double >, 6 >& ranges )
{
    const auto& [a_min, a_max, e_min, e_max, i_min, i_max] = ranges;
    const double infinity = std::numeric_limits< double >::infinity();
    check_element(
        { .name = "a", .value = a, .lower = a_min, .upper = a_max, .low = 0.0, .high = infinity, .low_open = true } );
    check_element( { .name = "e", .value = e, .lower = e_min, .upper = e_max, .low = 0.0, .high = 1.0 } );
    check_element( { .name = "i", .value = i, .lower = i_min, .upper = i_max, .low = 0.0, .high = std::numbers::pi } );
    const bool valid = tolerance_a > 0.0 && tolerance_e > 0.0 && tolerance_i > 0.0 && std::isfinite( node_rate ) &&
                       std::isfinite( perigee_rate );
    if ( !valid )
    {
        fail( "positive tolerances, finite rates" );
    }
    const double free = std::numeric_limits< double >::quiet_NaN();
    return pr::TransferTarget{ .a = a.value_or( free ),
                               .e = e.value_or( free ),
                               .i = i.value_or( free ),
                               .aop = aop.value_or( free ),
                               .raan = raan.value_or( free ),
                               .tolerance_a = tolerance_a,
                               .tolerance_e = tolerance_e,
                               .tolerance_i = tolerance_i,
                               .node_rate = node_rate,
                               .perigee_rate = perigee_rate,
                               .a_min = a_min.value_or( free ),
                               .a_max = a_max.value_or( free ),
                               .e_min = e_min.value_or( free ),
                               .e_max = e_max.value_or( free ),
                               .i_min = i_min.value_or( free ),
                               .i_max = i_max.value_or( free ) };
}

// Fractions from Python: none, one value or one per node.
std::vector< double > fractions_of( const std::optional< Eigen::VectorXd >& fractions )
{
    if ( !fractions )
    {
        return {};
    }
    return { fractions->data(), fractions->data() + fractions->size() };
}

// The averaged model's constants, checked (spec 0028 increment 1, (30) to (32)).
dyn::AveragedModel averaged_model(
    double mu, double thrust, double exhaust, double j2, double radius, int samples, double fraction,
    double switch_width, const std::string& placement, const std::vector< double >& pointing, double j3,
    const std::optional< dyn::AveragedDrag >& drag, const std::optional< dyn::AveragedBodies >& bodies, bool eclipses,
    double shadow_width, double sun_exclusion, double exclusion_width )
{
    // Spec 0028 (85): the zone needs the Sun's place too; its half-angle in [0, 60 deg], its edge's width positive.
    const bool zone_valid = std::isfinite( sun_exclusion ) && sun_exclusion >= 0.0 &&
                            sun_exclusion <= std::numbers::pi / 3.0 && exclusion_width > 0.0 &&
                            ( sun_exclusion == 0.0 || bodies.has_value() );
    if ( !zone_valid )
    {
        fail(
            std::format(
                "sun_exclusion {} rad, exclusion_width {}: a half-angle in [0, 60 deg] (0: none) with the bodies' "
                "epoch (an AveragedBodies, its pulls may be off) for the Sun's place, a positive width",
                sun_exclusion, exclusion_width ) );
    }
    // Spec 0028 (74): the shadow needs the Sun's place (the bodies' epoch and frame) and the body's radius.
    if ( eclipses && ( !bodies || !( radius > 0.0 ) || !( shadow_width > 0.0 ) ) )
    {
        fail(
            std::format(
                "eclipses: the bodies' epoch (an AveragedBodies, its pulls may be off), the body's radius and "
                "a positive shadow width, not radius {} km, width {}",
                radius, shadow_width ) );
    }
    // Spec 0028 (68), (69): J3 and drag need the body's radius; drag a positive scale height.
    const dyn::AveragedDrag d = drag.value_or( dyn::AveragedDrag{} );
    const bool forces = std::isfinite( j3 ) && std::fabs( j3 ) < 0.1 && ( j3 == 0.0 || radius > 0.0 ) &&
                        d.cd_area >= 0.0 && d.reference_density >= 0.0 && d.scale_height > 0.0 &&
                        std::isfinite( d.reference_height ) && std::isfinite( d.rotation ) && d.flattening >= 0.0 &&
                        d.flattening < 0.5 && ( d.cd_area == 0.0 || radius > 0.0 );
    if ( !forces )
    {
        fail(
            std::format(
                "j3 {}, drag's c_D A {} km^2, density {} kg/km^3 at {} km, scale height {} km, flattening {}: J3 "
                "within 0.1 and drag with the body's radius, a positive scale height, nothing negative",
                j3, d.cd_area, d.reference_density, d.reference_height, d.scale_height, d.flattening ) );
    }
    if ( pointing.size() != 3 )
    {
        fail( std::format( "pointing: three angles [rad] about R, T, N, not {}", pointing.size() ) );
    }
    const bool valid = mu > 0.0 && thrust >= 0.0 && exhaust > 0.0 && j2 >= 0.0 && j2 < 0.1 &&
                       ( j2 == 0.0 || radius > 0.0 ) && samples >= 8 && fraction > 0.0 && fraction <= 1.0 &&
                       switch_width > 0.0;
    if ( !valid )
    {
        fail(
            std::format(
                "mu {}, thrust {} kN, exhaust {} km/s, j2 {}, radius {} km, samples {}, fraction {}, switch width {}: "
                "positive mu and exhaust, a thrust not negative (0: coasting), J2 in [0, 0.1) with a radius, 8 "
                "samples or more, a fraction in (0, 1], a positive width",
                mu, thrust, exhaust, j2, radius, samples, fraction, switch_width ) );
    }
    if ( placement != "nodes" && placement != "effectivity" )
    {
        fail( std::format( "placement '{}': 'nodes' or 'effectivity'", placement ) );
    }
    return dyn::AveragedModel{ .mu = mu,
                               .j2 = j2,
                               .radius = radius,
                               .thrust = thrust,
                               .exhaust = exhaust,
                               .samples = samples,
                               .fraction = fraction,
                               .switch_width = switch_width,
                               .placement = placement == "nodes" ? dyn::Placement::Nodes : dyn::Placement::Effectivity,
                               .pointing_r = pointing[0],
                               .pointing_t = pointing[1],
                               .pointing_n = pointing[2],
                               .j3 = j3,
                               .drag = d,
                               .bodies = bodies.value_or( dyn::AveragedBodies{} ),
                               .eclipses = eclipses,
                               .shadow_width = shadow_width,
                               .sun_exclusion = sun_exclusion,
                               .exclusion_width = exclusion_width };
}

// Costate nodes from Python: K x 5, or none.
std::vector< dyn::Costates< double > > guess_of( const std::optional< Eigen::MatrixXd >& nodes )
{
    std::vector< dyn::Costates< double > > out;
    if ( nodes )
    {
        if ( nodes->cols() != 5 )
        {
            fail( std::format( "a warm start's nodes: K x 5, not {} x {}", nodes->rows(), nodes->cols() ) );
        }
        for ( Eigen::Index j = 0; j < nodes->rows(); ++j )
        {
            out.emplace_back( nodes->row( j ).transpose() );
        }
    }
    return out;
}

// Spec 0028 (8), (30), (74): the thrust over the revolution of x under lambda at `points` true longitudes, at the
// rates' time t.
nb::dict thrust_profile(
    const dyn::AveragedModel& model, const Vector6& x, const Vector5& lambda, int points, double t )
{
    if ( points < 4 )
    {
        fail( std::format( "points {}: at least 4", points ) );
    }
    const dyn::AveragedState< double > state = x;
    const dyn::Costates< double > costates = lambda;
    const bool switched = model.fraction < 1.0;
    const auto sw = switched ? dyn::thrust_switch( state, costates, model, dyn::At< double >{ t } )
                             : dyn::ThrustSwitch< double >{ .threshold = 0.0, .radius = 1.0 };
    Eigen::VectorXd longitude( points );
    Eigen::VectorXd throttle = Eigen::VectorXd::Ones( points );
    Eigen::VectorXd light = Eigen::VectorXd::Ones( points );
    Eigen::VectorXd exclusion = Eigen::VectorXd::Ones( points );
    Eigen::VectorXd effectivity( points );
    Eigen::MatrixXd direction( points, 3 );
    for ( int j = 0; j < points; ++j )
    {
        longitude[j] = 2.0 * std::numbers::pi * j / points;
        const auto law = dyn::steering_at( state, costates, longitude[j], model );
        effectivity[j] = law.effectivity;
        direction.row( j ) = law.direction.transpose();
        if ( switched )
        {
            throttle[j] = dyn::throttle( dyn::switch_score( state, costates, longitude[j], model ), sw );
        }
        light[j] = dyn::light_at( state, longitude[j], model, dyn::At< double >{ t } );
        exclusion[j] = dyn::exclusion_at( state, costates, longitude[j], model, dyn::At< double >{ t } );
    }
    nb::dict out;
    out["true_longitude"] = longitude;
    out["throttle"] = throttle;
    out["light"] = light;
    out["exclusion"] = exclusion;
    out["effectivity"] = effectivity;
    out["direction"] = direction;
    out["threshold"] = switched ? nb::cast( sw.threshold ) : nb::none();
    out["radius"] = switched ? nb::cast( sw.radius ) : nb::none();
    return out;
}

// Spec 0028 (81): a solve's time limit, LUNOPT's max_seconds; none: no limit.
double time_limit( const std::optional< double >& max_seconds )
{
    if ( !max_seconds )
    {
        return std::numeric_limits< double >::infinity();
    }
    if ( !( *max_seconds > 0.0 ) )
    {
        throw nb::value_error( std::format( "max_seconds: positive, not {}", *max_seconds ).c_str() );
    }
    return *max_seconds;
}

// The transfer by collocation (spec 0028 increment 4), its report, its sensitivity and its diagnosis where asked.
// Spec 0029 increments 2 and 3: the device's batches for a solve ('cpu': none, the threads; 'gpu': a CUDA build's).
class Devices
{
public:
    // NOLINTNEXTLINE(readability-convert-member-functions-to-static): the batches are members in a CUDA build
    [[nodiscard]] dyn::AveragedPointBatch* points( const std::string& device )
    {
        if ( !gpu( device ) )
        {
            return nullptr;
        }
#ifdef LUNORBIT_PYTHON_CUDA
        points_.emplace( unwrap( lunorbit::gpu::DeviceAveragedPoints::create() ) );
        return &*points_;
#else
        return nullptr;
#endif
    }

    // NOLINTNEXTLINE(readability-convert-member-functions-to-static): the batches are members in a CUDA build
    [[nodiscard]] dyn::AttitudeBlockBatch* blocks( const std::string& device )
    {
        if ( !gpu( device ) )
        {
            return nullptr;
        }
#ifdef LUNORBIT_PYTHON_CUDA
        blocks_.emplace( unwrap( lunorbit::gpu::DeviceAttitudeBlocks::create() ) );
        return &*blocks_;
#else
        return nullptr;
#endif
    }

private:
    static bool gpu( const std::string& device )
    {
        if ( device == "cpu" )
        {
            return false;
        }
        if ( device != "gpu" )
        {
            fail( std::format( "device '{}': 'cpu' or 'gpu'", device ) );
        }
#ifndef LUNORBIT_PYTHON_CUDA
        fail( "device 'gpu': this build of lunorbit has no CUDA (LUNORBIT_ENABLE_CUDA; lunorbit.cuda is False)" );
#endif
        return true;
    }

#ifdef LUNORBIT_PYTHON_CUDA
    std::optional< lunorbit::gpu::DeviceAveragedPoints > points_{};
    std::optional< lunorbit::gpu::DeviceAttitudeBlocks > blocks_{};
#endif
};

// Spec 0030 increment 5: the model's node Jacobians on the device for the full shooting's pass 2, in the transfer's
// axes q (none without `use`; 'gpu' refused by a build without CUDA).
class ModelJacobians
{
public:
    ModelJacobians( [[maybe_unused]] const dyn::Model& model, [[maybe_unused]] const lunorbit::Mat3d& q, bool use )
    {
        if ( !use )
        {
            return;
        }
#ifdef LUNORBIT_PYTHON_CUDA
        executor_.emplace(
            unwrap( lunorbit::gpu::DeviceExecutor::create( unwrap( lunorbit::gpu::DeviceModel::upload( model ) ) ) ) );
        turned_.emplace( *executor_, q, std::vector< double >( model.parameters().begin(), model.parameters().end() ) );
#else
        fail( "device 'gpu': this build of lunorbit has no CUDA (LUNORBIT_ENABLE_CUDA; lunorbit.cuda is False)" );
#endif
    }

    // NOLINTNEXTLINE(readability-convert-member-functions-to-static): the batch is a member in a CUDA build
    [[nodiscard]] dyn::StateJacobianBatch* batch()
    {
#ifdef LUNORBIT_PYTHON_CUDA
        return turned_ ? &*turned_ : nullptr;
#else
        return nullptr;
#endif
    }

private:
#ifdef LUNORBIT_PYTHON_CUDA
    std::optional< lunorbit::gpu::DeviceExecutor > executor_{};
    std::optional< dyn::TurnedStateJacobians > turned_{};
#endif
};

// Spec 0030: the full shooting in the axes q, the partials' pass 2 where `device` says (increment 5: 'cpu', each
// segment's two passes on a thread; 'cpu-batch' and 'gpu', the model's node Jacobians in one batch a call).
FullShootingTransfer full_shooting_on(
    const dyn::Model& model, const lunorbit::Mat3d& q, pr::FullShootingSetup& s, const pr::SqpOptions& options,
    const std::string& device, unsigned threads )
{
    if ( device != "cpu" && device != "cpu-batch" && device != "gpu" )
    {
        fail( std::format( "device '{}': 'cpu', 'cpu-batch' or 'gpu'", device ) );
    }
    ModelJacobians gpu{ model, q, device == "gpu" };
    return convert( in_axes(
        model, q,
        [&]( const auto& f )
        {
            std::optional< dyn::HostStateJacobians< std::remove_cvref_t< decltype( f ) > > > host;
            if ( device == "cpu-batch" )
            {
                host.emplace( f, threads > 0 ? threads : std::max( 1U, std::thread::hardware_concurrency() ) );
                s.batch = &*host;
            }
            else if ( device == "gpu" )
            {
                s.batch = gpu.batch();
            }
            return unwrap( pr::full_shooting( f, s, options ) );
        } ) );
}

// Spec 0031: the samples flown where `device` says: 'cpu', each its flown_transfer on the host's threads (increment 2);
// 'cpu-batch' and 'gpu', the samples as one batch, each dynamics::fly_sample on the host's threads or the device
// (increment 3).
FlownSamples fly_samples_on(
    const dyn::Model& model, const Tdb& t0, const std::vector< pr::FlightSample >& samples,
    const pr::TransferSetup& setup, const std::vector< dyn::Costates< double > >& law, double duration,
    const lunorbit::Mat3d& q, const dyn::EquinoctialMeanOptions& options, const std::vector< double >& phi,
    unsigned threads, const std::string& device )
{
    if ( device == "cpu" )
    {
        return convert( in_axes(
            model, q, [&]( const auto& f )
            { return pr::fly_samples( f, setup, law, duration, t0, samples, options, phi, threads ); } ) );
    }
    if ( device != "cpu-batch" && device != "gpu" )
    {
        fail( std::format( "device '{}': 'cpu', 'cpu-batch' or 'gpu'", device ) );
    }
    const auto batch = unwrap( pr::sample_batch( model, setup, law, duration, t0, samples, phi, threads ) );
    std::vector< dyn::SampleOutcome > ends( samples.size() );
    const auto settings = dyn::dop853_settings( options.integration );
    std::expected< void, lunorbit::Error > flown{};
    if ( device == "cpu-batch" )
    {
        dyn::HostSampleFlights host{ model, threads };
        flown = host.fly( batch.batch, q, settings, ends );
    }
    else
    {
#ifdef LUNORBIT_PYTHON_CUDA
        auto flights =
            unwrap( lunorbit::gpu::DeviceSamples::create( unwrap( lunorbit::gpu::DeviceModel::upload( model ) ) ) );
        flown = flights.fly( batch.batch, q, settings, ends );
#else
        fail( "device 'gpu': this build of lunorbit has no CUDA (LUNORBIT_ENABLE_CUDA; lunorbit.cuda is False)" );
#endif
    }
    if ( !flown )
    {
        raise( flown.error() );
    }
    return convert( batch, ends );
}

CollocatedTransfer collocate(
    const pr::TransferSetup& setup, std::size_t intervals, unsigned threads, int max_iterations, double optimality,
    const std::optional< Eigen::MatrixXd >& guess_nodes, double guess_duration,
    const std::optional< Eigen::VectorXd >& guess_fractions, std::optional< bool > warm, bool sensitivity,
    const std::optional< nb::callable >& progress, bool diagnosis, const std::optional< double >& max_seconds,
    const std::string& device, std::size_t place_rounds )
{
    const auto since = std::chrono::steady_clock::now();
    const pr::SqpOptions options{ .max_iterations = max_iterations,
                                  .optimality = optimality,
                                  .warm = warm.value_or( guess_nodes.has_value() ),
                                  .max_seconds = time_limit( max_seconds ),
                                  .progress = reporter( progress ),
                                  .threads = static_cast< int >( threads ) };
    pr::CollocationSetup s{ .transfer = setup,
                            .intervals = intervals,
                            .threads = threads,
                            .guess_nodes = guess_of( guess_nodes ),
                            .guess_duration = guess_duration,
                            .guess_fractions = fractions_of( guess_fractions ) };
    Devices devices;
    s.batch = devices.points( device );
    const auto start = unwrap( pr::collocation_start( s ) );
    auto refined = unwrap(
        pr::refine_places(
            start.data, unwrap( pr::minimise_sparse( pr::collocation_problem( start.data ), start.z, options ) ),
            options, place_rounds, since ) );
    auto r = pr::collocation_result( *refined.data, std::move( refined.sqp ) );
    r.place_rounds = refined.rounds;
    CollocatedTransfer out = convert( r );
    if ( sensitivity && r.sqp.converged )
    {
        out.sensitivity = convert( unwrap( pr::collocation_sensitivity( s, r ) ) );
    }
    if ( diagnosis )
    {
        out.diagnosis = unwrap( pr::diagnose( pr::collocation_problem( refined.data ), r.sqp ) );
    }
    return out;
}

// A transfer of phases (spec 0028 (46) to (48)), its report and its diagnosis where asked.
PhasedTransfer collocate_phases(
    const pr::PhasedSetup& setup, unsigned threads, int max_iterations, double optimality, bool warm,
    const std::optional< nb::callable >& progress, bool diagnosis, const std::optional< double >& max_seconds )
{
    namespace impl = pr::detail::phases_impl;
    pr::PhasedSetup s = setup;
    s.threads = threads;
    const pr::SqpOptions options{ .max_iterations = max_iterations,
                                  .optimality = optimality,
                                  .warm = warm,
                                  .max_seconds = time_limit( max_seconds ),
                                  .progress = reporter( progress ),
                                  .threads = static_cast< int >( threads ) };
    const auto data = unwrap( impl::phased_of( s ) );
    const pr::SparseProblem problem = pr::phased_problem( data );
    const auto z = unwrap( impl::start( *data ) );
    const auto r = impl::result( *data, unwrap( pr::minimise_sparse( problem, z, options ) ) );
    PhasedTransfer out = convert( r );
    if ( diagnosis )
    {
        out.diagnosis = unwrap( pr::diagnose( problem, r.sqp ) );
    }
    return out;
}

// Spec 0028 (46) to (49): a transfer of phases, the node's miss and the overshoot.
void bind_phases( nb::module_& m )
{
    auto phase_class =
        nb::class_< pr::PhaseSetup >(
            m, "PhaseSetup",
            "One phase of a transfer of phases (spec 0028 (46)): its averaged model (its thrust, fraction and "
            "pointing), "
            "its law's nodes K (0: a coast, no thrust and no law), its mesh (a multiple of K - 1), its fraction's form "
            "('given': the model's; 'one' or 'nodes' free between fraction_min and fraction_max, where the total is "
            "given; fraction_joined: the same as the phase before's, or per node continuous with it, spec 0028 "
            "revision "
            "21), its duration's bounds [s], and its first guess: guess_nodes (K x 5 costates), guess_duration [s] and "
            "guess_fractions." )
            .def(
                "__init__",
                []( pr::PhaseSetup* self, const dyn::AveragedModel& model, std::size_t nodes, std::size_t intervals,
                    const std::string& fraction, double fraction_min, double fraction_max, double duration_min,
                    double duration_max, const std::optional< Eigen::MatrixXd >& guess_nodes, double guess_duration,
                    const std::optional< Eigen::VectorXd >& guess_fractions, bool fraction_joined )
                {
                    new ( self ) pr::PhaseSetup{ .model = model,
                                                 .nodes = nodes,
                                                 .intervals = intervals,
                                                 .fraction = fraction_form( fraction ),
                                                 .fraction_min = fraction_min,
                                                 .fraction_max = fraction_max,
                                                 .fraction_joined = fraction_joined,
                                                 .duration_min = duration_min,
                                                 .duration_max = duration_max,
                                                 .guess_nodes = guess_of( guess_nodes ),
                                                 .guess_duration = guess_duration,
                                                 .guess_fractions = fractions_of( guess_fractions ) };
                },
                "model"_a, "nodes"_a = 6, "intervals"_a = 10, "fraction"_a = "given", "fraction_min"_a = 0.05,
                "fraction_max"_a = 0.95, "duration_min"_a = 3600.0,
                "duration_max"_a = std::numeric_limits< double >::infinity(), "guess_nodes"_a = nb::none(),
                "guess_duration"_a = 0.0, "guess_fractions"_a = nb::none(), "fraction_joined"_a = false )
            .def_rw( "model", &pr::PhaseSetup::model )
            .def_rw( "nodes", &pr::PhaseSetup::nodes )
            .def_rw( "intervals", &pr::PhaseSetup::intervals )
            .def_prop_rw(
                "fraction", []( const pr::PhaseSetup& s ) { return fraction_name( s.fraction ); },
                []( pr::PhaseSetup& s, const std::string& name ) { s.fraction = fraction_form( name ); } )
            .def_rw( "fraction_min", &pr::PhaseSetup::fraction_min )
            .def_rw( "fraction_max", &pr::PhaseSetup::fraction_max )
            .def_rw( "fraction_joined", &pr::PhaseSetup::fraction_joined )
            .def_rw( "duration_min", &pr::PhaseSetup::duration_min )
            .def_rw( "duration_max", &pr::PhaseSetup::duration_max )
            .def_prop_rw(
                "guess_nodes",
                []( const pr::PhaseSetup& s )
                {
                    Eigen::MatrixXd out( static_cast< Eigen::Index >( s.guess_nodes.size() ), 5 );
                    for ( std::size_t j = 0; j < s.guess_nodes.size(); ++j )
                    {
                        out.row( static_cast< Eigen::Index >( j ) ) = s.guess_nodes[j].transpose();
                    }
                    return out;
                },
                []( pr::PhaseSetup& s, const Eigen::MatrixXd& nodes ) { s.guess_nodes = guess_of( nodes ); } )
            .def_rw( "guess_duration", &pr::PhaseSetup::guess_duration )
            .def_prop_rw(
                "guess_fractions",
                []( const pr::PhaseSetup& s )
                {
                    return Eigen::VectorXd{ Eigen::Map< const Eigen::VectorXd >(
                        s.guess_fractions.data(), static_cast< Eigen::Index >( s.guess_fractions.size() ) ) };
                },
                []( pr::PhaseSetup& s, const Eigen::VectorXd& v ) { s.guess_fractions = fractions_of( v ); } );
    bind_table_methods( phase_class );

    auto phased_class =
        nb::class_< pr::PhasedSetup >(
            m, "PhasedSetup",
            "A transfer of phases (spec 0028 (46) to (48)): the start's averaged state x0 = ( p [km], f, g, h, k, mass "
            "[kg] ), the target (after the total duration where it drifts), the phases in order (each starts where the "
            "one before ends), and the total duration: 0 for the least total time (every fraction the model's), given "
            "[s] for the most final mass; the integration's tolerances (the first guess's propagation)." )
            .def(
                "__init__",
                []( pr::PhasedSetup* self, const Vector6& x0, const pr::TransferTarget& target,
                    const std::vector< pr::PhaseSetup >& phases, double duration, double rtol, double atol )
                {
                    if ( !( x0[0] > 0.0 ) || !( x0[5] > 0.0 ) || duration < 0.0 || phases.empty() )
                    {
                        fail(
                            "a transfer of at least one phase from a positive p and mass, its total 0 (free) or "
                            "positive" );
                    }
                    new ( self ) pr::PhasedSetup{ .x0 = x0,
                                                  .target = target,
                                                  .phases = phases,
                                                  .duration = duration,
                                                  .integration = dyn::Options{ .rtol = rtol, .atol = atol } };
                },
                "x0"_a, "target"_a, "phases"_a, "duration"_a = 0.0, "rtol"_a = 1e-10, "atol"_a = 1e-10 )
            .def_prop_rw(
                "x0", []( const pr::PhasedSetup& s ) { return Vector6{ s.x0 }; },
                []( pr::PhasedSetup& s, const Vector6& x ) { s.x0 = x; } )
            .def_rw( "target", &pr::PhasedSetup::target )
            // Copies (nanobind's def_rw hands out a list of references into the vector, freed when it is assigned
            // again).
            .def_prop_rw(
                "phases", []( const pr::PhasedSetup& s ) { return s.phases; },
                []( pr::PhasedSetup& s, std::vector< pr::PhaseSetup > phases ) { s.phases = std::move( phases ); } )
            .def_rw( "duration", &pr::PhasedSetup::duration );
    bind_table_methods( phased_class );

    nb::class_< PhasedTransfer >(
        m, "PhasedTransfer",
        "What a transfer of phases found (spec 0028 (46) to (48)): the solver's converged, met, stop (why it stopped, "
        "as CollocatedTransfer's), iterations, evaluations and stationarity; the total duration [s], the Δv [km/s] and "
        "the propellant [kg]; the end state; each phase as a CollocatedTransfer (its law's nodes, none for a coast; "
        "its times from the transfer's start)." )
        .def_ro( "converged", &PhasedTransfer::converged )
        .def_ro( "met", &PhasedTransfer::met )
        .def_ro( "stop", &PhasedTransfer::stop )
        .def_ro( "iterations", &PhasedTransfer::iterations )
        .def_ro( "evaluations", &PhasedTransfer::evaluations )
        .def_ro( "stationarity", &PhasedTransfer::stationarity )
        .def_ro( "duration", &PhasedTransfer::duration )
        .def_ro( "delta_v", &PhasedTransfer::delta_v )
        .def_ro( "propellant", &PhasedTransfer::propellant )
        .def_ro( "end", &PhasedTransfer::end )
        .def_ro( "phases", &PhasedTransfer::phases )
        .def_ro( "history", &PhasedTransfer::history )
        .def_ro( "diagnosis", &PhasedTransfer::diagnosis )
        .def(
            "__repr__",
            []( const PhasedTransfer& t )
            {
                return std::format(
                    "PhasedTransfer(converged={}, stop='{}', phases={}, duration={:.6g} s, "
                    "propellant={:.6g} kg, iterations={})",
                    t.converged ? "True" : "False", t.stop, t.phases.size(), t.duration, t.propellant, t.iterations );
            } );

    m.def(
        "collocated_phases", &collocate_phases, "setup"_a, nb::kw_only(), "threads"_a = 0U, "max_iterations"_a = 200,
        "optimality"_a = 1e-6, "warm"_a = false, "progress"_a = nb::none(), "diagnosis"_a = false,
        "max_seconds"_a = nb::none(), nb::call_guard< nb::gil_scoped_release >(),
        "A transfer of phases by collocation on the sparse SQP (spec 0028 (46) to (48)) from each phase's first "
        "guess: the least total time, or the most final mass for the given total. `warm`: the first guess is a "
        "neighbouring solution (spec 0028 (45)). `progress`, `diagnosis` and `max_seconds` as collocated_transfer's. "
        "Not converged is not an error: check converged and met." );

    nb::class_< pr::Overshoot >(
        m, "Overshoot",
        "An overshoot to a drifting plane (spec 0028 (49)): setup (the PhasedSetup with its first guess), top (the "
        "arithmetic's semi-major axis at the top [km]), hold (its coast there [s]; 0 at the least time) and miss (the "
        "node the direct transfer would arrive at, less the target's [rad], by the same arithmetic)." )
        .def_ro( "setup", &pr::Overshoot::setup )
        .def_ro( "top", &pr::Overshoot::top )
        .def_ro( "hold", &pr::Overshoot::hold )
        .def_ro( "miss", &pr::Overshoot::miss );

    m.def(
        "node_miss", []( const pr::TransferSetup& setup ) { return unwrap( pr::node_miss( setup ) ); }, "setup"_a,
        "The node at which setup's direct transfer arrives, less its target's there [rad, within ( -pi, pi ]], by the "
        "arithmetic of the node's drift along Edelbaum's leg (spec 0028 (49)): negative for a prograde orbit that "
        "passes the plane (its node regresses past the target's). The target's node must be given." );

    m.def(
        "overshoot", []( const pr::TransferSetup& setup, std::size_t nodes, double interval, double duration )
        { return unwrap( pr::overshoot( setup, nodes, interval, duration ) ); }, "setup"_a, nb::kw_only(),
        "nodes"_a = 6, "interval"_a = 86400.0, "duration"_a = 0.0, nb::call_guard< nb::gil_scoped_release >(),
        "A missed plane recovered from above (spec 0028 (49)): from setup's start under its model to its target's "
        "drifting plane (its node given, node_rate not zero), up to a circle above the target where the node drifts "
        "back against the target's, then down onto it. duration 0: the least time, one law up and down; given [s]: "
        "the least propellant within it, a coast at the top. The top from the node's drift along Edelbaum's legs; "
        "each leg's law of `nodes` nodes, the meshes at about `interval` [s] an interval. Raises where the direct "
        "transfer does not pass the plane or the total is too short. Solve its setup with collocated_phases." );
}

// Spec 0028 (67) to (72): the averaged model's forces: the Sun and the Moon, drag.
void bind_forces( nb::module_& m )
{
    auto bodies_class =
        nb::class_< dyn::AveragedBodies >(
            m, "AveragedBodies",
            "The Sun and the Moon in the averaged dynamics (spec 0028 (70) to (72)), by the low-precision series: the "
            "rates' time origin (an epoch, TDB), whether each pulls (their mu of DE432s, or another; neither: the "
            "epoch and the frame alone, the Sun's place for a model's eclipses, (74)), and the frame: the rotation "
            "from EME2000 to the transfer's (None: the identity, ICRF's axes). center='moon' (spec 0041 (5), (6)): "
            "the dynamics about the Moon, the Sun and the Earth pulling (moon=True refused about the Moon, earth=True "
            "about the Earth); `moon` and `earth` None: each pulls where it can." )
            .def(
                "__init__",
                []( dyn::AveragedBodies* self, const Tdb& epoch, bool sun, std::optional< bool > moon,
                    const std::optional< lunorbit::Mat3d >& frame, double sun_gm, double moon_gm,
                    const std::string& center, std::optional< bool > earth, double earth_gm )
                {
                    if ( center != "earth" && center != "moon" )
                    {
                        fail( std::format( "center '{}': 'earth' or 'moon'", center ) );
                    }
                    const bool lunar = center == "moon";
                    if ( lunar && moon.value_or( false ) )
                    {
                        fail( "moon: no Moon's pull about the Moon (center='moon'); the Earth's is `earth`" );
                    }
                    if ( !lunar && earth.value_or( false ) )
                    {
                        fail( "earth: no Earth's pull about the Earth; about the Moon, center='moon'" );
                    }
                    new ( self )
                        dyn::AveragedBodies{ .sun = sun ? sun_gm : 0.0,
                                             .moon = !lunar && moon.value_or( true ) ? moon_gm : 0.0,
                                             .epoch = ( epoch - dyn::j2000() ).to_seconds(),
                                             .frame = frame.value_or( lunorbit::Mat3d::Identity() ),
                                             .center = lunar ? dyn::AveragedCenter::Moon : dyn::AveragedCenter::Earth,
                                             .earth = lunar && earth.value_or( true ) ? earth_gm : 0.0 };
                },
                "epoch"_a, nb::kw_only(), "sun"_a = true, "moon"_a = nb::none(), "frame"_a = nb::none(),
                "sun_gm"_a = 132712440041.93938, "moon_gm"_a = 4902.800066, "center"_a = "earth",
                "earth"_a = nb::none(), "earth_gm"_a = 398600.435436 )
            .def_prop_ro(
                "epoch", []( const dyn::AveragedBodies& b )
                { return dyn::j2000() + lunorbit::time_frames::Duration::nearest( b.epoch ).value(); } )
            .def_ro( "sun_gm", &dyn::AveragedBodies::sun )
            .def_ro( "moon_gm", &dyn::AveragedBodies::moon )
            .def_ro( "frame", &dyn::AveragedBodies::frame )
            .def_prop_ro(
                "center", []( const dyn::AveragedBodies& b )
                { return b.center == dyn::AveragedCenter::Moon ? "moon" : "earth"; } )
            .def_ro( "earth_gm", &dyn::AveragedBodies::earth );
    bind_table_methods( bodies_class );

    m.def(
        "low_precision_bodies",
        []( const Tdb& epoch )
        {
            const double centuries = ( epoch - dyn::j2000() ).to_seconds() / ( 86400.0 * 36525.0 );
            return std::pair{ lunorbit::Vec3d{ dyn::low_precision_sun( centuries ) },
                              lunorbit::Vec3d{ dyn::low_precision_moon( centuries ) } };
        },
        "epoch"_a,
        "The Sun's and the Moon's geocentric positions [km] in EME2000 at the epoch by the averaged dynamics' "
        "low-precision series (spec 0028 (70)): ( sun, moon )." );

    auto drag_class =
        nb::class_< dyn::AveragedDrag >(
            m, "AveragedDrag",
            "Drag in the averaged dynamics (spec 0028 (69)): c_D A [km^2], an exponential atmosphere's density "
            "[kg/km^3] at its reference height [km] and its scale height [km], the atmosphere's rotation about the "
            "frame's z [rad/s] and the body's flattening (the height above its ellipsoid to first order)." )
            .def(
                "__init__",
                []( dyn::AveragedDrag* self, double cd_area, double reference_height, double reference_density,
                    double scale_height, double rotation, double flattening )
                {
                    new ( self ) dyn::AveragedDrag{ .cd_area = cd_area,
                                                    .reference_height = reference_height,
                                                    .reference_density = reference_density,
                                                    .scale_height = scale_height,
                                                    .rotation = rotation,
                                                    .flattening = flattening };
                },
                "cd_area"_a, "reference_height"_a, "reference_density"_a, "scale_height"_a, "rotation"_a = 0.0,
                "flattening"_a = 0.0 )
            .def_ro( "cd_area", &dyn::AveragedDrag::cd_area )
            .def_ro( "reference_height", &dyn::AveragedDrag::reference_height )
            .def_ro( "reference_density", &dyn::AveragedDrag::reference_density )
            .def_ro( "scale_height", &dyn::AveragedDrag::scale_height )
            .def_ro( "rotation", &dyn::AveragedDrag::rotation )
            .def_ro( "flattening", &dyn::AveragedDrag::flattening )
            .def(
                "__repr__",
                []( const dyn::AveragedDrag& d )
                {
                    return std::format(
                        "AveragedDrag(cd_area={} km^2, {} kg/km^3 at {} km, H {} km)", d.cd_area, d.reference_density,
                        d.reference_height, d.scale_height );
                } );
    bind_table_methods( drag_class );

    auto model_class =
        nb::class_< dyn::AveragedModel >(
            m, "AveragedModel",
            "The averaged dynamics' constants (spec 0028 increment 1): the central body's gravitational parameter mu "
            "[km^3/s^2], J2 (unnormalised, 0: none) and its reference radius [km], the engine's thrust [kN] and "
            "exhaust "
            "velocity g0 Isp [km/s], the number of points over a revolution; the thrust's fraction of each "
            "revolution's "
            "time (1: on throughout; below one coasts, spec 0028 (30) to (34)), the switch's width over its score's "
            "spread, "
            "and where the coasts go: 'nodes' (thrust arcs centred on the nodes, the coasts at the antinodes) or "
            "'effectivity' (where the thrust is least effective); J3 (unnormalised, the same radius; 0: none) and drag "
            "(an AveragedDrag; None: none), averaged numerically (spec 0028 (67) to (69)); the Sun and the Moon (an "
            "AveragedBodies; None: none), the rates then in time (spec 0028 (70) to (72)); eclipses: the engine off in "
            "the "
            "body's shadow, its edge smoothed over shadow_width points (the bodies' epoch needed for the Sun's place, "
            "spec "
            "0028 (74), (75)); sun_exclusion: the engine off within that angle [rad] of the Sun's line, towards the "
            "Sun or "
            "away from it, its edge smoothed over exclusion_width points of a tangential law's fastest turn (0: none; "
            "the "
            "bodies' epoch needed; spec 0028 (85), (86))." )
            .def(
                "__init__",
                []( dyn::AveragedModel* self, double mu, double thrust, double exhaust, double j2, double radius,
                    int samples, double fraction, double switch_width, const std::string& placement,
                    const std::vector< double >& pointing, double j3, const std::optional< dyn::AveragedDrag >& drag,
                    const std::optional< dyn::AveragedBodies >& bodies, bool eclipses, double shadow_width,
                    double sun_exclusion, double exclusion_width )
                {
                    new ( self ) dyn::AveragedModel{ averaged_model(
                        mu, thrust, exhaust, j2, radius, samples, fraction, switch_width, placement, pointing, j3, drag,
                        bodies, eclipses, shadow_width, sun_exclusion, exclusion_width ) };
                },
                "mu"_a, "thrust"_a, "exhaust"_a, "j2"_a = 0.0, "radius"_a = 0.0, "samples"_a = 64, "fraction"_a = 1.0,
                "switch_width"_a = 0.05, "placement"_a = "nodes", "pointing"_a = std::vector< double >{ 0.0, 0.0, 0.0 },
                "j3"_a = 0.0, "drag"_a = nb::none(), "bodies"_a = nb::none(), "eclipses"_a = false,
                "shadow_width"_a = 1.0, "sun_exclusion"_a = 0.0, "exclusion_width"_a = 1.0 )
            .def_prop_ro(
                "pointing", []( const dyn::AveragedModel& model )
                { return lunorbit::Vec3d{ model.pointing_r, model.pointing_t, model.pointing_n }; } )
            .def_rw( "mu", &dyn::AveragedModel::mu )
            .def_rw( "j2", &dyn::AveragedModel::j2 )
            .def_rw( "radius", &dyn::AveragedModel::radius )
            .def_rw( "thrust", &dyn::AveragedModel::thrust )
            .def_rw( "exhaust", &dyn::AveragedModel::exhaust )
            .def_rw( "samples", &dyn::AveragedModel::samples )
            .def_ro( "fraction", &dyn::AveragedModel::fraction )
            .def_ro( "switch_width", &dyn::AveragedModel::switch_width )
            .def_prop_ro(
                "placement", []( const dyn::AveragedModel& model )
                { return model.placement == dyn::Placement::Nodes ? "nodes" : "effectivity"; } )
            .def_ro( "j3", &dyn::AveragedModel::j3 )
            .def_ro( "eclipses", &dyn::AveragedModel::eclipses )
            .def_ro( "shadow_width", &dyn::AveragedModel::shadow_width )
            .def_ro( "sun_exclusion", &dyn::AveragedModel::sun_exclusion )
            .def_ro( "exclusion_width", &dyn::AveragedModel::exclusion_width )
            .def_prop_ro(
                "drag",
                []( const dyn::AveragedModel& model ) -> std::optional< dyn::AveragedDrag >
                {
                    if ( model.drag.cd_area > 0.0 )
                    {
                        return model.drag;
                    }
                    return std::nullopt;
                } )
            .def_prop_ro(
                "bodies",
                []( const dyn::AveragedModel& model ) -> std::optional< dyn::AveragedBodies >
                {
                    if ( dyn::detail::averaged_impl::timed( model ) )
                    {
                        return model.bodies;
                    }
                    return std::nullopt;
                } );
    bind_table_methods( model_class );
}

// Spec 0028 (82): a path constraint.
void bind_path_constraints( nb::module_& m )
{
    auto path_class =
        nb::class_< pr::PathConstraint >(
            m, "PathConstraint",
            "A path constraint (spec 0028 (82)): a function of the averaged state held within [ min, max ] at every "
            "point "
            "of the collocation's mesh (None: that side open): 'perigee_radius', 'apogee_radius', 'semi_major_axis' "
            "[km], "
            "'eccentricity', 'inclination' [rad]. The radii use the eccentricity smoothed at the circle (within 1e-6 "
            "of "
            "it). Mean elements, as the averaged state's: the osculating perigee dips below by the short-period terms. "
            "'sun_angle' (spec 0028 (88) to (90)): the thrust's line at least `min` [rad] off the Sun's line over each "
            "point's whole revolution, wherever the engine thrusts (a smooth maximum over the average's samples, sharp "
            "to "
            "`margin` [rad], 2 deg by default); the model needs the Sun's place (AveragedBodies' epoch). `places` "
            "(spec "
            "0028 (91)): shares of the transfer's time in [ 0, 1 ] at which it holds instead (on the transcription's "
            "interpolants between the points; None: every point, and for 'sun_angle' six places inside each interval "
            "as "
            "well); collocated_transfer's place_rounds adds places where it is left between them (spec 0028 (92))." )
            .def(
                "__init__",
                []( pr::PathConstraint* self, const std::string& function, std::optional< double > min,
                    std::optional< double > max, std::optional< double > margin,
                    const std::optional< std::vector< double > >& places )
                {
                    const double open = std::numeric_limits< double >::quiet_NaN();
                    new ( self ) pr::PathConstraint{ .function = path_function( function ),
                                                     .min = min.value_or( open ),
                                                     .max = max.value_or( open ),
                                                     .places = places.value_or( std::vector< double >{} ) };
                    for ( const double share : self->places )
                    {
                        if ( std::isnan( share ) || share < 0.0 || share > 1.0 )
                        {
                            fail(
                                std::format(
                                    "PathConstraint: a place {} outside the transfer's time (shares from 0 to 1)",
                                    share ) );
                        }
                    }
                    if ( margin )
                    {
                        self->margin = *margin;
                    }
                    if ( const auto r = pr::path_range( *self, 1.0 ); !r )
                    {
                        fail( r.error().message );
                    }
                },
                "function"_a, "min"_a = nb::none(), "max"_a = nb::none(), "margin"_a = nb::none(),
                "places"_a = nb::none() )
            .def_ro( "margin", &pr::PathConstraint::margin )
            .def_prop_ro( "places", []( const pr::PathConstraint& c ) { return c.places; } )
            .def_prop_ro( "function", []( const pr::PathConstraint& c ) { return path_function_name( c.function ); } )
            .def_prop_ro(
                "min", []( const pr::PathConstraint& c )
                { return std::isnan( c.min ) ? std::optional< double >{} : std::optional< double >{ c.min }; } )
            .def_prop_ro(
                "max", []( const pr::PathConstraint& c )
                { return std::isnan( c.max ) ? std::optional< double >{} : std::optional< double >{ c.max }; } )
            .def(
                "__repr__",
                []( const pr::PathConstraint& c )
                {
                    return std::format(
                        "PathConstraint('{}', min={}, max={})", path_function_name( c.function ),
                        std::isnan( c.min ) ? std::string( "None" ) : std::format( "{}", c.min ),
                        std::isnan( c.max ) ? std::string( "None" ) : std::format( "{}", c.max ) );
                } );
    bind_table_methods( path_class );
}

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0029: a design point's revolution in attitude, with numpy arrays (2 M points; vectors by rows); revision 6: its
// solve's record (the evaluations, the last stationarity, the answer's infeasibility, the wall-clock seconds, the SQP's
// iterations).
struct AttitudeRevolution
{
    bool converged{ false };
    bool met{ false };
    std::string stop{};
    int iterations{ 0 };
    int evaluations{ 0 };
    double stationarity{ 0.0 };
    double infeasibility{ 0.0 };
    double seconds{ 0.0 };
    double power{ 0.0 };
    double first_power{ 0.0 };
    double ideal_rate{ 0.0 };
    double ideal_acceleration{ 0.0 };
    double pointing{ 0.0 };
    double coast_pointing{ 0.0 }; // revision 7: +Z's largest angle from the law on the coasts
    double mesh_pointing{ 0.0 };  // revision 10: `pointing` at the mesh points alone
    // Revision 15, (38): what the pointing asks of the body at the most and what the body reaches across +Z [rad/s],
    // where [s from F = 0] and for how long [s], whether across a coast; answered infeasible at once for it.
    double demand_rate{ 0.0 };
    double demand_available{ 0.0 };
    double demand_time{ 0.0 };
    double demand_duration{ 0.0 };
    bool demand_coast{ false };
    bool refused{ false };
    Eigen::VectorXd longitudes{};
    Eigen::VectorXd times{};
    Eigen::VectorXd true_longitudes{};
    Eigen::MatrixXd q{};
    Eigen::MatrixXd rates{};
    Eigen::MatrixXd accelerations{};
    Eigen::VectorXd weights{};
    Eigen::MatrixXd positions{};
    Eigen::MatrixXd thrust{};
    Eigen::MatrixXd body_y{};
    Eigen::MatrixXd body_z{};
    Eigen::VectorXd yaw{};
    Eigen::VectorXd ideal_yaw{};
    Eigen::VectorXd node_power{};
    Eigen::Vector3d sun{ Eigen::Vector3d::Zero() };
    std::vector< pr::SqpIteration > history{};
};

// Spec 0029 increment 3: the transfer and each design point's attitude together.
struct AttitudeTransfer
{
    bool converged{ false };
    bool met{ false };
    std::string stop{};
    int iterations{ 0 };
    int evaluations{ 0 };
    double stationarity{ 0.0 };
    CollocatedTransfer transfer{};
    double alone_duration{ 0.0 };
    std::vector< AttitudeRevolution > attitudes{};
    double power{ 0.0 };
    double pointing{ 0.0 };
    double coast_pointing{ 0.0 };
    double mesh_pointing{ 0.0 };
    double rate{ 0.0 };
    double acceleration{ 0.0 };
    std::vector< pr::SqpIteration > history{};
    std::vector< double > shares{}; // spec 0029 revision 13: each revolution's share of the transfer's time
};
// NOLINTEND(readability-redundant-member-init)

template< class V >
Eigen::MatrixXd rows_of( const std::vector< V >& v, Eigen::Index width )
{
    Eigen::MatrixXd out( static_cast< Eigen::Index >( v.size() ), width );
    for ( std::size_t k = 0; k < v.size(); ++k )
    {
        out.row( static_cast< Eigen::Index >( k ) ) = v[k].transpose();
    }
    return out;
}

Eigen::VectorXd vector_of( const std::vector< double >& v )
{
    return Eigen::Map< const Eigen::VectorXd >( v.data(), static_cast< Eigen::Index >( v.size() ) );
}

// A point's result; `seconds`: its solve's wall-clock time (0 for option 2's points, solved together: their sqp is the
// joint solve's verdict and counts, without its history).
AttitudeRevolution convert( const pr::AttitudeResult& r, double seconds = 0.0 )
{
    return AttitudeRevolution{ .converged = r.sqp.converged,
                               .met = r.sqp.met,
                               .stop = std::string( pr::stop_name( r.sqp.stop ) ),
                               .iterations = r.sqp.iterations,
                               .evaluations = r.sqp.evaluations,
                               .stationarity = r.sqp.stationarity,
                               .infeasibility = r.infeasibility,
                               .seconds = seconds,
                               .power = r.power,
                               .first_power = r.guess_power,
                               .ideal_rate = r.guess_rate,
                               .ideal_acceleration = r.guess_acceleration,
                               .pointing = r.pointing,
                               .coast_pointing = r.coast_pointing,
                               .mesh_pointing = r.mesh_pointing,
                               .demand_rate = r.demand.rate,
                               .demand_available = r.demand.available,
                               .demand_time = r.demand.time,
                               .demand_duration = r.demand.duration,
                               .demand_coast = r.demand.coast,
                               .refused = r.refused,
                               .longitudes = vector_of( r.longitudes ),
                               .times = vector_of( r.times ),
                               .true_longitudes = vector_of( r.true_longitudes ),
                               .q = rows_of( r.q, 4 ),
                               .rates = rows_of( r.rates, 3 ),
                               .accelerations = rows_of( r.accelerations, 3 ),
                               .weights = vector_of( r.weights ),
                               .positions = rows_of( r.positions, 3 ),
                               .thrust = rows_of( r.thrust, 3 ),
                               .body_y = rows_of( r.body_y, 3 ),
                               .body_z = rows_of( r.body_z, 3 ),
                               .yaw = vector_of( r.yaw ),
                               .ideal_yaw = vector_of( r.ideal_yaw ),
                               .node_power = vector_of( r.node_power ),
                               .sun = r.sun,
                               .history = r.sqp.history };
}

double seconds_since( std::chrono::steady_clock::time_point start )
{
    return std::chrono::duration< double >( std::chrono::steady_clock::now() - start ).count();
}

pr::SqpOptions attitude_options_of(
    pr::SqpOptions options, int max_iterations, const std::optional< double >& max_seconds,
    const std::optional< nb::callable >& progress )
{
    options.max_iterations = max_iterations;
    options.max_seconds = time_limit( max_seconds );
    options.progress = reporter( progress );
    return options;
}

AttitudeRevolution over_revolution(
    const dyn::AveragedModel& model, const Vector6& state, const Vector5& costates, double time,
    const std::optional< Eigen::Vector3d >& sun, std::size_t intervals, const pr::AttitudeLimits& limits,
    double slewing, const std::optional< double >& fraction, int max_iterations,
    const std::optional< double >& max_seconds, bool sun_at_epoch, double margin, double jerk,
    const std::optional< double >& cone, double smoothing, double refusal )
{
    const pr::AttitudeSetup s{ .model = model,
                               .x = state,
                               .lambda = costates,
                               .fraction = fraction.value_or( std::numeric_limits< double >::quiet_NaN() ),
                               .time = time,
                               .sun = sun,
                               .intervals = intervals,
                               .limits = limits,
                               .slewing = slewing,
                               .jerk = jerk,
                               .cone = cone.value_or( std::numeric_limits< double >::quiet_NaN() ),
                               .smoothing = smoothing,
                               .sun_at_epoch = sun_at_epoch,
                               .margin = margin,
                               .refusal = refusal };
    const auto start = std::chrono::steady_clock::now();
    const auto r = unwrap(
        pr::attitude_over_revolution(
            s, attitude_options_of( pr::attitude_options(), max_iterations, max_seconds, std::nullopt ) ) );
    return convert( r, seconds_since( start ) );
}

// Spec 0029 increment 1 at a point of a collocated transfer: its state, its costates linear between the law's nodes
// (spec 0028 (20)), its time, the Sun given or the model's; the solver's options (revision 7: the limits of each
// point's solve; its fraction where the transfer's is free: the one, or linear between the nodes' as the costates;
// the pointing's margin (20)).
// A revolution's costates and fraction at a share of the transfer's time: linear between the law's nodes (the model's
// fraction where none is free: NaN).
std::pair< Vector5, double > law_at( const CollocatedTransfer& transfer, double share )
{
    const auto k = static_cast< std::size_t >( transfer.nodes.rows() );
    const double span = share * static_cast< double >( k - 1 );
    const std::size_t j = std::min( static_cast< std::size_t >( std::max( span, 0.0 ) ), k - 2 );
    const double theta = span - static_cast< double >( j );
    const Vector5 lambda = ( 1.0 - theta ) * transfer.nodes.row( static_cast< Eigen::Index >( j ) ).transpose() +
                           theta * transfer.nodes.row( static_cast< Eigen::Index >( j + 1 ) ).transpose();
    double fraction = std::numeric_limits< double >::quiet_NaN(); // the model's
    if ( transfer.fractions.size() == 1 )
    {
        fraction = transfer.fractions[0];
    }
    else if ( transfer.fractions.size() == transfer.nodes.rows() )
    {
        fraction = ( 1.0 - theta ) * transfer.fractions[static_cast< Eigen::Index >( j )] +
                   theta * transfer.fractions[static_cast< Eigen::Index >( j + 1 )];
    }
    return { lambda, fraction };
}

// Spec 0029 revision 13: where a revolution is, at a point of the transfer or at a time of its own: its state,
// costates, fraction and time. At a time, the state is the law flown from the transfer's point at or before it (spec
// 0028 (43), law_states).
std::expected< pr::AttitudeSetup, lunorbit::Error > revolution_at(
    const pr::TransferSetup& setup, const CollocatedTransfer& transfer, std::optional< std::size_t > point,
    double time )
{
    const auto n = static_cast< std::size_t >( transfer.states.rows() );
    const double duration = transfer.times[static_cast< Eigen::Index >( n - 1 )];
    if ( point && *point >= n )
    {
        return std::unexpected{ lunorbit::Error{ .component = "problem.python",
                                                 .message = std::format( "point {} of {}", *point, n ) } };
    }
    if ( !point && ( std::isnan( time ) || time < 0.0 || time > duration ) )
    {
        return std::unexpected{ lunorbit::Error{
            .component = "problem.python",
            .message = std::format( "the time {} s outside the transfer's {} s", time, duration ) } };
    }
    // The point at or before the time; at a point's time that point's revolution, to the bit.
    Eigen::Index before = 0;
    while ( !point && before + 1 < transfer.times.size() && transfer.times[before + 1] <= time )
    {
        ++before;
    }
    if ( !point && transfer.times[before] == time )
    {
        point = static_cast< std::size_t >( before );
    }
    if ( point )
    {
        time = transfer.times[static_cast< Eigen::Index >( *point )];
    }
    const double share = point ? static_cast< double >( *point ) / static_cast< double >( n - 1 ) : time / duration;
    const auto [lambda, fraction] = law_at( transfer, share );
    pr::AttitudeSetup out{ .model = setup.model, .lambda = lambda, .fraction = fraction, .time = time };
    if ( point )
    {
        out.x = transfer.states.row( static_cast< Eigen::Index >( *point ) ).transpose();
        return out;
    }
    // The law flown from the point before.
    out.x = transfer.states.row( before ).transpose();
    pr::TransferSetup from = setup;
    from.x0 = out.x;
    from.integration = dyn::Options{ .rtol = 1e-12, .atol = 1e-12 };
    std::vector< double > fractions( static_cast< std::size_t >( transfer.fractions.size() ) );
    for ( std::size_t j = 0; j < fractions.size(); ++j )
    {
        fractions[j] = transfer.fractions[static_cast< Eigen::Index >( j )];
    }
    const std::vector< double > at{ time };
    auto states = pr::law_states( from, nodes_of( transfer.nodes ), duration, transfer.times[before], at, fractions );
    if ( !states )
    {
        return std::unexpected{ states.error() };
    }
    out.x = states->front();
    return out;
}

std::expected< pr::AttitudeResult, lunorbit::Error > at_point(
    const pr::TransferSetup& setup, const CollocatedTransfer& transfer, std::optional< std::size_t > point, double time,
    std::size_t intervals, const pr::AttitudeLimits& limits, double slewing,
    const std::optional< lunorbit::Vec3d >& sun, bool sun_at_epoch, const pr::SqpOptions& options, double margin,
    double jerk, const std::optional< double >& cone, double smoothing, double refusal )
{
    auto s = revolution_at( setup, transfer, point, time );
    if ( !s )
    {
        return std::unexpected{ s.error() };
    }
    s->sun = sun;
    s->intervals = intervals;
    s->limits = limits;
    s->slewing = slewing;
    s->jerk = jerk;
    s->cone = cone.value_or( std::numeric_limits< double >::quiet_NaN() );
    s->smoothing = smoothing;
    s->sun_at_epoch = sun_at_epoch;
    s->margin = margin;
    s->refusal = refusal;
    return pr::attitude_over_revolution( *s, options );
}

// The points of a transfer of n points asked for: `points`, or all.
std::vector< std::size_t > chosen_points( const std::optional< std::vector< std::size_t > >& points, std::size_t n )
{
    if ( points )
    {
        return *points;
    }
    std::vector< std::size_t > out( n );
    for ( std::size_t i = 0; i < n; ++i )
    {
        out[i] = i;
    }
    return out;
}

// attitudes_along's results in the order asked, or the first point's (or time's) error.
std::vector< AttitudeRevolution > along_results(
    const std::vector< std::optional< pr::AttitudeResult > >& results, const std::vector< std::string >& errors,
    const std::vector< double >& seconds, const std::vector< std::size_t >& chosen,
    const std::optional< std::vector< double > >& times )
{
    std::vector< AttitudeRevolution > out;
    for ( std::size_t c = 0; c < chosen.size(); ++c )
    {
        const auto& r = results[c];
        if ( !errors[c].empty() || !r.has_value() )
        {
            fail(
                times ? std::format( "attitudes_along, time {} s: {}", ( *times )[c], errors[c] )
                      : std::format( "attitudes_along, point {}: {}", chosen[c], errors[c] ) );
        }
        out.push_back( convert( *r, seconds[c] ) );
    }
    return out;
}

// Spec 0029 increment 1 at the points of a collocated transfer (all, or `points`), over threads, the Sun given at each
// (suns, by rows) or the model's. Revision 6: `progress`, where given, is called on the calling thread with each
// point's place in `points` and its result as its solve ends (the GIL taken for each call; the solves run without it);
// an exception it raises stops the points not yet begun and is raised once those under way have ended. The results
// depend neither on it nor on the threads.
std::vector< AttitudeRevolution > along(
    const pr::TransferSetup& setup, const CollocatedTransfer& transfer, std::size_t intervals,
    const pr::AttitudeLimits& limits, double slewing, const std::optional< Eigen::MatrixXd >& suns,
    const std::optional< std::vector< std::size_t > >& points, unsigned threads, bool sun_at_epoch,
    const std::optional< nb::callable >& progress, int max_iterations, const std::optional< double >& max_seconds,
    double margin, double jerk, const std::optional< double >& cone,
    const std::optional< std::vector< double > >& times, double smoothing, double refusal )
{
    const auto n = static_cast< std::size_t >( transfer.states.rows() );
    if ( n < 2 || transfer.nodes.rows() < 2 )
    {
        fail( "attitudes_along: a collocated transfer of two points and two nodes at least" );
    }
    if ( points && times )
    {
        fail( "attitudes_along: points or times, not both" );
    }
    const pr::SqpOptions options =
        attitude_options_of( pr::attitude_options(), max_iterations, max_seconds, std::nullopt );
    const std::vector< std::size_t > chosen =
        times ? std::vector< std::size_t >( times->size() ) : chosen_points( points, n );
    if ( suns && static_cast< std::size_t >( suns->rows() ) != chosen.size() )
    {
        fail( std::format( "attitudes_along: {} Suns for {} points", suns->rows(), chosen.size() ) );
    }
    std::vector< std::optional< pr::AttitudeResult > > results( chosen.size() );
    std::vector< std::string > errors( chosen.size() );
    std::vector< double > seconds( chosen.size(), 0.0 );
    std::atomic< bool > stopped{ false };
    const auto solve = [&]( std::size_t c )
    {
        if ( stopped.load() )
        {
            return;
        }
        const auto start = std::chrono::steady_clock::now();
        std::optional< lunorbit::Vec3d > sun;
        if ( suns )
        {
            sun = suns->row( static_cast< Eigen::Index >( c ) ).transpose();
        }
        auto r = times ? at_point(
                             setup, transfer, std::nullopt, ( *times )[c], intervals, limits, slewing, sun,
                             sun_at_epoch, options, margin, jerk, cone, smoothing, refusal )
                       : at_point(
                             setup, transfer, chosen[c], 0.0, intervals, limits, slewing, sun, sun_at_epoch, options,
                             margin, jerk, cone, smoothing, refusal );
        if ( r )
        {
            results[c] = std::move( *r );
        }
        else
        {
            errors[c] = r.error().message;
        }
        seconds[c] = seconds_since( start );
    };
    if ( progress )
    {
        const nb::callable& f = *progress;
        pr::detail::collocation_impl::for_points_heard(
            chosen.size(), threads, solve, stopped,
            [&]( std::size_t c )
            {
                const auto& r = results[c];
                if ( !r )
                {
                    return; // a point that failed: raised below
                }
                AttitudeRevolution a = convert( *r, seconds[c] );
                const nb::gil_scoped_acquire gil;
                f( c, nb::cast( std::move( a ), nb::rv_policy::move ) );
            } );
    }
    else
    {
        pr::detail::collocation_impl::for_points( chosen.size(), threads, solve );
    }
    return along_results( results, errors, seconds, chosen, times );
}

AttitudeTransfer joint(
    const pr::TransferSetup& setup, std::size_t intervals, std::size_t revolution, const pr::AttitudeLimits& limits,
    double slewing, double weight, const std::optional< Eigen::Vector3d >& sun, unsigned threads,
    const std::string& device, int max_iterations, const std::optional< double >& max_seconds,
    const std::optional< nb::callable >& progress, bool sun_at_epoch, double margin, double jerk,
    const std::optional< double >& cone, const std::optional< nb::callable >& first_progress,
    const std::optional< std::vector< double > >& places, double smoothing )
{
    Devices devices;
    pr::AttitudeTransferSetup s{
        .transfer = pr::CollocationSetup{ .transfer = setup, .intervals = intervals, .threads = threads },
        .intervals = revolution,
        .limits = limits,
        .slewing = slewing,
        .jerk = jerk,
        .cone = cone.value_or( std::numeric_limits< double >::quiet_NaN() ),
        .smoothing = smoothing,
        .weight = weight,
        .sun = sun,
        .sun_at_epoch = sun_at_epoch,
        .margin = margin
    };
    s.batch = devices.blocks( device );
    s.transfer.batch = devices.points( device );
    s.places = places.value_or( std::vector< double >{} ); // revision 13 (35)
    if ( first_progress ) // revision 12: on the calling thread, the GIL taken for each call
    {
        s.first_solved =
            [&f = *first_progress]( std::size_t k, std::size_t, const pr::AttitudeResult& r, double seconds )
        {
            AttitudeRevolution a = convert( r, seconds );
            const nb::gil_scoped_acquire gil;
            f( k, nb::cast( std::move( a ), nb::rv_policy::move ) );
        };
    }
    pr::SqpOptions options =
        attitude_options_of( pr::attitude_transfer_options(), max_iterations, max_seconds, progress );
    options.threads = static_cast< int >( threads ); // LUNOPT's KKT factor on the solve's threads too
    const auto r = unwrap( pr::attitude_transfer( s, options ) );
    AttitudeTransfer out{ .converged = r.sqp.converged,
                          .met = r.sqp.met,
                          .stop = std::string( pr::stop_name( r.sqp.stop ) ),
                          .iterations = r.sqp.iterations,
                          .evaluations = r.sqp.evaluations,
                          .stationarity = r.sqp.stationarity,
                          .transfer = convert( r.transfer ),
                          .alone_duration = r.alone_duration,
                          .power = r.power,
                          .pointing = r.pointing,
                          .coast_pointing = r.coast_pointing,
                          .mesh_pointing = r.mesh_pointing,
                          .rate = r.rate,
                          .acceleration = r.acceleration,
                          .history = r.sqp.history,
                          .shares = r.shares };
    for ( const auto& a : r.attitudes )
    {
        out.attitudes.push_back( convert( a ) );
    }
    return out;
}

// Spec 0029: the attitude along a transfer (options 1 and 2).
void bind_attitude( nb::module_& m )
{
    nb::class_< pr::AttitudeLimits >(
        m, "AttitudeLimits", "Spec 0029 (5): the body's rate [rad/s] and acceleration [rad/s^2] on each body axis." )
        .def(
            "__init__", []( pr::AttitudeLimits* self, double rate, double acceleration )
            { new ( self ) pr::AttitudeLimits{ .rate = rate, .acceleration = acceleration }; },
            "rate"_a = pr::AttitudeLimits{}.rate, "acceleration"_a = pr::AttitudeLimits{}.acceleration )
        .def_rw( "rate", &pr::AttitudeLimits::rate )
        .def_rw( "acceleration", &pr::AttitudeLimits::acceleration );

    nb::class_< AttitudeRevolution >(
        m, "AttitudeRevolution",
        "Spec 0029 (10): a design point's revolution in attitude at its 2 M points: the eccentric longitudes F and the "
        "times from F = 0 [s], the true longitudes [rad], the quaternions (2M x 4, scalar first, the body's axes into "
        "the transfer's frame), the body rates [rad/s] and accelerations [rad/s^2] (2M x 3), the thrust's weights, the "
        "mean orbit's positions [km], the law's direction, the body's Y and Z (2M x 3, unit), the yaw about the law's "
        "direction flown and yaw steering's [rad, continuous], the power collected at each point, the Sun's direction; "
        "the mean power (1: always on the Sun), the first guess's, what yaw steering asks (rate, acceleration), +Z's "
        "largest angle from the law [rad], and the solve's verdict. Revision 6: the solve's record, its evaluations, "
        "its last stationarity (relative), the answer's infeasibility (its largest violation over its tolerance: 1 or "
        "less is met; the last iteration reported need not be the answer), its wall-clock seconds (the problem's "
        "set-up included) and its iterations (history, SqpIteration as collocated_transfer's progress hears them); an "
        "AttitudeTransfer's points, solved together, carry the joint solve's verdict, counts and infeasibility "
        "(converged, met, stop, iterations, evaluations, stationarity) but no history, and seconds 0 (the joint "
        "solve's iterations are the AttitudeTransfer's)." )
        .def_ro( "converged", &AttitudeRevolution::converged )
        .def_ro( "met", &AttitudeRevolution::met )
        .def_ro( "stop", &AttitudeRevolution::stop )
        .def_ro( "iterations", &AttitudeRevolution::iterations )
        .def_ro( "evaluations", &AttitudeRevolution::evaluations )
        .def_ro( "stationarity", &AttitudeRevolution::stationarity )
        .def_ro( "infeasibility", &AttitudeRevolution::infeasibility )
        .def_ro( "seconds", &AttitudeRevolution::seconds )
        .def_ro( "history", &AttitudeRevolution::history )
        .def_ro( "power", &AttitudeRevolution::power )
        .def_ro( "first_power", &AttitudeRevolution::first_power )
        .def_ro( "ideal_rate", &AttitudeRevolution::ideal_rate )
        .def_ro( "ideal_acceleration", &AttitudeRevolution::ideal_acceleration )
        .def_ro( "pointing", &AttitudeRevolution::pointing )
        .def_ro( "coast_pointing", &AttitudeRevolution::coast_pointing )
        .def_ro( "mesh_pointing", &AttitudeRevolution::mesh_pointing )
        .def_ro( "demand_rate", &AttitudeRevolution::demand_rate )
        .def_ro( "demand_available", &AttitudeRevolution::demand_available )
        .def_ro( "demand_time", &AttitudeRevolution::demand_time )
        .def_ro( "demand_duration", &AttitudeRevolution::demand_duration )
        .def_ro( "demand_coast", &AttitudeRevolution::demand_coast )
        .def_ro( "refused", &AttitudeRevolution::refused )
        .def_ro( "longitudes", &AttitudeRevolution::longitudes )
        .def_ro( "times", &AttitudeRevolution::times )
        .def_ro( "true_longitudes", &AttitudeRevolution::true_longitudes )
        .def_ro( "q", &AttitudeRevolution::q )
        .def_ro( "rates", &AttitudeRevolution::rates )
        .def_ro( "accelerations", &AttitudeRevolution::accelerations )
        .def_ro( "weights", &AttitudeRevolution::weights )
        .def_ro( "positions", &AttitudeRevolution::positions )
        .def_ro( "thrust", &AttitudeRevolution::thrust )
        .def_ro( "body_y", &AttitudeRevolution::body_y )
        .def_ro( "body_z", &AttitudeRevolution::body_z )
        .def_ro( "yaw", &AttitudeRevolution::yaw )
        .def_ro( "ideal_yaw", &AttitudeRevolution::ideal_yaw )
        .def_ro( "node_power", &AttitudeRevolution::node_power )
        .def_ro( "sun", &AttitudeRevolution::sun );

    nb::class_< AttitudeTransfer >(
        m, "AttitudeTransfer",
        "Spec 0029 increment 3: the transfer and each design point's attitude together: the joint solve's verdict, the "
        "transfer's part (a CollocatedTransfer), the transfer alone's duration [s], each point's attitude, the mean "
        "power over the points, +Z's largest angle from the law [rad], the largest rate [rad/s] and acceleration "
        "[rad/s^2] flown, and the SQP's iterations." )
        .def_ro( "converged", &AttitudeTransfer::converged )
        .def_ro( "met", &AttitudeTransfer::met )
        .def_ro( "stop", &AttitudeTransfer::stop )
        .def_ro( "iterations", &AttitudeTransfer::iterations )
        .def_ro( "evaluations", &AttitudeTransfer::evaluations )
        .def_ro( "stationarity", &AttitudeTransfer::stationarity )
        .def_ro( "transfer", &AttitudeTransfer::transfer )
        .def_ro( "alone_duration", &AttitudeTransfer::alone_duration )
        .def_ro( "attitudes", &AttitudeTransfer::attitudes )
        .def_ro( "power", &AttitudeTransfer::power )
        .def_ro( "pointing", &AttitudeTransfer::pointing )
        .def_ro( "coast_pointing", &AttitudeTransfer::coast_pointing )
        .def_ro( "mesh_pointing", &AttitudeTransfer::mesh_pointing )
        .def_ro( "rate", &AttitudeTransfer::rate )
        .def_ro( "acceleration", &AttitudeTransfer::acceleration )
        .def_ro( "history", &AttitudeTransfer::history )
        .def_ro( "shares", &AttitudeTransfer::shares );

    m.def(
        "mesh_cone", &dyn::mesh_cone, "intervals"_a,
        "Spec 0029 (30): +Z's cone at the midpoints [rad, an axis] of a revolution in `intervals` where none is "
        "given: 2 ( 2 pi / intervals )^4 within [ 1e-3, 0.2 ]." );
    m.def(
        "attitude_over_revolution", &over_revolution, "model"_a, "state"_a, "costates"_a, nb::kw_only(), "time"_a = 0.0,
        "sun"_a = nb::none(), "intervals"_a = 32, "limits"_a = pr::AttitudeLimits{},
        "slewing"_a = dyn::attitude_slewing, "fraction"_a = nb::none(), "max_iterations"_a = 200,
        "max_seconds"_a = nb::none(), "sun_at_epoch"_a = false, "margin"_a = dyn::pointing_margin,
        "jerk"_a = dyn::attitude_jerk, "cone"_a = nb::none(), "smoothing"_a = dyn::attitude_smoothing,
        "refusal"_a = dyn::attitude_refusal, nb::call_guard< nb::gil_scoped_release >(),
        "Spec 0029 increment 1: a design point's revolution in attitude (its averaged state p [km], f, g, h, k, m "
        "[kg], its five costates, its time [s since the model's bodies' epoch]), the thrust along the body's +Z on "
        "the law, the solar array about Y turned for the most power within the limits (AttitudeLimits); the Sun's "
        "direction given, or the model's at the time (its Sun's pull or eclipses; `sun_at_epoch`: by the "
        "low-precision series at its bodies' epoch and frame even without them); M intervals in the eccentric "
        "longitude. Revision 7, with coasts (a fraction below one, the model's or `fraction`; eclipses): +Z is free on "
        "them and on the law wherever the engine is on, the thrust's weight one half or more (revision 15; 1e-3 "
        "before), released over `margin` of the switch's widths into each coast (spec 0029 (19), (28), (37)); "
        "`pointing` is +Z's largest angle from the law where the thrust's weight (`weights`) is one half or more, "
        "`coast_pointing` where it is less. Revision 10: the accelerations are linear "
        "between the mesh points (the even points; a midpoint's is its neighbours' mean), +Z is on the law at the "
        "mesh points and within `cone` [rad, an axis; none: the mesh's, 1e-3 from 43 intervals on and wider below] "
        "of it at the midpoints, and `jerk` weighs the accelerations' "
        "variation from mesh point to mesh point beside `slewing` (spec 0029 (29) to (31)); `mesh_pointing` is "
        "`pointing` at the mesh points alone. Revision 14: the slewing's and the jerk's accelerations are measured "
        "against the lesser of the body's limit and `smoothing` times the revolution's mean motion squared (spec 0029 "
        "(36); inf: the limit alone, as before). Revision 15, (38): `demand_rate` is the most the pointing asks of the "
        "body, the law's turn between two mesh points with the engine on or the slew across a coast "
        "(`demand_coast`), from `demand_time` over `demand_duration`, and `demand_available` what the body reaches "
        "across +Z; beyond `refusal` times that the revolution is answered at once, unsolved: stop 'infeasible', "
        "`refused`, the attitude the first guess's (inf: every revolution solved). Not converged is not "
        "an error: check converged, met and stop." );
    m.def(
        "attitudes_along", &along, "setup"_a, "transfer"_a, nb::kw_only(), "intervals"_a = 64,
        "limits"_a = pr::AttitudeLimits{}, "slewing"_a = dyn::attitude_slewing, "suns"_a = nb::none(),
        "points"_a = nb::none(), "threads"_a = 0U, "sun_at_epoch"_a = false, "progress"_a = nb::none(),
        "max_iterations"_a = 200, "max_seconds"_a = nb::none(), "margin"_a = dyn::pointing_margin,
        "jerk"_a = dyn::attitude_jerk, "cone"_a = nb::none(), "times"_a = nb::none(),
        "smoothing"_a = dyn::attitude_smoothing, "refusal"_a = dyn::attitude_refusal,
        nb::call_guard< nb::gil_scoped_release >(),
        "Spec 0029 increment 1 at the points of a collocated transfer (`points`, by index; all by default), over "
        "threads: each point's revolution in attitude at its state, its costates (linear between the law's nodes) "
        "and its time; suns (one a chosen point, by rows) or the setup's model's Sun. Revision 6: `progress`, a "
        "callable, hears each point as its solve ends, progress(k, revolution) with k its place in `points` (in the "
        "order the solves end, on the calling thread); an exception it raises stops the points not yet begun and is "
        "raised once those under way have ended. The answers are the same for any threads and with or without it. "
        "Revision 7: max_iterations and max_seconds bound each point's solve (a point cut short answers with the best "
        "point it met that meets its constraints, its stop 'time' or 'iterations'); with coasts (the model's fraction "
        "below one, the transfer's free fractions, eclipses) +Z is free on them, as attitude_over_revolution's "
        "(`margin`). Revision 13: `times` [s from the transfer's start] in place of `points`, revolutions at epochs of "
        "their own: each state the law flown from the transfer's point at or before it (law_states), the costates and "
        "the fraction linear between the nodes; suns then one a time. Revision 14: `smoothing`, as "
        "attitude_over_revolution's (spec 0029 (36)). Revision 15: `refusal`, as attitude_over_revolution's: a point "
        "whose law the body cannot follow is answered at once, `refused`, with what it asks (spec 0029 (38))." );
    m.def(
        "attitude_transfer", &joint, "setup"_a, "intervals"_a, nb::kw_only(), "revolution"_a = 16,
        "limits"_a = pr::AttitudeLimits{}, "slewing"_a = dyn::attitude_slewing, "weight"_a = 1.0, "sun"_a = nb::none(),
        "threads"_a = 0U, "device"_a = "cpu", "max_iterations"_a = 200, "max_seconds"_a = nb::none(),
        "progress"_a = nb::none(), "sun_at_epoch"_a = false, "margin"_a = dyn::pointing_margin,
        "jerk"_a = dyn::attitude_jerk, "cone"_a = nb::none(), "first_progress"_a = nb::none(), "places"_a = nb::none(),
        "smoothing"_a = dyn::attitude_smoothing, nb::call_guard< nb::gil_scoped_release >(),
        "Spec 0029 increment 3, option 2: the transfer (collocated on `intervals`) and each design point's "
        "revolution in attitude (`revolution` intervals) together, the costates the law's controls and +Z held on "
        "their law, the limits changing the law where the body cannot follow it; the transfer-average power lost "
        "weighted against the transfer's objective (`weight`); the Sun fixed (given, or each point's in the "
        "transfer alone). Revision 7, with coasts (the model's fraction below one, a free fraction, eclipses): +Z "
        "free on them and on the law wherever the engine is on (`margin`, as attitude_over_revolution's), the costates "
        "still deciding where the engine coasts. `device`: 'cpu', or 'gpu' (a CUDA build) for the blocks' partials "
        "with continuous thrust (the attitude's blocks on the device take no coasts yet). Revision 12: "
        "`first_progress`, a callable, hears each point's attitude solved alone (the joint solve's first guess) as its "
        "solve ends, first_progress(k, revolution), k the point's index among the transfer's 2 intervals + 1 points "
        "and revolution an AttitudeRevolution of that solve (its record, figures and seconds), on the calling thread "
        "in the order they end; an exception it raises stops the points not yet begun and is raised once those under "
        "way have ended. The answer is the same with or without it. Revision 13: `places`, shares of the transfer's "
        "time (0 to 1), the revolutions there in place of the points, their inputs lifted (unknowns of their own held "
        "to the transcription's interpolants by rows; spec 0029 (35)), each one's time its share of the transfer "
        "alone's duration; `shares` in the result says where each revolution is (a point's k / ( 2 intervals )). "
        "Revision 14: `smoothing`, as attitude_over_revolution's, each point's mean motion the transfer alone's (spec "
        "0029 (36))." );
}

} // namespace

void bind_transfers( nb::module_& m )
{
    bind_forces( m );

    auto target_class =
        nb::class_< pr::TransferTarget >(
            m, "TransferTarget",
            "The target's mean elements (spec 0028 (14), (25)): the semi-major axis a [km], the eccentricity e and the "
            "inclination i [rad], each with its tolerance; the argument of perigee aop and the node raan [rad] where "
            "given, else None (free). An equatorial target (i = 0) has no node: its aop is the longitude of perigee. "
            "The "
            "node and the argument of perigee are the target's at the start, drifting at node_rate and perigee_rate "
            "[rad/s] (spec 0028 (39), (40): j2_rates gives the target's own; 0: a fixed plane). Spec 0028 (58): a, e "
            "and "
            "i may each be None (free) or given by a range in place of a value (a_min and a_max, e_min and e_max, "
            "i_min "
            "and i_max, either end open where None: the collocation's only); the same type is a start's "
            "(TransferSetup's "
            "start)." )
            .def(
                "__init__",
                []( pr::TransferTarget* self, std::optional< double > a, std::optional< double > i,
                    std::optional< double > e, std::optional< double > aop, std::optional< double > raan,
                    double tolerance_a, double tolerance_e, double tolerance_i, double node_rate, double perigee_rate,
                    std::optional< double > a_min, std::optional< double > a_max, std::optional< double > e_min,
                    std::optional< double > e_max, std::optional< double > i_min, std::optional< double > i_max )
                {
                    new ( self ) pr::TransferTarget{ transfer_target(
                        a, i, e, aop, raan, tolerance_a, tolerance_e, tolerance_i, node_rate, perigee_rate,
                        { a_min, a_max, e_min, e_max, i_min, i_max } ) };
                },
                "a"_a, "i"_a, "e"_a = 0.0, "aop"_a = nb::none(), "raan"_a = nb::none(), "tolerance_a"_a = 1e-3,
                "tolerance_e"_a = 1e-6, "tolerance_i"_a = 1e-6, "node_rate"_a = 0.0, "perigee_rate"_a = 0.0,
                "a_min"_a = nb::none(), "a_max"_a = nb::none(), "e_min"_a = nb::none(), "e_max"_a = nb::none(),
                "i_min"_a = nb::none(), "i_max"_a = nb::none() )
            .def_ro( "node_rate", &pr::TransferTarget::node_rate )
            .def_ro( "perigee_rate", &pr::TransferTarget::perigee_rate )
            .def_prop_ro( "a", []( const pr::TransferTarget& t ) { return given( t.a ); } )
            .def_prop_ro( "e", []( const pr::TransferTarget& t ) { return given( t.e ); } )
            .def_prop_ro( "i", []( const pr::TransferTarget& t ) { return given( t.i ); } )
            .def_prop_ro( "a_min", []( const pr::TransferTarget& t ) { return given( t.a_min ); } )
            .def_prop_ro( "a_max", []( const pr::TransferTarget& t ) { return given( t.a_max ); } )
            .def_prop_ro( "e_min", []( const pr::TransferTarget& t ) { return given( t.e_min ); } )
            .def_prop_ro( "e_max", []( const pr::TransferTarget& t ) { return given( t.e_max ); } )
            .def_prop_ro( "i_min", []( const pr::TransferTarget& t ) { return given( t.i_min ); } )
            .def_prop_ro( "i_max", []( const pr::TransferTarget& t ) { return given( t.i_max ); } )
            .def_prop_ro(
                "aop", []( const pr::TransferTarget& t )
                { return std::isnan( t.aop ) ? std::optional< double >{} : std::optional{ t.aop }; } )
            .def_prop_ro(
                "raan", []( const pr::TransferTarget& t )
                { return std::isnan( t.raan ) ? std::optional< double >{} : std::optional{ t.raan }; } )
            .def_ro( "tolerance_a", &pr::TransferTarget::tolerance_a )
            .def_ro( "tolerance_e", &pr::TransferTarget::tolerance_e )
            .def_ro( "tolerance_i", &pr::TransferTarget::tolerance_i )
            .def_prop_ro(
                "constraints",
                []( const pr::TransferTarget& t )
                {
                    std::vector< std::string > names;
                    for ( const auto& c : pr::target_constraints( t ) )
                    {
                        names.push_back( c.name );
                    }
                    return names;
                },
                "The names of the target's constraints, in their order (spec 0028 (25))." );
    bind_table_methods( target_class );

    bind_path_constraints( m );
    bind_attitude( m );

    auto setup_class =
        nb::class_< pr::TransferSetup >(
            m, "TransferSetup",
            "A transfer (spec 0028 (12) to (14), (19) to (21), (36) to (38)): the averaged model, the start's averaged "
            "state x0 = ( p [km], f, g, h, k, mass [kg] ), the target, the number of costate nodes, and the "
            "integration's "
            "tolerances (the first guess's propagation). The fastest: duration 0 (free) and fraction 'given' (the "
            "model's). The least propellant for a given duration [s]: the fraction free, 'one' for the transfer or "
            "'nodes' (one per costate node), between fraction_min and fraction_max (below one). start (spec 0028 "
            "(56)): "
            "the start given by its elements as a TransferTarget is (any of them free; its drift ignored), the mass "
            "x0's: "
            "the collocation's start is then unknowns constrained by them, x0 its first guess (turned onto the "
            "target's "
            "plane where the start's node is free: the target's must be given). None: x0 itself, fixed. path (spec "
            "0028 "
            "(82)): PathConstraints held at every point of the collocation's mesh (the collocation's only). gauge: "
            "the costate of ln p of the first guess (and of the shooting's law), +1 raises the orbit, -1 lowers it "
            "(spec 0028 (13); a spiral down needs -1)." )
            .def(
                "__init__",
                []( pr::TransferSetup* self, const dyn::AveragedModel& model, const Vector6& x0,
                    const pr::TransferTarget& target, std::size_t nodes, double rtol, double atol, double duration,
                    const std::string& fraction, double fraction_min, double fraction_max,
                    const std::optional< pr::TransferTarget >& start, const std::vector< pr::PathConstraint >& path,
                    double gauge )
                {
                    if ( gauge != 1.0 && gauge != -1.0 )
                    {
                        fail( std::format( "gauge {}: +1 (up) or -1 (down)", gauge ) );
                    }
                    new ( self ) pr::TransferSetup{ transfer_setup(
                        model, x0, target, nodes, rtol, atol, duration, fraction, fraction_min, fraction_max, start,
                        path ) };
                    self->gauge = gauge;
                },
                "model"_a, "x0"_a, "target"_a, "nodes"_a = 10, "rtol"_a = 1e-10, "atol"_a = 1e-10, "duration"_a = 0.0,
                "fraction"_a = "given", "fraction_min"_a = 0.05, "fraction_max"_a = 0.95, "start"_a = nb::none(),
                "path"_a = std::vector< pr::PathConstraint >{}, "gauge"_a = 1.0 )
            // Copies, as PhasedSetup's phases: a list or an optional read from def_rw refers into the setup.
            .def_prop_rw(
                "path", []( const pr::TransferSetup& s ) { return s.path; },
                []( pr::TransferSetup& s, std::vector< pr::PathConstraint > path ) { s.path = std::move( path ); } )
            .def_rw( "duration", &pr::TransferSetup::duration )
            .def_prop_rw(
                "fraction", []( const pr::TransferSetup& s ) { return fraction_name( s.fraction ); },
                []( pr::TransferSetup& s, const std::string& name ) { s.fraction = fraction_form( name ); } )
            .def_rw( "fraction_min", &pr::TransferSetup::fraction_min )
            .def_rw( "fraction_max", &pr::TransferSetup::fraction_max )
            .def_rw( "model", &pr::TransferSetup::model )
            .def_prop_rw(
                "x0", []( const pr::TransferSetup& s ) { return Vector6{ s.x0 }; },
                []( pr::TransferSetup& s, const Vector6& x ) { s.x0 = x; } )
            .def_rw( "target", &pr::TransferSetup::target )
            .def_prop_rw(
                "start", []( const pr::TransferSetup& s ) { return s.start; },
                []( pr::TransferSetup& s, const std::optional< pr::TransferTarget >& start ) { s.start = start; } )
            .def_rw( "nodes", &pr::TransferSetup::nodes )
            .def_rw( "gauge", &pr::TransferSetup::gauge );
    bind_table_methods( setup_class );

    m.def(
        "averaged_state",
        []( double a, double e, double i, double raan, double aop, double mass )
        {
            const bool valid = a > 0.0 && e >= 0.0 && e < 1.0 && i >= 0.0 && i < std::numbers::pi && mass > 0.0;
            if ( !valid )
            {
                fail( std::format( "a {} km, e {}, i {} rad, mass {} kg: an ellipse, prograde", a, e, i, mass ) );
            }
            const double t = std::tan( i / 2.0 );
            Vector6 x;
            x << a * ( 1.0 - e * e ), e * std::cos( aop + raan ), e * std::sin( aop + raan ), t * std::cos( raan ),
                t * std::sin( raan ), mass;
            return x;
        },
        "a"_a, "e"_a, "i"_a, "raan"_a, "aop"_a, "mass"_a,
        "The averaged state ( p, f, g, h, k, mass ) of mean elements: a [km], e, i, raan and the argument of perigee "
        "[rad], the mass [kg] (spec 0028 (5))." );

    m.def(
        "averaged_elements",
        []( const Vector6& x )
        {
            const double e = std::hypot( x[1], x[2] );
            const double raan = std::atan2( x[4], x[3] );
            nb::dict out;
            out["a"] = x[0] / ( 1.0 - e * e );
            out["e"] = e;
            out["i"] = 2.0 * std::atan( std::hypot( x[3], x[4] ) );
            out["raan"] = raan;
            out["aop"] = std::atan2( x[2], x[1] ) - raan;
            out["mass"] = x[5];
            return out;
        },
        "state"_a,
        "The mean elements of an averaged state ( p, f, g, h, k, mass ): a dict of a [km], e, i, raan, aop [rad] and "
        "mass [kg] (aop undefined where e = 0, raan where i = 0)." );

    m.def(
        "averaged_rates",
        []( const dyn::AveragedModel& model, const Vector6& x, const Vector5& lambda, std::optional< double > fraction,
            double t )
        {
            const dyn::AveragedState< double > state = x;
            const dyn::Costates< double > costates = lambda;
            const bool inside = !fraction || ( *fraction > 0.0 && *fraction < 1.0 ); // NaN is outside
            if ( !inside )
            {
                fail( std::format( "fraction {}: in ( 0, 1 )", *fraction ) );
            }
            const dyn::At< double > at{ t };
            return Vector6{ fraction ? dyn::averaged_rates( state, costates, model, *fraction, at )
                                     : dyn::averaged_rates( state, costates, model, at ) };
        },
        "model"_a, "state"_a, "costates"_a, nb::kw_only(), "fraction"_a = nb::none(), "time"_a = 0.0,
        "The rates of the averaged state ( p, f, g, h, k, mass ) under the costates of ( ln p, f, g, h, k ) (spec "
        "0028 (9), with a fraction below one (33)): per second. `fraction` in place of the model's (37); `time` [s "
        "since "
        "the model's bodies' epoch] where it has the Sun or the Moon (72)." );

    m.def(
        "j2_rates",
        []( const dyn::AveragedModel& model, double a, double e, double i )
        {
            const auto r = pr::j2_rates( model, a, e, i );
            return std::pair{ r.node, r.perigee };
        },
        "model"_a, "a"_a, "e"_a, "i"_a,
        "The secular rates [rad/s] of the node and of the argument of perigee of the mean orbit a [km], e, i [rad] "
        "under the model's J2 (spec 0028 (11), (39)): a target's drift." );

    m.def(
        "thrust_profile", &thrust_profile, "model"_a, "state"_a, "costates"_a, nb::kw_only(), "points"_a = 360,
        "time"_a = 0.0,
        "The thrust over the revolution of the averaged state x under the costates (spec 0028 (8), (30)): at "
        "`points` true longitudes uniform over [0, 2 pi), the switch's value (1 throughout where the fraction is "
        "one), the light (spec 0028 (74): 0 in the body's shadow, 1 throughout without eclipses; at `time` [s "
        "since the bodies' epoch]), the zone's factor (spec 0028 (85): 0 near the Sun's line, 1 throughout without the "
        "zone), the effectivity and the direction in RTN; the threshold and the radius of the switch (None without "
        "one). The thrust flown is the switch's value times the light times the zone's factor." );

    m.def(
        "averaged_start", []( const Vector6& x, double mass, const dyn::AveragedModel& model )
        { return Vector6{ pr::averaged_start( x, mass, model ) }; }, "state"_a, "mass"_a, "model"_a,
        "The averaged state of an osculating state ( r [km], v [km/s] ) in the transfer's frame, by the analytical "
        "mean elements of J2's first-order theory (spec 0028 (17))." );

    m.def(
        "edelbaum",
        []( double mu, double a0, double a1, double di )
        {
            const auto e = pr::edelbaum( mu, a0, a1, di );
            return std::pair{ e.delta_v, e.yaw };
        },
        "mu"_a, "a0"_a, "a1"_a, "di"_a,
        "Edelbaum's transfer between circular orbits of radii a0 and a1 [km] with a plane change di [rad]: ( the Δv "
        "[km/s], his first yaw [rad] ). A bound: the optimal law is cheaper (spec 0028 (15))." );

    nb::class_< TransferSensitivity >(
        m, "TransferSensitivity",
        "The optimum's partials (spec 0028 (44)) to q = ( p [km], f, g, h, k, m [kg] of the start, the thrust's "
        "logarithm ): nodes (K arrays 5 x 7: the unit costates'), duration (7) [s], fractions (F x 7: the free "
        "fractions'), states (2 N + 1 arrays 6 x 7: the points', the first the start's), residual (the KKT system's, "
        "relative)." )
        .def_ro( "nodes", &TransferSensitivity::nodes )
        .def_ro( "duration", &TransferSensitivity::duration )
        .def_ro( "fractions", &TransferSensitivity::fractions )
        .def_ro( "states", &TransferSensitivity::states )
        .def_ro( "residual", &TransferSensitivity::residual );

    nb::class_< CollocatedTransfer >(
        m, "CollocatedTransfer",
        "What the collocation found (spec 0028 increment 4): the solver's converged, met, stop (why it stopped, spec "
        "0028 (81): 'converged', 'iterations', 'stalled', 'infeasible', 'feasible' (not converged, at the best point "
        "met that meets the constraints), 'time' (max_seconds)), iterations, evaluations and stationarity; the "
        "duration [s], the Δv [km/s] and the propellant [kg]; the end state; the law's nodes (K x 5 unit costates of "
        "( ln p, f, g, h, k ) at s_j = j / ( K - 1 ) of the duration); the times [s] and the states ( p [km], f, g, h, "
        "k, mass [kg] ) at the 2 N + 1 points of the mesh; the sensitivity where asked for." )
        .def_ro( "converged", &CollocatedTransfer::converged )
        .def_ro( "met", &CollocatedTransfer::met )
        .def_ro( "stop", &CollocatedTransfer::stop )
        .def_ro( "iterations", &CollocatedTransfer::iterations )
        .def_ro( "evaluations", &CollocatedTransfer::evaluations )
        .def_ro( "stationarity", &CollocatedTransfer::stationarity )
        .def_ro( "duration", &CollocatedTransfer::duration )
        .def_ro( "delta_v", &CollocatedTransfer::delta_v )
        .def_ro( "propellant", &CollocatedTransfer::propellant )
        .def_ro( "end", &CollocatedTransfer::end )
        .def_ro( "nodes", &CollocatedTransfer::nodes )
        .def_ro( "fractions", &CollocatedTransfer::fractions )
        .def_ro( "times", &CollocatedTransfer::times )
        .def_ro( "states", &CollocatedTransfer::states )
        .def_ro(
            "path_excursions", &CollocatedTransfer::path_excursions,
            "Spec 0028 (83): each path constraint's worst excursion beyond its range between the mesh's points (on the "
            "intervals' cubic Hermite interpolants), in its units (km; e; rad); 0 where none." )
        .def_prop_ro(
            "places", []( const CollocatedTransfer& t ) { return t.places; },
            "Spec 0028 (91), (92): each path constraint's places as solved, shares of the transfer's time (its own, "
            "sorted, with those place_rounds added; empty: every point)." )
        .def_ro( "place_rounds", &CollocatedTransfer::place_rounds, "Spec 0028 (92): the rounds that added places." )
        .def_ro( "sensitivity", &CollocatedTransfer::sensitivity )
        .def_ro( "history", &CollocatedTransfer::history )
        .def_ro( "diagnosis", &CollocatedTransfer::diagnosis )
        .def(
            "__repr__",
            []( const CollocatedTransfer& t )
            {
                return std::format(
                    "CollocatedTransfer(converged={}, stop='{}', duration={:.6g} s, delta_v={:.6g} km/s, "
                    "propellant={:.6g} kg, iterations={})",
                    t.converged ? "True" : "False", t.stop, t.duration, t.delta_v, t.propellant, t.iterations );
            } );

    m.def(
        "collocated_transfer", &collocate, "setup"_a, "intervals"_a, nb::kw_only(), "threads"_a = 0U,
        "max_iterations"_a = 200, "optimality"_a = 1e-6, "guess_nodes"_a = nb::none(), "guess_duration"_a = 0.0,
        "guess_fractions"_a = nb::none(), "warm"_a = nb::none(), "sensitivity"_a = false, "progress"_a = nb::none(),
        "diagnosis"_a = false, "max_seconds"_a = nb::none(), "device"_a = "cpu", "place_rounds"_a = 0U,
        nb::call_guard< nb::gil_scoped_release >(),
        "The transfer by Hermite-Simpson collocation on the sparse SQP (spec 0028 increment 4): the fastest, or the "
        "least propellant for the setup's duration; intervals is the mesh (a multiple of nodes - 1), threads 0 as many "
        "as the hardware has. A warm start (spec 0028 (42)): guess_nodes (K x 5), guess_duration [s] (where the "
        "duration is free) and guess_fractions (where they are free) of a solution before; `warm` (by default where "
        "guess_nodes are given) starts the trust region open and keeps the start's Hessian while the steps are full "
        "(spec 0028 revision 12). `sensitivity`: the optimum's partials to the start and the thrust (spec 0028 (44)) "
        "where it converged. `progress`: called with each SqpIteration as it ends (spec 0028 revision 14; the "
        "result's history keeps them all); `diagnosis`: what holds the optimisation back at its last point (spec 0028 "
        "(53)); `max_seconds`: the solve's time limit (spec 0028 (81), LUNOPT's: the iterations end at the first one "
        "begun after it, the answer the best point met that meets the constraints where the last does not or is "
        "worse; the stop 'time'). `device`: where the points' partials and curvature are evaluated, 'cpu' (the "
        "threads) or 'gpu' (a CUDA build; spec 0029 increments 2 and 5: continuous thrust and coasts, the model's "
        "fraction or a free one, eclipses, the zone about the Sun). `place_rounds` (spec 0028 (92)): rounds of places "
        "added where the path constraints with places of their own are left between them, each solved again from the "
        "answer before (the time limit spans them; the result's places and place_rounds). Not converged is not an "
        "error: check converged, met and stop." );

    bind_phases( m );

    m.def(
        "law_states",
        []( const pr::TransferSetup& setup, const Eigen::MatrixXd& nodes, double duration,
            const std::vector< double >& times, double start, const std::optional< Eigen::VectorXd >& fractions,
            double rtol, double atol )
        {
            pr::TransferSetup s = setup;
            s.integration = dyn::Options{ .rtol = rtol, .atol = atol };
            const auto states =
                unwrap( pr::law_states( s, nodes_of( nodes ), duration, start, times, fractions_of( fractions ) ) );
            Eigen::MatrixXd out( static_cast< Eigen::Index >( states.size() ), 6 );
            for ( std::size_t k = 0; k < states.size(); ++k )
            {
                out.row( static_cast< Eigen::Index >( k ) ) = states[k].transpose();
            }
            return out;
        },
        "setup"_a, "nodes"_a, "duration"_a, "times"_a, nb::kw_only(), "start"_a = 0.0, "fractions"_a = nb::none(),
        "rtol"_a = 1e-12, "atol"_a = 1e-12, nb::call_guard< nb::gil_scoped_release >(),
        "The averaged states at `times` [s from the law's start, increasing, within [ start, duration ]] of the law of "
        "`nodes` (K x 5) and its fractions over the duration [s], propagated from setup.x0 at the law's time `start` "
        "under setup.model (spec 0028 (43)): a stretch of a law flown from any state, under any model (a thrust "
        "scaled, "
        "a pointing error, 0 for a coast)." );

    m.def(
        "law_end",
        []( const pr::TransferSetup& setup, const Eigen::MatrixXd& nodes, double duration, double rtol, double atol,
            const std::optional< Eigen::VectorXd >& fractions )
        {
            pr::TransferSetup s = setup;
            s.integration = dyn::Options{ .rtol = rtol, .atol = atol };
            return Vector6{ unwrap( pr::law_end( s, nodes_of( nodes ), duration, fractions_of( fractions ) ) ) };
        },
        "setup"_a, "nodes"_a, "duration"_a, nb::kw_only(), "rtol"_a = 1e-12, "atol"_a = 1e-12,
        "fractions"_a = nb::none(),
        "The averaged state at the end of the law of `nodes` (K x 5, linear between s_j = j / ( K - 1 )) over the "
        "duration [s], with the free fractions (one, or one per node; None: the model's), propagated from the setup's "
        "start by increment 1's integrator: the collocation's accuracy." );

    nb::class_< pr::DesignLaw >(
        m, "DesignLaw",
        "Spec 0032 section 7.9: an averaged design's law for a trajectory's arc, from design_law: the `costates` law, "
        "the design's duration [s], its thrust fraction (1: on throughout) and whether the engine is off in the shadow "
        "(the arc's `eclipses: coast`, spec 0041 2.6)." )
        .def_prop_ro(
            "law", []( const pr::DesignLaw& d ) { return d.law; },
            "The law (lunorbit.trajectory.CostatesLaw): the design's nodes in the axes named, each free or fixed." )
        .def_ro( "duration", &pr::DesignLaw::duration, "The design's duration [s]." )
        .def_ro(
            "fraction", &pr::DesignLaw::fraction,
            "The thrust fraction: the model's, or the design's one free fraction." )
        .def_ro(
            "eclipses", &pr::DesignLaw::eclipses,
            "Whether the design's engine is off in the shadow: the arc's thrust takes `eclipses='coast'` (spec 0041 "
            "2.6; the threshold 1/2, the design's)." );

    m.def(
        "design_law",
        []( const pr::TransferSetup& setup, const CollocatedTransfer& transfer, const std::string& axes, bool free )
        {
            const std::vector< double > fractions( transfer.fractions.begin(), transfer.fractions.end() );
            return unwrap(
                pr::design_law(
                    setup, nodes_of( transfer.nodes ), fractions, transfer.duration,
                    lunorbit::config::Ref< dyn::UniverseAxes >{ axes }, free ) );
        },
        "setup"_a, "transfer"_a, "axes"_a, nb::kw_only(), "free"_a = true,
        "Spec 0032 section 7.9: the `costates` law of a collocated transfer (its nodes in `axes`, the universe's axes "
        "the design's elements are in: 'icrf', or axes fixed at an epoch), every node free or every one fixed, with "
        "its "
        "duration and fraction, for a trajectory's arc; the caller composes the arc (its start coasting_state of the "
        "design's, its duration and fraction these, `eclipses='coast'` where the design has eclipses). A design the "
        "flight cannot fly as designed is refused: a fraction per node, arcs placed by effectivity, a Sun zone, a "
        "pointing error, the hybrid's biases." );

    m.def(
        "equator_axes", &transfer_axes, "model"_a, "t0"_a, nb::call_guard< nb::gil_scoped_release >(),
        "The transfer's frame at t0 (spec 0028 (18)), its axes as rows in ICRF: z the Earth's celestial intermediate "
        "pole (the CIP: precession and nutation, without the polar motion), x ICRF's x projected onto the equator. A "
        "model without Earth orientation (J2 about ICRF's "
        "z) gives the identity. A state x in ICRF is axes @ x in the frame (position and velocity alike)." );

    m.def(
        "coasting_mean",
        []( const dyn::Model& model, const Tdb& t, const Vector6& x, double mu, double mass,
            const std::optional< lunorbit::Mat3d >& axes, double rtol, double atol )
        {
            const auto options = mean_options( rtol, atol, 1e-10, 1 );
            const auto mean = in_axes(
                model, axes_or( model, t, axes ), [&]( const auto& f )
                { return unwrap( dyn::coasting_mean( f, t, lunorbit::Vec6d{ x }, mu, options ) ); } );
            Vector6 out;
            out << mean.elements, mass;
            return out;
        },
        "model"_a, "t"_a, "x"_a, nb::kw_only(), "mu"_a, "mass"_a = 0.0, "axes"_a = nb::none(), "rtol"_a = 1e-11,
        "atol"_a = 1e-11, nb::call_guard< nb::gil_scoped_release >(),
        "The mean elements of the osculating state x = ( r [km], v [km/s] ) at t, in the transfer's frame `axes` (rows "
        "in ICRF; None: equator_axes( model, t )), by numerical averaging (spec 0028 (27)): the osculating ( p, f, g, "
        "h, k ) averaged in time with a triangular weight over the revolution before t and the revolution after it, "
        "the model's dynamics alone from x (no thrust). The averaged state ( p [km], f, g, h, k, mass [kg] ), the mass "
        "as given; averaged_elements() gives a, e, i, raan, aop. Any eccentricity below one, any prograde "
        "inclination." );

    nb::class_< dyn::EquinoctialMeanState >(
        m, "CoastingState", "The osculating state of mean elements (spec 0028 (28)), and how it was found." )
        .def_prop_ro(
            "x", []( const dyn::EquinoctialMeanState& s ) { return Vector6{ s.x }; },
            "The state ( r [km], v [km/s] ) in the transfer's frame." )
        .def_ro( "iterations", &dyn::EquinoctialMeanState::iterations )
        .def_ro(
            "residual", &dyn::EquinoctialMeanState::residual,
            "The last mean's difference from the given: p's relative, f, g, h, k's absolute." );

    m.def(
        "coasting_state",
        []( const dyn::Model& model, const Tdb& t, const Vector6& mean, double mu, double true_longitude,
            const std::optional< lunorbit::Mat3d >& axes, double rtol, double atol, double tolerance,
            int max_iterations )
        {
            const auto options = mean_options( rtol, atol, tolerance, max_iterations );
            return in_axes(
                model, axes_or( model, t, axes ),
                [&]( const auto& f )
                {
                    return unwrap(
                        dyn::coasting_state(
                            f, t, lunorbit::Vec< double, 5 >{ mean.head< 5 >() }, true_longitude, mu, options ) );
                } );
        },
        "model"_a, "t"_a, "mean"_a, nb::kw_only(), "mu"_a, "true_longitude"_a = 0.0, "axes"_a = nb::none(),
        "rtol"_a = 1e-11, "atol"_a = 1e-11, "tolerance"_a = 1e-10, "max_iterations"_a = 20,
        nb::call_guard< nb::gil_scoped_release >(),
        "The osculating state at t whose coasting mean (coasting_mean) is the averaged state `mean` ( p, f, g, h, k, "
        "mass; the mass unused), at the osculating true longitude [rad] (Omega + omega + nu, in the frame): spec 0028 "
        "(28), by the fixed point on the osculating elements (about three digits an iteration). In the transfer's "
        "frame `axes` (None: equator_axes( model, t ))." );

    nb::class_< FlownTransfer >(
        m, "FlownTransfer",
        "The law flown in a model's dynamics (spec 0028 (29)): the end's epoch, osculating state (in the transfer's "
        "frame) and mass; at each revolution of the flight, its epoch (seconds from the start), the flight's mean "
        "elements and mass (n x 6, as an averaged state) and the averaged arc of the same law there (n x 6); the "
        "averaged arc's end; the integrator's steps and evaluations." )
        .def_ro( "end_epoch", &FlownTransfer::end_epoch )
        .def_ro( "end", &FlownTransfer::end )
        .def_ro( "end_mass", &FlownTransfer::end_mass )
        .def_ro( "times", &FlownTransfer::times )
        .def_ro( "means", &FlownTransfer::means )
        .def_ro( "designed", &FlownTransfer::designed )
        .def_ro( "designed_end", &FlownTransfer::designed_end )
        .def_ro( "steps", &FlownTransfer::steps )
        .def_ro( "evaluations", &FlownTransfer::evaluations )
        .def_ro( "on_time", &FlownTransfer::on_time )
        .def_ro( "switches", &FlownTransfer::switches )
        .def(
            "__repr__", []( const FlownTransfer& f )
            { return std::format( "FlownTransfer({} revolutions, {} steps)", f.times.size(), f.steps ); } );

    m.def(
        "fly_transfer",
        []( const dyn::Model& model, const Tdb& t0, const Vector6& x0, const pr::TransferSetup& setup,
            const Eigen::MatrixXd& nodes, double duration, const std::optional< lunorbit::Mat3d >& axes, double rtol,
            double atol, const std::optional< Eigen::VectorXd >& fractions, const std::optional< double >& until,
            const std::string& engine, double light_threshold )
        {
            const auto options = mean_options( rtol, atol, 1e-10, 1 );
            const auto law = nodes_of( nodes );
            const auto phi = fractions_of( fractions );
            if ( engine != "design" && engine != "engine" )
            {
                fail( std::format( "a flight's switch is 'design' or 'engine', not '{}'", engine ) );
            }
            const auto at = engine == "engine" ? pr::FlightSwitch::Engine : pr::FlightSwitch::Design;
            return convert(
                in_axes(
                    model, axes_or( model, t0, axes ),
                    [&]( const auto& f )
                    {
                        return unwrap(
                            pr::flown_transfer(
                                f, setup, law, duration, t0, lunorbit::Vec6d{ x0 }, options, phi, until.value_or( 0.0 ),
                                at, light_threshold ) );
                    } ),
                t0 );
        },
        "model"_a, "t0"_a, "x0"_a, "setup"_a, "nodes"_a, "duration"_a, nb::kw_only(), "axes"_a = nb::none(),
        "rtol"_a = 1e-11, "atol"_a = 1e-11, "fractions"_a = nb::none(), "until"_a = nb::none(), "switch"_a = "design",
        "light_threshold"_a = 0.5, nb::call_guard< nb::gil_scoped_release >(),
        "The law of `nodes` (K x 5, as collocated_transfer gives them) over the duration [s] flown in the model's "
        "dynamics from the osculating state x0 at t0 (spec 0028 (29)), in the transfer's frame `axes` (None: "
        "equator_axes( model, t0 )): the setup's thrust, exhaust velocity and starting mass, the thrust on throughout "
        "or switched by the design's switch (35) under the model's fraction or the free `fractions` (36), the "
        "direction from the osculating state (16), turned by the setup model's pointing error (41). The flight's mean "
        "elements at each revolution (27) against the averaged arc of the same law from setup.x0. `until` [s from t0]: "
        "the flight stopped there, inside the law (None: at its end). The model must cover the flight. `switch` (spec "
        "0041 2.3): 'design', the design's switch and with eclipses the thrust times the model's shadow factor, the "
        "mass the design's; 'engine', the engine on where the fraction's arcs about the nodes (spec 0030 (4)) and, "
        "with "
        "eclipses, the light at `light_threshold` or more allow it, exactly (the flight in pieces between the "
        "switches), "
        "its mass its own, `on_time` and `switches` its own (one fraction, no pointing error)." );

    nb::class_< FlownSamples >(
        m, "FlownSamples",
        "A law flown by many samples (fly_samples): each one's end state (N x 6, the transfer's frame), the design's "
        "mass there, the integrator's steps, why it failed (empty: it flew; its row NaN)." )
        .def_ro( "ends", &FlownSamples::ends )
        .def_ro( "masses", &FlownSamples::masses )
        .def_ro( "steps", &FlownSamples::steps )
        .def_ro( "failures", &FlownSamples::failures );

    m.def(
        "fly_samples",
        []( const dyn::Model& model, const Tdb& t0, const Eigen::MatrixXd& starts, const Eigen::VectorXd& masses,
            const pr::TransferSetup& setup, const Eigen::MatrixXd& nodes, double duration,
            const Eigen::MatrixXd& spacecraft, const std::optional< Eigen::VectorXd >& until,
            const std::optional< lunorbit::Mat3d >& axes, double rtol, double atol,
            const std::optional< Eigen::VectorXd >& fractions, unsigned threads, const std::string& device )
        {
            return fly_samples_on(
                model, t0, samples_of( starts, masses, spacecraft, until ), setup, nodes_of( nodes ), duration,
                axes_or( model, t0, axes ), mean_options( rtol, atol, 1e-10, 1 ), fractions_of( fractions ), threads,
                device );
        },
        "model"_a, "t0"_a, "starts"_a, "masses"_a, "setup"_a, "nodes"_a, "duration"_a, nb::kw_only(), "spacecraft"_a,
        "until"_a = nb::none(), "axes"_a = nb::none(), "rtol"_a = 1e-11, "atol"_a = 1e-11, "fractions"_a = nb::none(),
        "threads"_a = 0U, "device"_a = "cpu", nb::call_guard< nb::gil_scoped_release >(),
        "Spec 0031: the law of `nodes` over `duration` flown by many samples, each as fly_transfer flies it (the same "
        "bits): its osculating start (starts, N x 6, the transfer's frame) at t0, its mass (masses), its true "
        "spacecraft (spacecraft, N x 5: the thrust's and the exhaust velocity's scales on the setup model's, the "
        "pointing error R, T, N [rad] in place of the model's), its design's switch built from them from setup.x0's "
        "mean, cut at its `until` [s from t0; 0 or None: the law's end]. A sample a task over `threads` (0: the "
        "hardware's). `device`: 'cpu', each sample fly_transfer's flight; 'cpu-batch', the samples as one batch on "
        "the host's threads (the same bits); 'gpu', the batch on the CUDA device, a thread a sample (the host's to "
        "the rounding of the device's elementary functions; a build with CUDA, lunorbit.cuda). A sample that fails has "
        "its row NaN and its failure's text." );

    nb::class_< pr::HybridStep >(
        m, "HybridStep",
        "One solve of the hybrid transfer (spec 0028 (61)): the transfer's duration [s] and propellant [kg]; the "
        "flight's mean at the horizon's end less the averaged horizon's end (p [km], f, g, h, k, mass [kg]); its "
        "agreement (| dp | / p, | df | to | dk |, the largest); the SQP's iterations, converged and met." )
        .def_ro( "solve", &pr::HybridStep::solve )
        .def_ro( "duration", &pr::HybridStep::duration )
        .def_ro( "propellant", &pr::HybridStep::propellant )
        .def_prop_ro( "mismatch", []( const pr::HybridStep& h ) { return Vector6{ h.mismatch }; } )
        .def_ro( "agreement", &pr::HybridStep::agreement )
        .def_ro( "iterations", &pr::HybridStep::iterations )
        .def_ro( "converged", &pr::HybridStep::converged )
        .def_ro( "met", &pr::HybridStep::met );
    nb::class_< HybridTransfer >(
        m, "HybridTransfer",
        "The hybrid transfer (spec 0028 (60), (61)): design, the last solve's two phases (the horizon, then the rest, "
        "a PhasedTransfer); the start's mean (an averaged state); flight, the horizon's law flown in the model's "
        "dynamics (a FlownTransfer: its end the commanded horizon's osculating end); flown_end, that end's mean; bias, "
        "the horizon's averaged rate correction (p [km/s], f, g, h, k [1/s]); steps, each solve's; agreed, whether "
        "the averaged horizon ends where the flight does, to the tolerance." )
        .def_ro( "design", &HybridTransfer::design )
        .def_ro( "start", &HybridTransfer::start )
        .def_ro( "flight", &HybridTransfer::flight )
        .def_ro( "flown_end", &HybridTransfer::flown_end )
        .def_ro( "bias", &HybridTransfer::bias )
        .def_ro( "steps", &HybridTransfer::steps )
        .def_ro( "agreed", &HybridTransfer::agreed );

    m.def(
        "hybrid_transfer",
        []( const dyn::Model& model, const Tdb& t0, const Vector6& x0, const pr::TransferSetup& setup, double horizon,
            std::size_t horizon_nodes, std::size_t horizon_intervals, std::size_t intervals, unsigned threads,
            int corrections, double tolerance, const std::optional< lunorbit::Mat3d >& axes, double rtol, double atol,
            const std::optional< Eigen::MatrixXd >& guess_nodes, double guess_duration,
            const std::optional< Eigen::VectorXd >& guess_fractions )
        {
            const pr::HybridSetup s{ .transfer = setup,
                                     .epoch = t0,
                                     .x0 = lunorbit::Vec6d{ x0 },
                                     .horizon = horizon,
                                     .horizon_nodes = horizon_nodes,
                                     .horizon_intervals = horizon_intervals,
                                     .intervals = intervals,
                                     .threads = threads,
                                     .corrections = corrections,
                                     .tolerance = tolerance,
                                     .means = mean_options( rtol, atol, 1e-10, 1 ),
                                     .guess_nodes = guess_of( guess_nodes ),
                                     .guess_duration = guess_duration,
                                     .guess_fractions = fractions_of( guess_fractions ) };
            const auto r = in_axes(
                model, axes_or( model, t0, axes ),
                [&]( const auto& f ) { return unwrap( pr::hybrid_transfer( f, s ) ); } );
            return HybridTransfer{ .design = convert( r.design ),
                                   .start = r.start,
                                   .flight = convert( r.flight, t0 ),
                                   .flown_end = r.flown_end,
                                   .bias = r.bias,
                                   .steps = r.steps,
                                   .agreed = r.agreed };
        },
        "model"_a, "t0"_a, "x0"_a, "setup"_a, nb::kw_only(), "horizon"_a = 7.0 * 86400.0, "horizon_nodes"_a = 3,
        "horizon_intervals"_a = 8, "intervals"_a = 36, "threads"_a = 0U, "corrections"_a = 8, "tolerance"_a = 1e-7,
        "axes"_a = nb::none(), "rtol"_a = 1e-11, "atol"_a = 1e-11, "guess_nodes"_a = nb::none(),
        "guess_duration"_a = 0.0, "guess_fractions"_a = nb::none(), nb::call_guard< nb::gil_scoped_release >(),
        "The hybrid transfer by iteration (spec 0028 (60), (61), option 1): from the osculating state x0 at t0 (in "
        "the transfer's frame `axes`, None: equator_axes( model, t0 )), the averaged setup's transfer (its x0's mass "
        "the start's, its elements replaced by x0's mean) solved in two phases, the horizon [s] (its own nodes and "
        "mesh) then the rest (the setup's nodes, `intervals`); the horizon's law flown in the model's dynamics, its "
        "end's mean against the averaged horizon's end, the difference over the horizon added to the horizon's "
        "averaged rates, solved again until they agree (the largest of | dp | / p, | df | to | dk | within "
        "`tolerance`) or after `corrections` more solves. The fastest transfer, or the most final mass for the setup's "
        "given duration (its fraction form and bounds in each phase; spec 0028 revision 20). `guess_nodes` (the "
        "setup's K x 5) over `guess_duration` [s] with `guess_fractions`: the whole transfer's first guess (a previous "
        "plan's law, as collocated_transfer's warm start); None: Edelbaum's." );

    nb::class_< JointTransfer >(
        m, "JointTransfer",
        "The joint hybrid transfer (spec 0028 (62)): its SQP's converged, met, iterations and history; the duration "
        "[s] (the horizon's and the rest's) and the propellant [kg]; the horizon's law (K_H x 5 unit costates in time "
        "over the horizon) and its flight's osculating end, that end's mean (the rest's start); the rest (a "
        "CollocatedTransfer, its times from the horizon's end); first, option 1's result (its first guess)." )
        .def_ro( "converged", &JointTransfer::converged )
        .def_ro( "met", &JointTransfer::met )
        .def_ro( "iterations", &JointTransfer::iterations )
        .def_ro( "duration", &JointTransfer::duration )
        .def_ro( "propellant", &JointTransfer::propellant )
        .def_ro( "horizon_nodes", &JointTransfer::horizon_nodes )
        .def_ro( "horizon_end", &JointTransfer::horizon_end )
        .def_ro( "flown_end", &JointTransfer::flown_end )
        .def_ro( "rest", &JointTransfer::rest )
        .def_ro( "first", &JointTransfer::first )
        .def_ro( "history", &JointTransfer::history );

    m.def(
        "joint_transfer",
        []( const dyn::Model& model, const Tdb& t0, const Vector6& x0, const pr::TransferSetup& setup, double horizon,
            std::size_t horizon_nodes, std::size_t horizon_intervals, std::size_t intervals, unsigned threads,
            int corrections, double tolerance, double fixed_step, const std::optional< lunorbit::Mat3d >& axes,
            double rtol, double atol )
        {
            const pr::HybridSetup s{ .transfer = setup,
                                     .epoch = t0,
                                     .x0 = lunorbit::Vec6d{ x0 },
                                     .horizon = horizon,
                                     .horizon_nodes = horizon_nodes,
                                     .horizon_intervals = horizon_intervals,
                                     .intervals = intervals,
                                     .threads = threads,
                                     .corrections = corrections,
                                     .tolerance = tolerance,
                                     .means = mean_options( rtol, atol, 1e-10, 1 ),
                                     .fixed_step = fixed_step };
            const auto r = in_axes(
                model, axes_or( model, t0, axes ),
                [&]( const auto& f ) { return unwrap( pr::joint_transfer( f, s ) ); } );
            JointTransfer out{ .converged = r.sqp.converged,
                               .met = r.sqp.met,
                               .iterations = r.sqp.iterations,
                               .duration = r.duration,
                               .propellant = r.propellant,
                               .horizon_end = r.horizon_end,
                               .flown_end = r.flown_end,
                               .rest = convert( r.rest ),
                               .first = HybridTransfer{ .design = convert( r.first.design ),
                                                        .start = r.first.start,
                                                        .flight = convert( r.first.flight, t0 ),
                                                        .flown_end = r.first.flown_end,
                                                        .bias = r.first.bias,
                                                        .steps = r.first.steps,
                                                        .agreed = r.first.agreed },
                               .history = r.sqp.history };
            out.horizon_nodes.resize( static_cast< Eigen::Index >( r.horizon_nodes.size() ), 5 );
            for ( std::size_t n = 0; n < r.horizon_nodes.size(); ++n )
            {
                out.horizon_nodes.row( static_cast< Eigen::Index >( n ) ) = r.horizon_nodes[n].transpose();
            }
            out.rest.times.array() += horizon;
            return out;
        },
        "model"_a, "t0"_a, "x0"_a, "setup"_a, nb::kw_only(), "horizon"_a = 7.0 * 86400.0, "horizon_nodes"_a = 3,
        "horizon_intervals"_a = 8, "intervals"_a = 36, "threads"_a = 0U, "corrections"_a = 8, "tolerance"_a = 1e-7,
        "fixed_step"_a = 0.0, "axes"_a = nb::none(), "rtol"_a = 1e-11, "atol"_a = 1e-11,
        nb::call_guard< nb::gil_scoped_release >(),
        "The joint hybrid transfer (spec 0028 (62), option 2): hybrid_transfer's result (option 1) as the first guess "
        "of one problem whose horizon is the model's dynamics itself (the horizon's law flown from x0 on a fixed step, "
        "`fixed_step` [s], 0: 1/256 of the start's period), joined to the averaged rest by the mean elements (p, f, g, "
        "h, k and the mass; never the anomaly) within `tolerance`; the join's partials by duals and differences, the "
        "horizon's curvature by a damped BFGS block, the rest's exact." );

    nb::class_< FullShootingTransfer >(
        m, "FullShootingTransfer",
        "A transfer solved again in the full dynamics (spec 0030): the SQP's converged, met, stop, iterations and "
        "history; the duration [s] and the propellant [kg]; node, the angle the start's node moved by [rad] where it "
        "was free (states[0] is the start so turned); nodes, the law (K x 5 unit costates at s_j = j / ( K - 1 ) "
        "of the duration); times [s from the start], states (osculating, in the transfer's frame, km and km/s) and "
        "masses [kg] at the N + 1 segment ends; arrival, the last state's mean ( p [km], f, g, h, k ) and the mass; "
        "on_time [s] and switches, the engine's; rows and violations, each row's name and its violation over its "
        "tolerance at the answer (1 or less: met; the last stage's targets); values and derivatives, the evaluations "
        "of the rows (pass 1 alone) "
        "and of their partials (both passes), with their seconds." )
        .def_ro( "converged", &FullShootingTransfer::converged )
        .def_ro( "met", &FullShootingTransfer::met )
        .def_ro( "stop", &FullShootingTransfer::stop )
        .def_ro( "iterations", &FullShootingTransfer::iterations )
        .def_ro( "duration", &FullShootingTransfer::duration )
        .def_ro( "propellant", &FullShootingTransfer::propellant )
        .def_ro( "node", &FullShootingTransfer::node )
        .def_ro( "stages", &FullShootingTransfer::stages )
        .def_ro( "stage_iterations", &FullShootingTransfer::stage_iterations )
        .def_ro( "rows", &FullShootingTransfer::rows )
        .def_ro( "violations", &FullShootingTransfer::violations )
        .def_ro( "diagnosis", &FullShootingTransfer::diagnosis )
        .def_ro( "nodes", &FullShootingTransfer::nodes )
        .def_ro( "times", &FullShootingTransfer::times )
        .def_ro( "states", &FullShootingTransfer::states )
        .def_ro( "masses", &FullShootingTransfer::masses )
        .def_ro( "arrival", &FullShootingTransfer::arrival )
        .def_ro( "on_time", &FullShootingTransfer::on_time )
        .def_ro( "switches", &FullShootingTransfer::switches )
        .def_ro( "values", &FullShootingTransfer::values )
        .def_ro( "derivatives", &FullShootingTransfer::derivatives )
        .def_ro( "values_seconds", &FullShootingTransfer::values_seconds )
        .def_ro( "derivatives_seconds", &FullShootingTransfer::derivatives_seconds )
        .def_ro(
            "pass1_seconds", &FullShootingTransfer::pass1_seconds,
            "With a batch (device 'cpu-batch' or 'gpu'): the partials' pass 1 of every segment [s]" )
        .def_ro(
            "jacobian_seconds", &FullShootingTransfer::jacobian_seconds,
            "With a batch: the model's node Jacobians in the batch [s]" )
        .def_ro(
            "pass2_seconds", &FullShootingTransfer::pass2_seconds,
            "With a batch: the segments' pass 2 from them (the thrust's columns, the steps' solves, the pieces "
            "chained) [s]" )
        .def_ro(
            "nodes_evaluated", &FullShootingTransfer::nodes_evaluated,
            "With a batch: the node Jacobians the batch evaluated" )
        .def_ro(
            "kept_flights", &FullShootingTransfer::kept_flights,
            "The partials calls that took the values call's flights at their point (pass 1 not flown again)" )
        .def_ro( "history", &FullShootingTransfer::history );

    m.def(
        "full_shooting",
        []( const dyn::Model& model, const Tdb& t0, const Vector6& x0, const pr::TransferSetup& setup,
            const Eigen::MatrixXd& nodes, double duration, std::size_t segments, double segment, bool free_node,
            std::size_t stages, double stage_optimality, bool diagnosis, double tolerance, unsigned threads,
            const std::optional< lunorbit::Mat3d >& axes, double rtol, double atol, const std::string& update,
            std::size_t memory, int max_iterations, double optimality, const std::optional< nb::callable >& progress,
            const std::optional< double >& max_seconds, bool sliding_boundaries, bool feasible_stages,
            double arrival_margin, const std::string& device, bool keep_flights, double light_threshold )
        {
            pr::FullShootingSetup s = full_shooting_setup( t0, x0, setup, nodes, duration, update );
            s.light_threshold = light_threshold;
            s.sliding_boundaries = sliding_boundaries;
            s.feasible_stages = feasible_stages;
            s.arrival_margin = arrival_margin;
            s.keep_flights = keep_flights;
            s.segments = segments;
            s.segment = segment;
            s.free_node = free_node;
            s.stages = stages;
            s.stage_optimality = stage_optimality;
            s.diagnose = diagnosis;
            s.tolerance = tolerance;
            s.flight.state = dyn::Options{ .rtol = rtol, .atol = atol };
            s.threads = threads;
            s.memory = memory;
            const pr::SqpOptions options{ .max_iterations = max_iterations,
                                          .optimality = optimality,
                                          .max_seconds = time_limit( max_seconds ),
                                          .progress = reporter( progress ),
                                          .threads = static_cast< int >( threads ) };
            return full_shooting_on( model, axes_or( model, t0, axes ), s, options, device, threads );
        },
        "model"_a, "t0"_a, "x0"_a, "setup"_a, "nodes"_a, "duration"_a, nb::kw_only(), "segments"_a = 0,
        "segment"_a = 86400.0, "free_node"_a = false, "stages"_a = 1, "stage_optimality"_a = 1e-3,
        "diagnosis"_a = false, "tolerance"_a = 1e-8, "threads"_a = 0U, "axes"_a = nb::none(), "rtol"_a = 1e-12,
        "atol"_a = 1e-12, "update"_a = "limited_bfgs", "memory"_a = 6, "max_iterations"_a = 200, "optimality"_a = 1e-6,
        "progress"_a = nb::none(), "max_seconds"_a = nb::none(), "sliding_boundaries"_a = false,
        "feasible_stages"_a = true, "arrival_margin"_a = 0.05, "device"_a = "cpu", "keep_flights"_a = true,
        "light_threshold"_a = 0.5, nb::call_guard< nb::gil_scoped_release >(),
        "A transfer solved again in the model's full dynamics by multiple shooting (spec 0030): from the osculating "
        "state x0 at t0 (in the transfer's frame `axes`, None: equator_axes( model, t0 )) to the averaged setup's "
        "target at the coasting mean of the last state, the fastest; the setup's engine, fraction (the arcs at the "
        "nodes, exact: the engine on where the argument of latitude is within the fraction's half-width of a node), "
        "eclipses (spec 0041: the engine off where the model's shadow factor is below `light_threshold`, exact; the "
        "model must have the body's shadow, a radiation pressure term with occulters) and x0's mass; `nodes` (K x 5) "
        "over `duration` [s], the first guess's law (collocated_transfer's), flown "
        "from x0 for the first guess's states. `segments` (0: of `segment` seconds each at the first guess's "
        "duration), their inner boundaries epochs fixed at the first guess's and the last the transfer's end "
        "(`sliding_boundaries`: each at its share of the duration, the form before 0.49.0, for comparison); the "
        "unknowns the law's nodes, the duration and each segment end's equinoctial "
        "elements and mass; the defects within `tolerance` (p and the mass in the start's). `free_node`: the start's "
        "node free (the whole transfer turned about the pole by an unknown angle, x0 with it; the target's node must "
        "be given). `stages`: the target approached in that many steps from where the first guess arrives, each "
        "solved from the one before (a first guess far from the target in the model's dynamics: a real gravity "
        "field's eccentricity and node against an averaged J2's); the result's stages are those solved, "
        "stage_iterations each one's and then the optimisation's: every stage is solved for its target alone, "
        "without the objective, and the fastest transfer is sought from the last one's answer, so that the result "
        "meets the target whether that converges or not (`feasible_stages` False: each stage the fastest transfer to "
        "its target, the stages before the last to `stage_optimality`); between the stages "
        "and before the first the arrival is kept inside a thrust arc, `arrival_margin` of an arc from its edges (0: "
        "left where it is), and out of the shadow with eclipses, since in a coast the duration moves nothing. "
        "`diagnosis`: what holds the "
        "last stage back at its answer (an SqpDiagnosis, as collocated_transfer's). The flights at `rtol`, "
        "`atol`, the segments over `threads` (0: the hardware's). `update`: the quasi-Newton update of the Hessian, "
        "'rank_one' (each function's own), 'limited_bfgs' (`memory` pairs) or 'damped_bfgs' (dense, to 1000 "
        "unknowns). `progress`, `max_seconds`: as collocated_transfer's. The model's own mass (its drag's and "
        "radiation pressure's) stays its parameter's. `device`: where the partials' pass 2 takes the model's node "
        "Jacobians: 'cpu' (each segment's two passes on a thread), 'gpu' (a CUDA build: every segment's pass 1 on "
        "the threads, the model's Jacobians at all their nodes on the device in one call, each segment's pass 2 "
        "from them on the threads; the same partials to the rounding), 'cpu-batch' (that form with the host's "
        "threads in the device's place, the same bits as 'cpu', for comparison); the parts' times in the result. "
        "`keep_flights`: the values call's flights kept for the partials at the same point, where the solver asks "
        "for them (pass 1 once a point, the same partials; a long raise some 125 MB), kept_flights in the result. "
        "Not converged is not an error: check converged, met and stop." );
}

} // namespace
} // namespace lunorbit_unity_id

void bind_transfers( nb::module_& m )
{
    lunorbit_unity_id::bind_transfers( m );
}

} // namespace lunorbit_python
