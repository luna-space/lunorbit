// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Two-pass sensitivities (ADR-0026; spec 0009), tier H. Pass 1 propagates the state in double with dense output.
// Pass 2 splits the pass-1 steps into segments and integrates, on each segment independently and in parallel,
// the tangent Y = d x / d( x0, p ) from [ I | 0 ]:
//
//   Y' = A( t ) Y + [ 0 | B( t ) ],   A = d f / d x,  B = d f / d p,  along the stored x( t )       (eqs. (1), (2))
//
// The right-hand side is the model itself, evaluated with duals whose values come from the pass-1 dense output
// and whose derivative rows are Y (and the parameters seeded on their columns), so A Y + B needs no separate
// Jacobian code. The segment matrices compose in segment order (eq. (3)), independent of the thread count:
//
//   Phi( t_k+1, t0 ) = Phi_k Phi( t_k, t0 ),   Psi( t_k+1, t0 ) = Phi_k Psi( t_k, t0 ) + Psi_k
//
// Two pass-2 methods: Lobatto IIIA collocation on the pass-1 steps (the default; lobatto.hpp, eqs. (5)-(8)),
// with the Jacobians only at the nodes and every step independent, or DOP853 on the tangent per segment, with its
// own step control. The staggered form (propagate_staggered) runs the Lobatto steps as pass-1 steps complete,
// without a stored trajectory, and gives the same end values bitwise. With a node-Jacobian batch
// (TwoPassOptions::batch: host threads or a GPU), the Lobatto pass 2 is streamed: pass 1 hands the nodes of completed
// steps to a driver thread in chunks, which evaluates them in the batch, solves the steps and composes them while
// pass 1 continues (spec 0009, "Streamed pass 2").
//
// The result is the derivative of the flow to the pass-2 accuracy, not the derivative of the discrete map that
// co-propagation gives (ADR-0026 item 7).
#include <algorithm>
#include <array>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <expected>
#include <format>
#include <mutex>
#include <optional>
#include <span>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/jacobian_batch.hpp"
#include "lunorbit/dynamics/host/lobatto.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/integration.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

enum class TwoPassMethod : std::uint8_t
{
    Lobatto, // Lobatto IIIA collocation on the pass-1 steps (eqs. (5)-(8))
    Dop853,  // DOP853 on the tangent per segment, with its own tolerance (eq. (1))
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct TwoPassOptions
{
    Options state{}; // pass 1: the trajectory
    TwoPassMethod method{ TwoPassMethod::Lobatto };
    std::size_t nodes{ 6 }; // Lobatto: nodes per step, 2 to max_lobatto_nodes
    double rtol{ 1e-12 };   // Dop853: the tangent's tolerances
    double atol{ 1e-12 };
    std::size_t segments{ 0 }; // Dop853: 0 for 4 per thread (at most one per pass-1 step)
    std::size_t threads{ 0 };  // 0: std::thread::hardware_concurrency(); not used with a batch
    // Lobatto: the node Jacobians from this batch, streamed from pass 1 in chunks of batch_steps pass-1 steps
    // (0: one chunk after pass 1); the batch must be made for the arc's model and outlive the call.
    NodeJacobianBatch* batch{ nullptr };
    std::size_t batch_steps{ 256 };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::two_pass_impl
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
using Nominal = Trajectory< double, 6, time_frames::TimeScale::TDB >;

// Y' = derivative part of f along the stored trajectory; Y is 6 x C, column-major in a vector of 6 C.
template< std::size_t C >
struct Tangent
{
    using Error = ModelError;
    using Local = math::Dual< double, math::Static< C > >;
    static constexpr int size = 6 * static_cast< int >( C );

    const ModelDynamics< Local >* f{ nullptr };
    const Nominal* nominal{ nullptr };

    [[nodiscard]] Expected< Vec< double, size >, ModelError > operator()(
        const Tdb& t_ref, double dt, const Vec< double, size >& y ) const noexcept
    {
        const auto offset = time_frames::Duration::nearest( dt );
        const auto x = offset ? nominal->state( t_ref + *offset ) : std::expected< Vec6d, lunorbit::Error >{};
        if ( !offset || !x )
        {
            return Unexpected{ ModelError{ .kind = ModelErrorKind::OutOfSpan } };
        }
        Vec< Local, 6 > xd;
        for ( int i = 0; i < 6; ++i )
        {
            xd[i] = Local{ ( *x )[i] };
            for ( std::size_t c = 0; c < C; ++c )
            {
                xd[i].d[c] = y[static_cast< Eigen::Index >( c ) * 6 + i];
            }
        }
        const auto dx = ( *f )( t_ref, dt, xd );
        if ( !dx )
        {
            return Unexpected{ dx.error() };
        }
        Vec< double, size > out;
        for ( int i = 0; i < 6; ++i )
        {
            for ( std::size_t c = 0; c < C; ++c )
            {
                out[static_cast< Eigen::Index >( c ) * 6 + i] = ( *dx )[i].d[c];
            }
        }
        return out;
    }

    // The shadow contacts at the nominal state (spec 0014): the tangent equation has a kink there too, so its
    // integration ends steps at them, as pass 1 does.
    using Mode = ContactMode;
    static constexpr std::size_t switch_count = max_contacts;
    static constexpr bool continuous_switches = true;

    [[nodiscard]] Expected< Vec< double, size >, ModelError > operator()(
        const Tdb& t_ref, double dt, const Vec< double, size >& y, const Mode& /*mode*/ ) const noexcept
    {
        return ( *this )( t_ref, dt, y );
    }

    [[nodiscard]] bool has_contacts() const noexcept { return f->has_contacts(); }

    [[nodiscard]] Expected< std::array< double, switch_count >, ModelError > switching(
        const Tdb& t_ref, double dt, const Vec< double, size >& /*y*/ ) const noexcept
    {
        const auto offset = time_frames::Duration::nearest( dt );
        const auto x = offset ? nominal->state( t_ref + *offset ) : std::expected< Vec6d, lunorbit::Error >{};
        if ( !offset || !x )
        {
            return Unexpected{ ModelError{ .kind = ModelErrorKind::OutOfSpan } };
        }
        return contact_values( f->model, t_ref, dt, Vec3d{ x->head< 3 >() } );
    }

    [[nodiscard]] static Mode next_mode( const Mode& m, std::size_t /*j*/, bool /*rising*/ ) noexcept { return m; }
};

} // namespace detail::two_pass_impl

// A two-pass arc: the pass-1 trajectory and, per segment, the pass-2 tangent and the composed derivatives at the
// segment's start.
template< std::size_t C >
struct TwoPassRun
{
    using Tangent = detail::two_pass_impl::Tangent< C >;
    std::vector< Trajectory< double, Tangent::size, time_frames::TimeScale::TDB > > segments;
    std::vector< Eigen::Matrix< double, 6, Eigen::Dynamic > > start; // [ Phi | Psi ]( t_k, t0 ), 6 x ( 6 + K )
};

// A Lobatto two-pass arc: per pass-1 step, the composed derivatives at its start and the node derivatives K_j
// (eq. (7)); the last start is the arc end.
template< std::size_t C >
struct LobattoRun
{
    LobattoTableau tableau;
    std::vector< StepTangent< C > > start; // [ Phi | Psi ]( t_k, t0 ), steps + 1
    std::vector< StepTangent< C > > k;     // K_j of step i at i * nodes + j
};

struct TwoPassArc
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    using Run = std::variant<
        LobattoRun< local_capacities[0] >, LobattoRun< local_capacities[1] >, LobattoRun< local_capacities[2] >,
        LobattoRun< local_capacities[3] >, TwoPassRun< local_capacities[0] >, TwoPassRun< local_capacities[1] >,
        TwoPassRun< local_capacities[2] >, TwoPassRun< local_capacities[3] > >;

    detail::two_pass_impl::Nominal nominal; // pass 1
    std::vector< double > p_value;
    Vec6d f0{ Vec6d::Zero() }; // f( t0, x0 ), for chi = -Phi f0
    Run run;

    // Pass-2 segments: the pass-1 steps for Lobatto.
    [[nodiscard]] std::size_t segment_count() const
    {
        return std::visit(
            []< class R >( const R& r ) -> std::size_t
            {
                if constexpr ( requires { r.segments; } )
                {
                    return r.segments.size();
                }
                else
                {
                    return r.start.size() - 1;
                }
            },
            run );
    }

    // x, Phi, Psi and chi = -Phi f( t0, x0 ) at t (t0 <= t <= the arc end).
    [[nodiscard]] std::expected< LocalDerivatives, Error > local( const Tdb& t ) const
    {
        return std::visit( [&]( const auto& r ) { return local( r, t ); }, run );
    }

private:
    [[nodiscard]] LocalDerivatives derivatives(
        const Vec6d& x, const Eigen::Matrix< double, 6, Eigen::Dynamic >& all ) const
    {
        const auto n = static_cast< Eigen::Index >( 6 + p_value.size() );
        LocalDerivatives out{ .x = x };
        out.all = all.leftCols( n );
        out.phi = out.all.leftCols< 6 >();
        out.psi = out.all.rightCols( n - 6 );
        out.chi = -out.phi * f0;
        return out;
    }

    template< std::size_t C >
    [[nodiscard]] std::expected< LocalDerivatives, Error > local( const LobattoRun< C >& r, const Tdb& t ) const
    {
        const auto x = nominal.state( t );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        const auto& segments = nominal.segments;
        if ( t == nominal.end.t )
        {
            return derivatives( *x, r.start.back() );
        }
        // The step that contains t, as Trajectory::state: the first that ends after t.
        const bool fwd = nominal.forward();
        const auto it = std::ranges::partition_point(
            segments, [&]( const auto& s ) { return fwd ? !( t < s.end() ) : !( s.end() < t ); } );
        const auto i = static_cast< std::size_t >( it - segments.begin() );
        if ( t == it->t )
        {
            return derivatives( *x, r.start[i] );
        }
        const double tau = ( t - it->t ).to_seconds() / it->h;
        const std::size_t s = r.tableau.nodes;
        const StepTangent< C > y = lobatto_dense< C >( r.tableau, it->h, std::span{ r.k }.subspan( i * s, s ), tau );
        return derivatives( *x, compose_step< C >( y, r.start[i] ) );
    }

    template< std::size_t C >
    [[nodiscard]] std::expected< LocalDerivatives, Error > local( const TwoPassRun< C >& r, const Tdb& t ) const
    {
        const auto x = nominal.state( t );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        // The segment that contains t: the last that starts at or before it.
        std::size_t k = 0;
        while ( k + 1 < r.segments.size() && !( t < r.segments[k + 1].start ) )
        {
            ++k;
        }
        const auto y = r.segments[k].state( t );
        if ( !y )
        {
            return std::unexpected{ y.error() };
        }
        const auto n = static_cast< Eigen::Index >( 6 + p_value.size() );
        const Eigen::Map< const Eigen::Matrix< double, 6, static_cast< int >( C ) > > yk( y->data() );
        const Eigen::Matrix< double, 6, Eigen::Dynamic >& lk = r.start[k];
        LocalDerivatives out{ .x = *x };
        out.all = Eigen::Matrix< double, 6, Eigen::Dynamic >( 6, n );
        out.all.leftCols< 6 >() = yk.template leftCols< 6 >() * lk.leftCols< 6 >();
        out.all.rightCols( n - 6 ) = yk.template leftCols< 6 >() * lk.rightCols( n - 6 ) + yk.middleCols( 6, n - 6 );
        out.phi = out.all.leftCols< 6 >();
        out.psi = out.all.rightCols( n - 6 );
        out.chi = -out.phi * f0;
        return out;
    }
};

namespace detail::two_pass_impl
{

// Pass 2 for capacity C: the segments' tangents in parallel, then the composition in order.
template< std::size_t C >
std::expected< TwoPassRun< C >, Error > pass2(
    const Model& model, std::span< const double > p, const Nominal& nominal, const TwoPassOptions& options )
{
    using Local = Tangent< C >::Local;
    constexpr int size = Tangent< C >::size;
    const std::size_t k = p.size();
    std::vector< Local > p_local;
    p_local.reserve( k );
    for ( std::size_t j = 0; j < k; ++j )
    {
        p_local.push_back( Local::variable( p[j], 6 + j ) );
    }
    const auto f = model.dynamics( std::span< const Local >{ p_local } );
    if ( !f )
    {
        return std::unexpected{ f.error() };
    }

    const std::size_t steps = nominal.segments.size();
    const std::size_t threads =
        options.threads != 0 ? options.threads : std::max( 1U, std::thread::hardware_concurrency() );
    const std::size_t count =
        std::clamp< std::size_t >( options.segments != 0 ? options.segments : 4 * threads, 1, steps );
    // Segment s covers pass-1 steps [ first[s], first[s + 1] ).
    std::vector< std::size_t > first( count + 1 );
    for ( std::size_t s = 0; s <= count; ++s )
    {
        first[s] = s * steps / count;
    }

    TwoPassRun< C > run;
    run.segments.resize( count );
    std::vector< Error > errors( count );
    std::vector< std::uint8_t > failed( count, 0 ); // not vector< bool >: threads write different elements
    const Tangent< C > tangent{ .f = &*f, .nominal = &nominal };
    const Dop853Settings settings{ .rtol = options.rtol, .atol = options.atol, .max_steps = options.state.max_steps };
    Vec< double, size > identity = Vec< double, size >::Zero();
    for ( int i = 0; i < 6; ++i )
    {
        identity[i * 6 + i] = 1.0;
    }
    const auto work = [&]( std::size_t worker )
    {
        for ( std::size_t s = worker; s < count; s += threads )
        {
            const Tdb a = nominal.segments[first[s]].t;
            const Tdb b = nominal.segments[first[s + 1] - 1].end();
            auto y = propagate( tangent, settings, a, identity, b );
            if ( !y )
            {
                failed[s] = 1;
                errors[s] = y.error();
                continue;
            }
            run.segments[s] = std::move( *y );
        }
    };
    {
        std::vector< std::jthread > pool;
        for ( std::size_t w = 1; w < std::min( threads, count ); ++w )
        {
            pool.emplace_back( work, w );
        }
        work( 0 );
    }
    for ( std::size_t s = 0; s < count; ++s )
    {
        if ( failed[s] != 0 )
        {
            return std::unexpected{ errors[s] };
        }
    }

    // Composition in segment order (eq. (3)).
    const auto n = static_cast< Eigen::Index >( 6 + k );
    Eigen::Matrix< double, 6, Eigen::Dynamic > l = Eigen::Matrix< double, 6, Eigen::Dynamic >::Zero( 6, n );
    l.leftCols< 6 >().setIdentity();
    run.start.reserve( count );
    for ( std::size_t s = 0; s < count; ++s )
    {
        run.start.push_back( l );
        const Vec< double, size >& end = run.segments[s].end.x;
        const Eigen::Map< const Eigen::Matrix< double, 6, static_cast< int >( C ) > > ys( end.data() );
        Eigen::Matrix< double, 6, Eigen::Dynamic > next( 6, n );
        next.leftCols< 6 >() = ys.template leftCols< 6 >() * l.leftCols< 6 >();
        next.rightCols( n - 6 ) = ys.template leftCols< 6 >() * l.rightCols( n - 6 ) + ys.middleCols( 6, n - 6 );
        l = next;
    }
    return run;
}

inline constexpr std::size_t lobatto_chunk = 32; // pass-1 steps per task (results do not depend on it)

// The Lobatto steps first .. last - 1 of one chunk (see lobatto_steps).
template< std::size_t C, class DynamicsOf, class Restart >
std::expected< void, Error > lobatto_chunk_steps(
    const LobattoTableau& tableau, std::span< const Dop853Segment< double, 6, time_frames::TimeScale::TDB > > segments,
    const Vec6d& x_last, const DynamicsOf& dynamics_of, const Restart& restart, std::size_t first, std::size_t last,
    std::vector< StepTangent< C > >& y, std::vector< StepTangent< C > >& k )
{
    const std::size_t s = tableau.nodes;
    NodeJacobian< C > jacobian = NodeJacobian< C >::Zero();
    for ( std::size_t i = first; i < last; ++i )
    {
        const auto& f = dynamics_of( i );
        using E = std::remove_cvref_t< decltype( f ) >::Error;
        if ( i == first || restart( i ) )
        {
            const auto j0 = node_jacobian< C >( f, segments[i].t, 0.0, segments[i].r[0] );
            if ( !j0 )
            {
                return std::unexpected{ to_error(
                    IntegrationError< E >{ IntegrationStatus::DynamicsFailed, j0.error() } ) };
            }
            jacobian = *j0;
        }
        const Vec6d& x_end = i + 1 < segments.size() ? segments[i + 1].r[0] : x_last;
        LobattoStep< C > step;
        const auto e = lobatto_step< C >( tableau, f, segments[i], x_end, jacobian, step );
        if ( e.status != IntegrationStatus::Ok )
        {
            return std::unexpected{ to_error( e ) };
        }
        y[i] = step.y;
        std::copy_n( step.k.begin(), s, k.begin() + static_cast< std::ptrdiff_t >( i * s ) );
        jacobian = step.end_jacobian;
    }
    return {};
}

// Lobatto pass 2 on every pass-1 step (eqs. (5)-(7)), in chunks of lobatto_chunk steps on `threads` workers: step
// i with the dynamics dynamics_of( i ); its start Jacobian is carried from step i - 1 within a chunk unless
// restart( i ) (a switch at its start). y[i] = Y_i( t_i + h ), and K_j of step i at k[i s + j]. A Jacobian
// carried or evaluated again is the same, so results do not depend on the chunking or the thread count.
template< std::size_t C, class DynamicsOf, class Restart >
std::expected< void, Error > lobatto_steps(
    const LobattoTableau& tableau, std::span< const Dop853Segment< double, 6, time_frames::TimeScale::TDB > > segments,
    const Vec6d& x_last, const DynamicsOf& dynamics_of, const Restart& restart, std::size_t threads,
    std::vector< StepTangent< C > >& y, std::vector< StepTangent< C > >& k )
{
    const std::size_t steps = segments.size();
    const std::size_t chunks = ( steps + lobatto_chunk - 1 ) / lobatto_chunk;
    std::vector< std::expected< void, Error > > results( chunks );
    const auto work = [&]( std::size_t worker )
    {
        for ( std::size_t ch = worker; ch < chunks; ch += threads )
        {
            const std::size_t first = ch * lobatto_chunk;
            results[ch] = lobatto_chunk_steps< C >(
                tableau, segments, x_last, dynamics_of, restart, first, std::min( steps, first + lobatto_chunk ), y,
                k );
        }
    };
    {
        std::vector< std::jthread > pool;
        for ( std::size_t w = 1; w < std::min( threads, chunks ); ++w )
        {
            pool.emplace_back( work, w );
        }
        work( 0 );
    }
    for ( const auto& r : results )
    {
        if ( !r )
        {
            return r;
        }
    }
    return {};
}

// Lobatto pass 2 for capacity C: every step independent (lobatto_steps), then the composition in step order
// (eq. (8)).
template< std::size_t C >
std::expected< LobattoRun< C >, Error > pass2_lobatto(
    const Model& model, std::span< const double > p, const Nominal& nominal, const TwoPassOptions& options )
{
    using Local = math::Dual< double, math::Static< C > >;
    auto tableau = lobatto_tableau( options.nodes );
    if ( !tableau )
    {
        return std::unexpected{ tableau.error() };
    }
    std::vector< Local > p_local;
    p_local.reserve( p.size() );
    for ( std::size_t j = 0; j < p.size(); ++j )
    {
        p_local.push_back( Local::variable( p[j], 6 + j ) );
    }
    const auto f = model.dynamics( std::span< const Local >{ p_local } );
    if ( !f )
    {
        return std::unexpected{ f.error() };
    }

    const std::size_t steps = nominal.segments.size();
    const std::size_t threads =
        options.threads != 0 ? options.threads : std::max( 1U, std::thread::hardware_concurrency() );
    LobattoRun< C > run{ .tableau = *tableau,
                         .start = {},
                         .k = std::vector< StepTangent< C > >( steps * tableau->nodes ) };
    std::vector< StepTangent< C > > y( steps );
    const auto done = lobatto_steps< C >(
        run.tableau, std::span{ nominal.segments }, nominal.end.x,
        [&]( std::size_t /*i*/ ) -> const ModelDynamics< Local >& { return *f; },
        []( std::size_t /*i*/ ) { return false; }, threads, y, run.k );
    if ( !done )
    {
        return std::unexpected{ done.error() };
    }
    run.start.reserve( steps + 1 );
    StepTangent< C > l = StepTangent< C >::Identity();
    for ( std::size_t i = 0; i < steps; ++i )
    {
        run.start.push_back( l );
        l = compose_step< C >( y[i], l );
    }
    run.start.push_back( l );
    return run;
}

// Calls body.template operator()< C >() with the smallest local capacity C >= n.
template< class Body >
auto with_capacity( std::size_t n, const Body& body )
{
    if ( n <= local_capacities[0] )
    {
        return body.template operator()< local_capacities[0] >();
    }
    if ( n <= local_capacities[1] )
    {
        return body.template operator()< local_capacities[1] >();
    }
    if ( n <= local_capacities[2] )
    {
        return body.template operator()< local_capacities[2] >();
    }
    return body.template operator()< local_capacities[3] >();
}

inline std::expected< void, Error > check_parameters( const Model& model, std::span< const double > p )
{
    if ( p.size() != model.parameters().size() || p.size() > max_arc_parameters )
    {
        return std::unexpected{ Error{ .component = "dynamics.two_pass",
                                       .message = std::format(
                                           "{} parameter values for {} parameters (at most {})", p.size(),
                                           model.parameters().size(), max_arc_parameters ) } };
    }
    return {};
}

inline Dop853Settings pass1_settings( const Options& o )
{
    return Dop853Settings{
        .rtol = o.rtol, .atol = o.atol, .h_max = o.h_max, .h_initial = o.h_initial, .max_steps = o.max_steps
    };
}

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Completed pass-1 steps handed to the batch driver: their nodes, laid out as in the GPU batch (the first step's
// start, then nodes 1 .. s - 1 of every step, so step q of the chunk owns nodes [ q ( s - 1 ), q ( s - 1 ) + s )),
// and their lengths.
struct NodeChunk
{
    std::vector< NodeJacobianBatch::Node > nodes{};
    std::vector< double > h{};
};
// NOLINTEND(readability-redundant-member-init)

// Chunks from pass 1 (one producer) to the driver (one consumer), in step order.
class ChunkQueue
{
public:
    void push( NodeChunk chunk )
    {
        {
            const std::scoped_lock lock{ mutex_ };
            chunks_.push_back( std::move( chunk ) );
        }
        ready_.notify_one();
    }

    // No more chunks; with `discard`, the waiting ones are dropped (pass 1 failed).
    void close( bool discard = false )
    {
        {
            const std::scoped_lock lock{ mutex_ };
            closed_ = true;
            if ( discard )
            {
                chunks_.clear();
            }
        }
        ready_.notify_one();
    }

    // The next chunk; nothing once the queue is closed and empty.
    std::optional< NodeChunk > pop()
    {
        std::unique_lock lock{ mutex_ };
        ready_.wait( lock, [&] { return closed_ || !chunks_.empty(); } );
        if ( chunks_.empty() )
        {
            return std::nullopt;
        }
        NodeChunk c = std::move( chunks_.front() );
        chunks_.pop_front();
        return c;
    }

private:
    std::mutex mutex_;
    std::condition_variable ready_;
    std::deque< NodeChunk > chunks_;
    bool closed_{ false };
};

// The driver of the streamed pass 2: per chunk, the batch's Jacobians, then the Lobatto solves (eq. (6)) and the
// composition (eq. (8)) in step order. The solves and the composition are those of pass2_lobatto, and a step's
// start Jacobian evaluated again at a chunk boundary is the same value, so the result is pass2_lobatto's bitwise
// whenever the batch's Jacobians are the host's.
template< std::size_t C >
std::expected< void, Error > drive_batches(
    ChunkQueue& queue, NodeJacobianBatch& batch, std::span< const double > p, LobattoRun< C >& run )
{
    const std::size_t s = run.tableau.nodes;
    StepTangent< C > l = StepTangent< C >::Identity();
    std::vector< NodeJacobian< C > > jac;
    std::expected< void, Error > result{};
    while ( auto chunk = queue.pop() )
    {
        if ( !result )
        {
            continue; // drain after a failure
        }
        jac.resize( chunk->nodes.size() );
        if ( const auto e = batch.evaluate( p, chunk->nodes, std::span< NodeJacobian< C > >{ jac } ); !e )
        {
            result = e;
            continue;
        }
        for ( std::size_t q = 0; q < chunk->h.size(); ++q )
        {
            LobattoStep< C > step;
            const auto nodes = std::span< const NodeJacobian< C > >{ jac }.subspan( q * ( s - 1 ), s );
            if ( !lobatto_solve< C >( run.tableau, chunk->h[q], nodes, step ) )
            {
                result = std::unexpected{ to_error(
                    IntegrationError< ModelError >{ .status = IntegrationStatus::SingularCollocation,
                                                    .dynamics = ModelError{} } ) };
                break;
            }
            run.start.push_back( l );
            run.k.insert( run.k.end(), step.k.begin(), step.k.begin() + static_cast< std::ptrdiff_t >( s ) );
            l = compose_step< C >( step.y, l );
        }
    }
    if ( result )
    {
        run.start.push_back( l );
    }
    return result;
}

// The streamed form of propagate_two_pass with the Lobatto method (spec 0009, "Streamed pass 2"): pass 1 as in
// propagate (the same calls, so the same trajectory bitwise) on this thread, pass 2 on a driver thread fed with
// chunks of options.batch_steps completed steps.
template< std::size_t C >
std::expected< void, Error > two_pass_streamed(
    const ModelDynamics< double >& f, const Tdb& t0, const Vec6d& x0, std::span< const double > p, const Tdb& t1,
    const TwoPassOptions& options, const LobattoTableau& tableau, TwoPassArc& arc )
{
    using Segment = Dop853Segment< double, 6, time_frames::TimeScale::TDB >;
    const std::size_t s = tableau.nodes;
    LobattoRun< C > run{ .tableau = tableau, .start = {}, .k = {} };
    run.start.reserve( options.state.reserve + 1 );
    run.k.reserve( options.state.reserve * s );
    Nominal& nominal = arc.nominal;
    nominal.start = t0;
    nominal.segments.reserve( options.state.reserve );
    ChunkQueue queue;
    std::expected< void, Error > driven{};
    std::expected< void, Error > pass1{};
    {
        const std::jthread driver{ [&] { driven = drive_batches< C >( queue, *options.batch, p, run ); } };
        NodeChunk chunk;
        // Step i is complete once its end state (the next step's initial value) is known.
        const auto complete = [&]( std::size_t i, const Vec6d& x_end )
        {
            const Segment& segment = nominal.segments[i];
            for ( std::size_t j = chunk.h.empty() ? 0 : 1; j < s; ++j )
            {
                chunk.nodes.push_back( lobatto_node( tableau, segment, x_end, j ) );
            }
            chunk.h.push_back( segment.h );
            if ( chunk.h.size() == options.batch_steps )
            {
                queue.push( std::exchange( chunk, NodeChunk{} ) );
            }
        };
        const Dop853Settings settings = pass1_settings( options.state );
        const auto start = dop853_start( f, settings, t0, x0, t1, 0.0 );
        if ( start )
        {
            Dop853Workspace< double, 6 > ws{};
            const auto end = dop853_integrate_contacts(
                f, settings, t1, *start, ws,
                [&]( const Segment& segment )
                {
                    if ( !nominal.segments.empty() )
                    {
                        complete( nominal.segments.size() - 1, segment.r[0] );
                    }
                    nominal.segments.push_back( segment );
                } );
            if ( end )
            {
                nominal.end = *end;
                if ( !nominal.segments.empty() )
                {
                    complete( nominal.segments.size() - 1, end->x );
                }
                if ( !chunk.h.empty() )
                {
                    queue.push( std::move( chunk ) );
                }
            }
            else
            {
                pass1 = std::unexpected{ to_error( end.error() ) };
            }
        }
        else
        {
            pass1 = std::unexpected{ to_error( start.error() ) };
        }
        queue.close( !pass1 );
    }
    if ( !pass1 )
    {
        return pass1;
    }
    if ( nominal.segments.empty() )
    {
        return std::unexpected{ Error{ .component = "dynamics.two_pass", .message = "the arc has no steps" } };
    }
    if ( !driven )
    {
        return driven;
    }
    arc.run = std::move( run );
    return {};
}

inline std::expected< void, Error > check_batch( const Model& model, const TwoPassOptions& options )
{
    if ( options.method != TwoPassMethod::Lobatto )
    {
        return std::unexpected{ Error{ .component = "dynamics.two_pass",
                                       .message = "a node-Jacobian batch needs the Lobatto method" } };
    }
    if ( &options.batch->model() != &model )
    {
        return std::unexpected{ Error{ .component = "dynamics.two_pass",
                                       .message = "the node-Jacobian batch was made for another model" } };
    }
    return {};
}

} // namespace detail::two_pass_impl

// Propagates x0 from t0 to t1 on the model with parameter values p (index order; empty: none) and computes the
// derivatives with respect to x0 and p in two passes (ADR-0026).
[[nodiscard]] std::expected< TwoPassArc, Error > propagate_two_pass(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0, const Vec6d& x0,
    std::span< const double > p, const time_frames::Epoch< time_frames::TimeScale::TDB >& t1,
    const TwoPassOptions& options = {} );

// The mass parameter's value in time along a piece of a flight (ModelDynamics::mass_in_time with an external rate,
// spec 0032 section 6.4): the parameter's value is the mass at `start`, `rate` its rate [kg/s].
struct ParameterMassLine
{
    time_frames::Epoch< time_frames::TimeScale::TDB > start;
    double rate{ 0.0 };
};

// The forcing of a parameter's variational equation (spec 0042 (7)): the partials of the model's acceleration by its
// parameters `which` (by index) at the nodes, the state held, with the parameter values p (index order). `out` is
// 3 x ( nodes.size() * which.size() ), node i's partial by which[k] its column i * which.size() + k. With `line` the
// terms with a mass see it move in time as a flight's piece does.
[[nodiscard]] std::expected< void, Error > parameter_jacobians(
    const Model& model, std::span< const double > p,
    std::span< const LobattoNode< time_frames::TimeScale::TDB > > nodes, std::span< const std::size_t > which,
    const std::optional< ParameterMassLine >& line, Eigen::Matrix< double, 3, Eigen::Dynamic >& out );

// The staggered form (spec 0009, "Staggered form"): x and the derivatives at t1 only, with the Lobatto steps run as
// the pass-1 steps complete (lobatto_sweep), so no trajectory is stored. Bitwise the end values of
// propagate_two_pass with the Lobatto method and the same options.
[[nodiscard]] inline std::expected< LocalDerivatives, Error > propagate_staggered(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0, const Vec6d& x0,
    std::span< const double > p, const time_frames::Epoch< time_frames::TimeScale::TDB >& t1,
    const TwoPassOptions& options = {} )
{
    using namespace detail::two_pass_impl;
    if ( const auto ok = check_parameters( model, p ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    const auto f = model.dynamics( p );
    if ( !f )
    {
        return std::unexpected{ f.error() };
    }
    const auto f0 = ( *f )( t0, 0.0, x0 );
    if ( !f0 )
    {
        return std::unexpected{ Error{ .component = "dynamics.two_pass", .message = describe( f0.error() ) } };
    }
    const auto tableau = lobatto_tableau( options.nodes );
    if ( !tableau )
    {
        return std::unexpected{ tableau.error() };
    }
    const Dop853Settings settings = pass1_settings( options.state );
    const auto body = [&]< std::size_t C >() -> std::expected< LocalDerivatives, Error >
    {
        using Local = math::Dual< double, math::Static< C > >;
        std::vector< Local > p_local;
        p_local.reserve( p.size() );
        for ( std::size_t j = 0; j < p.size(); ++j )
        {
            p_local.push_back( Local::variable( p[j], 6 + j ) );
        }
        const auto fl = model.dynamics( std::span< const Local >{ p_local } );
        if ( !fl )
        {
            return std::unexpected{ fl.error() };
        }
        const auto start = dop853_start( *f, settings, t0, x0, t1, 0.0 );
        if ( !start )
        {
            return std::unexpected{ to_error( start.error() ) };
        }
        Dop853Workspace< double, 6 > ws{};
        LobattoSweep< C, time_frames::TimeScale::TDB > sweep;
        IntegrationError< ModelError > failure{};
        const auto end = dop853_integrate_contacts(
            *f, settings, t1, *start, ws,
            [&]( const Dop853Segment< double, 6, time_frames::TimeScale::TDB >& segment )
            {
                if ( failure.status == IntegrationStatus::Ok )
                {
                    failure = lobatto_sweep< C >( *tableau, *fl, sweep, segment );
                }
            } );
        if ( !end )
        {
            return std::unexpected{ to_error( end.error() ) };
        }
        if ( failure.status == IntegrationStatus::Ok )
        {
            failure = lobatto_sweep_end< C >( *tableau, *fl, sweep, end->x );
        }
        if ( failure.status != IntegrationStatus::Ok )
        {
            return std::unexpected{ to_error( failure ) };
        }
        const auto n = static_cast< Eigen::Index >( 6 + p.size() );
        LocalDerivatives out{ .x = end->x };
        out.all = sweep.l.leftCols( n );
        out.phi = out.all.leftCols< 6 >();
        out.psi = out.all.rightCols( n - 6 );
        out.chi = -out.phi * *f0;
        return out;
    };
    return with_capacity( 6 + p.size(), body );
}

} // namespace lunorbit::dynamics
