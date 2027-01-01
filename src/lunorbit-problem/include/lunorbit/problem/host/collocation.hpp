// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The fastest low-thrust transfer by collocation on the sparse SQP (spec 0028 increment 4, (19) to (21)), tier H: the
// averaged state y = ( p / p0, f, g, h, k, m / m0 ) at the mesh points and midpoints of N uniform intervals of the
// normalised time s, Hermite–Simpson's defects in the separated form, the costates at K nodes on every r-th mesh
// point ( N = r ( K - 1 ) ), each on the unit sphere by the stereographic map (20) about the first guess's direction,
// linear between nodes; the thrust's fraction where it is free (36: one, or one per node); the duration T; the targets
// of increment 2 (14), (40) on the last point, and the given duration (38). The Jacobian and the Lagrangian's Hessian
// (22) come by blocks, one per point: its rates (9) depend on its state (6), its costates (5) and its fraction (1),
// differentiated by dual numbers (nested for the Hessian) and chained by hand through the interpolation and (20). The
// points are evaluated over threads, each into its own place, and assembled in a fixed order: the result does not
// depend on the number of threads.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstddef>
#include <deque>
#include <exception>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/OrderingMethods>
#include <Eigen/SparseCore>
#include <Eigen/SparseLU>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/costate_law.hpp"
#include "lunorbit/dynamics/host/averaged_batch.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sparse_sqp.hpp"
#include "lunorbit/problem/host/transfer.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// The transfer of increment 2 (its model, start, target and number of nodes K, its integration for the first guess)
// and the mesh: N intervals, a multiple of K - 1; the threads (0: as many as the hardware has). A warm start (spec
// 0028 (42)): the law of a solution before (K nodes, its duration where the duration is free, its fractions where they
// are free) in place of the first guess's.
struct CollocationSetup
{
    TransferSetup transfer{};
    std::size_t intervals{ 40 };
    unsigned threads{ 0 };
    std::vector< dynamics::Costates< double > > guess_nodes{};
    double guess_duration{ 0.0 };
    std::vector< double > guess_fractions{};
    // Spec 0029 increment 2: the points' partials and curvature in one call on another executor (a GPU's), for
    // continuous thrust (the model's fraction 1, none free); none: the threads.
    dynamics::AveragedPointBatch* batch{ nullptr };
    // Spec 0028 (92), revision 31: the rounds of places added where the path constraints with places of their own
    // leave their ranges between them, each solved again from the answer before (0: none).
    std::size_t place_rounds{ 0 };
    // Spec 0029 (35), revision 13: shares of the transfer's time whose inputs are lifted, unknowns of their own held to
    // the interpolants by rows (( p / p0, f, g, h, k ), the costates, the fraction where it is free), for the joint
    // problem's revolutions at places of their own; a lone transfer with a law.
    std::vector< double > lifted{};
};

// What the collocation found: the SQP's result, what the transfer reaches (at the last point), the law's nodes (unit
// costates of ( ln p, f, g, h, k ) at s_j = j / ( K - 1 )), the fractions where they are free (one, or one per node;
// none: the model's) and the states at the 2 N + 1 points (unscaled).
struct CollocationResult
{
    SqpResult sqp{};
    TransferOutcome outcome{};
    std::vector< dynamics::Costates< double > > nodes{};
    std::vector< double > fractions{};
    std::vector< dynamics::AveragedState< double > > states{};
    // (83): each path constraint's worst excursion beyond its range between the points (km; e; rad), 0 where none.
    std::vector< double > path_excursions{};
    // (92), revision 31: each path constraint's places as solved (its own, sorted, with those the rounds added; none:
    // the points' layout), and the rounds that added places.
    std::vector< std::vector< double > > places{};
    std::size_t place_rounds{ 0 };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::collocation_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.collocation", .message = std::move( message ) };
}

using Basis = dynamics::CostateBasis;
using D12 = math::Dual< double, math::Static< 12 > >;
using DD12 = math::Dual< D12, math::Static< 12 > >;
using D7 = math::Dual< double, math::Static< 7 > >;
using DD7 = math::Dual< D7, math::Static< 7 > >;
using D4 = math::Dual< double, math::Static< 4 > >;
using DD4 = math::Dual< D4, math::Static< 4 > >;
// (73): a point's inputs: its state (6), its costates (5), its fraction, and its time where the rates depend on it.
constexpr std::size_t point_inputs = 13;

// (19), (37): the rates d y / d t of the scaled state at the costates lambda, under the model's fraction or a free one;
// at the time `time` (72) where the model's rates depend on it.
template< math::Real T >
[[nodiscard]] dynamics::AveragedState< T > scaled_rates(
    const dynamics::AveragedState< T >& y, const dynamics::Costates< T >& lambda, const dynamics::AveragedModel& model,
    double p0, double m0, const T* fraction = nullptr, const T* time = nullptr )
{
    dynamics::AveragedState< T > x = y;
    x[0] = y[0] * p0;
    x[5] = y[5] * m0;
    const dynamics::At< T > at{ time == nullptr ? T{ 0.0 } : *time };
    dynamics::AveragedState< T > r = fraction == nullptr ? dynamics::averaged_rates( x, lambda, model, at )
                                                         : dynamics::averaged_rates( x, lambda, model, *fraction, at );
    r[0] = r[0] / p0;
    r[5] = r[5] / m0;
    return r;
}

// (20): a node's costates from its four unknowns (dynamics/costate_law.hpp).
template< math::Real T >
[[nodiscard]] dynamics::Costates< T > on_sphere(
    const dynamics::Costates< double >& centre, const Basis& basis, const Vec< T, 4 >& w )
{
    return dynamics::on_sphere( centre, basis, w );
}

// An orthonormal basis of the complement of the unit vector u (dynamics/costate_law.hpp).
[[nodiscard]] inline Basis complement( const dynamics::Costates< double >& u )
{
    return dynamics::costate_complement( u );
}

// A node at w: its costates, their partials S = d lambda / d w and second partials Q[c] = d^2 lambda_c / d w^2.
struct Node
{
    dynamics::Costates< double > value;
    Eigen::Matrix< double, 5, 4 > first;
    std::array< Eigen::Matrix4d, 5 > second;
};

[[nodiscard]] inline Node node_at(
    const dynamics::Costates< double >& centre, const Basis& basis, const Eigen::Vector4d& w )
{
    Vec< DD4, 4 > wd;
    for ( int k = 0; k < 4; ++k )
    {
        wd[k] = DD4::variable( D4::variable( w[k], static_cast< std::size_t >( k ) ), static_cast< std::size_t >( k ) );
    }
    const dynamics::Costates< DD4 > l = on_sphere( centre, basis, wd );
    Node out{};
    for ( int c = 0; c < 5; ++c )
    {
        out.value[c] = l[c].v.v;
        for ( int a = 0; a < 4; ++a )
        {
            out.first( c, a ) = l[c].v.d[static_cast< std::size_t >( a )];
            for ( int b = 0; b < 4; ++b )
            {
                out.second[static_cast< std::size_t >( c )]( a, b ) =
                    l[c].d[static_cast< std::size_t >( a )].d[static_cast< std::size_t >( b )];
            }
        }
    }
    return out;
}

// The data of one problem, or of one phase of a transfer of phases (46): the setup, the start scaled, the nodes'
// centres and bases, and the phase's place among the problem's unknowns and equations (a lone phase: from 0, its first
// point the start, fixed).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct Data
{
    CollocationSetup setup;
    double p0{ 1.0 };
    double m0{ 1.0 };
    std::size_t targets{ 4 };   // the target's constraints (25)
    std::size_t fractions{ 0 }; // (36): the free fractions, 0, 1 or K
    std::size_t starts{ 0 };    // (56): the start's constraints (its elements', then its mass's); 0: the start fixed
    std::vector< BoundaryRange > slacks{}; // (58): the ranges' rows (the problem's) and bounds, a slack unknown each
    // (82): a row per path constraint and point it holds at (setup.transfer.path's index, the point), their slacks
    // after the ranges'.
    std::vector< std::pair< std::size_t, std::size_t > > paths{};
    // (90), revision 30: the Sun's line held inside the intervals too, at places between their points (the path
    // constraint's index, the interval, tau along it); a row and a slack each, after the points' path rows. (91),
    // revision 31: any path constraint at places of its own inside the intervals.
    struct Interior
    {
        std::size_t constraint{ 0 };
        std::size_t interval{ 0 };
        double tau{ 0.0 };
    };
    std::vector< Interior > interior{};
    // Spec 0029 (35), revision 13: the lifted places (setup.lifted), at a point (a share at a point) or inside an
    // interval at tau; their unknowns after the slacks, their rows after the interior rows, lift_width() each.
    struct Lift
    {
        std::size_t point{ std::numeric_limits< std::size_t >::max() };
        std::size_t interval{ 0 };
        double tau{ 0.0 };
        [[nodiscard]] bool at_point() const noexcept { return point != std::numeric_limits< std::size_t >::max(); }
    };
    std::vector< Lift > lifts{};
    std::vector< dynamics::Costates< double > > centres{};
    std::vector< Basis > bases{};
    Eigen::Index first{ 0 };     // (46): the unknown of point 1's state
    Eigen::Index first_row{ 0 }; // (46): the row of the first defect
    Eigen::Index joined{ -1 };   // (46): the unknown of point 0's state, the phase before's last; -1: the start, fixed
    std::vector< Eigen::Index > earlier{}; // (73): the earlier phases' durations, whose sum is this phase's start

    [[nodiscard]] std::size_t intervals() const noexcept { return setup.intervals; }
    [[nodiscard]] std::size_t nodes() const noexcept { return setup.transfer.nodes; } // 0: a coast (46)
    [[nodiscard]] bool law() const noexcept { return nodes() >= 2; }
    [[nodiscard]] std::size_t points() const noexcept { return 2 * intervals() + 1; }
    [[nodiscard]] std::size_t per_node() const noexcept // r (data_of checks K >= 2)
    {
        return law() ? intervals() / ( nodes() - 1 ) : 0;
    }
    [[nodiscard]] bool timed() const noexcept { return setup.transfer.duration > 0.0; } // (38)
    // (72): whether the model's rates depend on time (its bodies): the points' times and their partials (73).
    [[nodiscard]] bool clocked() const noexcept
    {
        return dynamics::detail::averaged_impl::timed( setup.transfer.model ) || sun_paths();
    }
    // (90): a path constraint on the Sun's line, whose rows read each point's time (the Sun's place) whether or not the
    // rates do.
    [[nodiscard]] bool sun_paths() const noexcept
    {
        return std::ranges::any_of(
            setup.transfer.path, []( const PathConstraint& c ) { return c.function == PathFunction::SunAngle; } );
    }
    // (72): point k's share s_k of the phase's duration.
    [[nodiscard]] double share( std::size_t k ) const noexcept { return 0.5 * h() * static_cast< double >( k ); }
    // The phase's own unknowns (the points' states, the nodes, the fractions, T); with the start's (56) after them; and
    // a lone phase's equations (the defects, the targets, the given duration, the start's).
    [[nodiscard]] Eigen::Index own() const noexcept
    {
        return static_cast< Eigen::Index >( 12 * intervals() + 4 * nodes() + fractions + 1 );
    }
    // The transcription's unknowns: the phase's own and the start's (56).
    [[nodiscard]] Eigen::Index transcription() const noexcept { return own() + ( starts > 0 ? 6 : 0 ); }
    // Spec 0029 (35): a lifted place's unknowns and rows: ( p / p0, f, g, h, k ), the costates, the fraction if free.
    [[nodiscard]] std::size_t lift_width() const noexcept { return fractions > 0 ? 11 : 10; }
    [[nodiscard]] Eigen::Index lifted() const noexcept
    {
        return static_cast< Eigen::Index >( lifts.size() * lift_width() );
    }
    [[nodiscard]] Eigen::Index unknowns() const noexcept
    {
        return transcription() + static_cast< Eigen::Index >( slacks.size() ) + lifted();
    }
    // (58): the unknown of range j's slack, after the start's.
    [[nodiscard]] Eigen::Index slack( std::size_t j ) const noexcept
    {
        return first + transcription() + static_cast< Eigen::Index >( j );
    }
    // Spec 0029 (35): the first unknown of lifted place q, after the slacks.
    [[nodiscard]] Eigen::Index lift( std::size_t q ) const noexcept
    {
        return first + transcription() + static_cast< Eigen::Index >( slacks.size() + q * lift_width() );
    }
    [[nodiscard]] Eigen::Index equations() const noexcept
    {
        return static_cast< Eigen::Index >(
                   12 * intervals() + targets + ( timed() ? 1 : 0 ) + starts + paths.size() + interior.size() ) +
               lifted();
    }
    // The rows of interval i's defects (Simpson's six, then Hermite's).
    [[nodiscard]] Eigen::Index row( std::size_t i ) const noexcept
    {
        return first_row + static_cast< Eigen::Index >( 12 * i );
    }
    // A lone phase's row of target r, and of the given duration.
    [[nodiscard]] Eigen::Index target_row( std::size_t r ) const noexcept
    {
        return first_row + static_cast< Eigen::Index >( 12 * intervals() + r );
    }
    [[nodiscard]] Eigen::Index duration_row() const noexcept { return target_row( targets ); }
    // (56): the row of the start's constraint r.
    [[nodiscard]] Eigen::Index start_row( std::size_t r ) const noexcept
    {
        return target_row( targets + ( timed() ? 1 : 0 ) + r );
    }
    // (82): the row of path row q, after the start's.
    [[nodiscard]] Eigen::Index path_row( std::size_t q ) const noexcept { return start_row( starts + q ); }
    // (90): the row of interior place q, after the points' path rows.
    [[nodiscard]] Eigen::Index interior_row( std::size_t q ) const noexcept { return path_row( paths.size() + q ); }
    // Spec 0029 (35): the first row of lifted place q, after the interior rows.
    [[nodiscard]] Eigen::Index lift_row( std::size_t q ) const noexcept
    {
        return interior_row( interior.size() ) + static_cast< Eigen::Index >( q * lift_width() );
    }
    // The unknown of the fraction at node j (the only one where there is one for the transfer).
    [[nodiscard]] Eigen::Index fraction( std::size_t j ) const noexcept
    {
        return first + static_cast< Eigen::Index >( 12 * intervals() + 4 * nodes() + ( fractions == 1 ? 0 : j ) );
    }
    // The fractions point k's depends on, with their weights: ( j, 1 - theta ), ( j + 1, theta ), or the one.
    [[nodiscard]] std::vector< std::pair< Eigen::Index, double > > fraction_weights( std::size_t k ) const
    {
        if ( fractions == 0 )
        {
            return {};
        }
        if ( fractions == 1 )
        {
            return { { fraction( 0 ), 1.0 } };
        }
        const auto [j, theta] = segment( k );
        return { { fraction( j ), 1.0 - theta }, { fraction( j + 1 ), theta } };
    }
    // The first unknown of point k's state (-1: the start, fixed), of node j's w, and T's.
    [[nodiscard]] Eigen::Index state( std::size_t k ) const noexcept
    {
        return k == 0 ? joined : first + static_cast< Eigen::Index >( 6 * ( k - 1 ) );
    }
    [[nodiscard]] Eigen::Index w( std::size_t j ) const noexcept
    {
        return first + static_cast< Eigen::Index >( 12 * intervals() + 4 * j );
    }
    [[nodiscard]] Eigen::Index duration() const noexcept { return first + own() - 1; }
    [[nodiscard]] double h() const noexcept { return 1.0 / static_cast< double >( intervals() ); }
    // The node interval of point k and its weight theta: lambda_k = ( 1 - theta ) lambda_j + theta lambda_{j+1}.
    [[nodiscard]] std::pair< std::size_t, double > segment( std::size_t k ) const noexcept
    {
        const std::size_t span = std::max< std::size_t >( 2 * per_node(), 1 ); // points per node interval
        const std::size_t j = std::min( k / span, nodes() - 2 );
        return { j, static_cast< double >( k - j * span ) / static_cast< double >( span ) };
    }
    [[nodiscard]] dynamics::AveragedState< double > start() const
    {
        dynamics::AveragedState< double > y = setup.transfer.x0;
        y[0] /= p0;
        y[5] /= m0;
        return y;
    }
};
// NOLINTEND(readability-redundant-member-init)

// The unknowns read: the points' states (point 0 the start), the nodes, the fractions and T.
struct Unpacked
{
    std::vector< dynamics::AveragedState< double > > y;
    std::vector< Node > nodes;
    std::vector< dynamics::Costates< double > > lambda; // at the points
    std::vector< double > phi;                          // at the points, where the fraction is free
    double duration{ 0.0 };
    std::vector< double > slacks; // (58)
    std::vector< double > lifted; // spec 0029 (35): the lifted places' unknowns, lift_width() each
    double start{ 0.0 };          // (72): the phase's start [s since the model's epoch], the earlier phases' durations
};

// (72): point k's time [s since the model's epoch].
[[nodiscard]] inline double time_of( const Data& d, const Unpacked& u, std::size_t k ) noexcept
{
    return u.start + d.share( k ) * u.duration;
}

[[nodiscard]] inline Unpacked unpack( const Data& d, const Eigen::VectorXd& z )
{
    Unpacked out;
    out.y.resize( d.points() );
    out.y[0] = d.joined >= 0 ? dynamics::AveragedState< double >{ z.segment< 6 >( d.joined ) } : d.start();
    for ( std::size_t k = 1; k < d.points(); ++k )
    {
        out.y[k] = z.segment< 6 >( d.state( k ) );
    }
    for ( std::size_t j = 0; j < d.nodes(); ++j )
    {
        out.nodes.push_back( node_at( d.centres[j], d.bases[j], z.segment< 4 >( d.w( j ) ) ) );
    }
    // (46): a coast has no law; its rates take any unit costates, the thrust being zero.
    out.lambda.assign( d.points(), dynamics::Costates< double >::Unit( 0 ) );
    for ( std::size_t k = 0; k < d.points() && d.law(); ++k )
    {
        const auto [j, theta] = d.segment( k );
        out.lambda[k] = ( 1.0 - theta ) * out.nodes[j].value + theta * out.nodes[j + 1].value;
    }
    if ( d.fractions > 0 )
    {
        out.phi.resize( d.points() );
        for ( std::size_t k = 0; k < d.points(); ++k )
        {
            double phi = 0.0;
            for ( const auto& [index, weight] : d.fraction_weights( k ) )
            {
                phi += weight * z[index];
            }
            out.phi[k] = phi;
        }
    }
    out.duration = z[d.duration()];
    for ( std::size_t j = 0; j < d.slacks.size(); ++j )
    {
        out.slacks.push_back( z[d.slack( j )] );
    }
    if ( !d.lifts.empty() )
    {
        const auto at = z.segment( d.lift( 0 ), d.lifted() );
        out.lifted.assign( at.begin(), at.end() );
    }
    return out;
}

// Runs f( k ) for k in [ 0, count ) over threads, each taking the next k as it is free (each f( k ) writes its own
// place, so the result is the same whatever the threads). Contiguous blocks put a transfer's hardest points on one
// thread: on GTO to GEO the attitude's first solves of the first, eccentric revolutions held one thread for most of
// the joint problem's start while the others waited.
inline void for_points( std::size_t count, unsigned threads, const std::function< void( std::size_t ) >& f )
{
    const unsigned available = threads > 0 ? threads : std::max( 1U, std::thread::hardware_concurrency() );
    const std::size_t workers = std::min< std::size_t >( available, std::max< std::size_t >( count / 4, 1 ) );
    if ( workers <= 1 )
    {
        for ( std::size_t k = 0; k < count; ++k )
        {
            f( k );
        }
        return;
    }
    std::atomic< std::size_t > next{ 0 };
    const auto work = [&f, &next, count]
    {
        for ( std::size_t k = next.fetch_add( 1, std::memory_order_relaxed ); k < count;
              k = next.fetch_add( 1, std::memory_order_relaxed ) )
        {
            f( k );
        }
    };
    std::vector< std::jthread > pool;
    pool.reserve( workers );
    for ( std::size_t t = 0; t < workers; ++t )
    {
        pool.emplace_back( work );
    }
}

// Spec 0029 revisions 6 and 12: the points whose work has ended, from the worker threads to the calling thread, in the
// order they end.
class Finished
{
public:
    void push( std::size_t k )
    {
        {
            const std::scoped_lock lock{ mutex_ };
            ended_.push_back( k );
        }
        ready_.notify_one();
    }

    // No more points.
    void close()
    {
        {
            const std::scoped_lock lock{ mutex_ };
            closed_ = true;
        }
        ready_.notify_one();
    }

    // The next point ended; nothing once closed and empty.
    std::optional< std::size_t > pop()
    {
        std::unique_lock lock{ mutex_ };
        ready_.wait( lock, [&] { return closed_ || !ended_.empty(); } );
        if ( ended_.empty() )
        {
            return std::nullopt;
        }
        const std::size_t k = ended_.front();
        ended_.pop_front();
        return k;
    }

private:
    std::mutex mutex_;
    std::condition_variable ready_;
    std::deque< std::size_t > ended_;
    bool closed_{ false };
};

// Spec 0029 revisions 6 and 12: f( k ) for k in [ 0, count ) over threads (for_points), while the calling thread hears
// each k as its f ends (`heard`, which alone may call into an interpreter); an exception `heard` throws sets `stopped`
// (f is to skip the k not yet begun) and is rethrown once the f under way have ended. What f computes depends neither
// on `heard` nor on the order of the calls.
inline void for_points_heard(
    std::size_t count, unsigned threads, const std::function< void( std::size_t ) >& f, std::atomic< bool >& stopped,
    const std::function< void( std::size_t ) >& heard )
{
    Finished finished;
    std::exception_ptr raised;
    std::exception_ptr failed; // the pool's own (none expected: f returns its errors)
    {
        const std::jthread pool(
            [&]
            {
                try
                {
                    for_points(
                        count, threads,
                        [&]( std::size_t k )
                        {
                            f( k );
                            finished.push( k );
                        } );
                }
                catch ( ... )
                {
                    failed = std::current_exception();
                }
                finished.close();
            } );
        while ( const auto k = finished.pop() )
        {
            if ( raised )
            {
                continue; // drain: the points under way end
            }
            try
            {
                heard( *k );
            }
            catch ( ... )
            {
                raised = std::current_exception();
                stopped.store( true );
            }
        }
    }
    if ( failed )
    {
        std::rethrow_exception( failed );
    }
    if ( raised )
    {
        std::rethrow_exception( raised );
    }
}

// The rates at every point (doubles).
[[nodiscard]] inline std::vector< dynamics::AveragedState< double > > rates( const Data& d, const Unpacked& u )
{
    std::vector< dynamics::AveragedState< double > > out( d.points() );
    const auto& m = d.setup.transfer.model;
    for_points(
        d.points(), d.setup.threads,
        [&]( std::size_t k )
        {
            const double t = time_of( d, u, k );
            out[k] = scaled_rates( u.y[k], u.lambda[k], m, d.p0, d.m0, u.phi.empty() ? nullptr : &u.phi[k], &t );
        } );
    return out;
}

// (19): the phase's defects, interval by interval (Simpson's six, then Hermite's six), into their rows of g.
inline void defects(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f, Eigen::VectorXd& g )
{
    const double h = d.h();
    const double t = u.duration;
    for ( std::size_t i = 0; i < d.intervals(); ++i )
    {
        const std::size_t a = 2 * i;
        const std::size_t m = a + 1;
        const std::size_t b = a + 2;
        const Eigen::Index row = d.row( i );
        g.segment< 6 >( row ) = u.y[b] - u.y[a] - ( h / 6.0 ) * t * ( f[a] + 4.0 * f[m] + f[b] );
        g.segment< 6 >( row + 6 ) = u.y[m] - 0.5 * ( u.y[a] + u.y[b] ) - ( h / 8.0 ) * t * ( f[a] - f[b] );
    }
}

// (88) to (90): a SunAngle row at a point as a function of the point's 13 inputs (73): its state (scaled as the
// unknowns), costates, fraction (the model's where it is not free) and time.
template< math::Real T >
[[nodiscard]] T sun_row(
    const Data& d, const PathConstraint& c, bool free_fraction, const dynamics::AveragedState< T >& y,
    const dynamics::Costates< T >& lambda, const T& fraction, const T& time )
{
    const auto& m = d.setup.transfer.model;
    dynamics::AveragedState< T > x = y;
    x[0] = y[0] * d.p0;
    x[5] = y[5] * d.m0;
    return dynamics::sun_alignment(
        x, lambda, m, fraction, m.fraction < 1.0 || free_fraction, dynamics::At< T >{ time },
        dynamics::sun_alignment_rho( m.samples, c.min, c.margin ) );
}

// A Sun row's 13 inputs: a point's own, or (revision 30) a place inside an interval on the transcription's
// interpolants: the state on the cubic Hermite through the interval's ends' states and rates (as (83)), the costates,
// the fraction and the time linear between the ends.
struct PlaceInputs
{
    dynamics::AveragedState< double > y;
    dynamics::Costates< double > lambda;
    double phi;
    double t;
};

[[nodiscard]] inline PlaceInputs place_inputs_at( const Data& d, const Unpacked& u, std::size_t k )
{
    return PlaceInputs{ .y = u.y[k],
                        .lambda = u.lambda[k],
                        .phi = u.phi.empty() ? d.setup.transfer.model.fraction : u.phi[k],
                        .t = time_of( d, u, k ) };
}

// The cubic Hermite's weights at tau: of the start's value and rate, of the end's value and rate.
struct Hermite
{
    double c0;
    double d0;
    double c1;
    double d1;
};

[[nodiscard]] inline Hermite hermite( double tau ) noexcept
{
    const double t2 = tau * tau;
    const double t3 = t2 * tau;
    return Hermite{
        .c0 = 2.0 * t3 - 3.0 * t2 + 1.0, .d0 = t3 - 2.0 * t2 + tau, .c1 = -2.0 * t3 + 3.0 * t2, .d1 = t3 - t2
    };
}

[[nodiscard]] inline PlaceInputs place_inputs_inside(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f, std::size_t i,
    double tau )
{
    const Hermite b = hermite( tau );
    const double step = d.h() * u.duration;
    const std::size_t k0 = 2 * i;
    const std::size_t k1 = 2 * i + 2;
    const PlaceInputs a = place_inputs_at( d, u, k0 );
    const PlaceInputs c = place_inputs_at( d, u, k1 );
    return PlaceInputs{ .y = b.c0 * a.y + b.d0 * step * f[k0] + b.c1 * c.y + b.d1 * step * f[k1],
                        .lambda = ( 1.0 - tau ) * a.lambda + tau * c.lambda,
                        .phi = ( 1.0 - tau ) * a.phi + tau * c.phi,
                        .t = ( 1.0 - tau ) * a.t + tau * c.t };
}

// Spec 0029 (35), revision 13: the lifted inputs' slots among a place's 13: ( p / p0, f, g, h, k ), the costates, the
// fraction (where it is free); their names.
constexpr std::array< std::size_t, 11 > lifted_inputs{ 0, 1, 2, 3, 4, 6, 7, 8, 9, 10, 11 };
constexpr std::array< const char*, 11 > lifted_names{ "p",        "f",        "g",        "h",
                                                      "k",        "lambda.p", "lambda.f", "lambda.g",
                                                      "lambda.h", "lambda.k", "fraction" };

[[nodiscard]] inline double input_of( const PlaceInputs& in, std::size_t slot ) noexcept
{
    if ( slot < 6 )
    {
        return in.y[static_cast< Eigen::Index >( slot )];
    }
    if ( slot < 11 )
    {
        return in.lambda[static_cast< Eigen::Index >( slot - 6 )];
    }
    return slot == 11 ? in.phi : in.t;
}

// Spec 0029 (35): lifted place q's inputs on the interpolants: a point's own, or inside its interval (as (90)'s).
[[nodiscard]] inline PlaceInputs lift_inputs(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f, std::size_t q )
{
    const Data::Lift& l = d.lifts[q];
    return l.at_point() ? place_inputs_at( d, u, l.point ) : place_inputs_inside( d, u, f, l.interval, l.tau );
}

[[nodiscard]] inline double sun_value( const Data& d, const Unpacked& u, std::size_t c, const PlaceInputs& in )
{
    return sun_row( d, d.setup.transfer.path[c], !u.phi.empty(), in.y, in.lambda, in.phi, in.t );
}

// Its partials over the 13 inputs.
[[nodiscard]] inline Eigen::Matrix< double, point_inputs, 1 > sun_gradient(
    const Data& d, const Unpacked& u, std::size_t c, const PlaceInputs& in )
{
    using D = math::Dual< double, math::Static< point_inputs > >;
    dynamics::AveragedState< D > y;
    dynamics::Costates< D > lambda;
    for ( int i = 0; i < 6; ++i )
    {
        y[i] = D::variable( in.y[i], static_cast< std::size_t >( i ) );
    }
    for ( int i = 0; i < 5; ++i )
    {
        lambda[i] = D::variable( in.lambda[i], 6 + static_cast< std::size_t >( i ) );
    }
    const D v = sun_row(
        d, d.setup.transfer.path[c], !u.phi.empty(), y, lambda, D::variable( in.phi, 11 ), D::variable( in.t, 12 ) );
    Eigen::Matrix< double, point_inputs, 1 > out;
    for ( std::size_t i = 0; i < point_inputs; ++i )
    {
        out[static_cast< Eigen::Index >( i )] = v.d[i];
    }
    return out;
}

// (91), revision 31: a path row at a place inside an interval as a function of its 13 inputs: the Sun's (90), or a
// function of the state alone (82) on the Hermite state.
[[nodiscard]] inline double place_value( const Data& d, const Unpacked& u, std::size_t c, const PlaceInputs& in )
{
    const PathFunction function = d.setup.transfer.path[c].function;
    if ( function == PathFunction::SunAngle )
    {
        return sun_value( d, u, c, in );
    }
    dynamics::AveragedState< double > x = in.y;
    x[0] *= d.p0;
    return path_value( function, x );
}

// Its partials over the 13 inputs (a function of the state: its six alone).
[[nodiscard]] inline Eigen::Matrix< double, point_inputs, 1 > place_gradient(
    const Data& d, const Unpacked& u, std::size_t c, const PlaceInputs& in )
{
    const PathFunction function = d.setup.transfer.path[c].function;
    if ( function == PathFunction::SunAngle )
    {
        return sun_gradient( d, u, c, in );
    }
    using D6 = math::Dual< double, math::Static< 6 > >;
    dynamics::AveragedState< D6 > x;
    for ( int i = 0; i < 6; ++i )
    {
        x[i] = D6::variable( in.y[i], static_cast< std::size_t >( i ) );
    }
    x[0] = x[0] * d.p0;
    const D6 v = path_value( function, x );
    Eigen::Matrix< double, point_inputs, 1 > out = Eigen::Matrix< double, point_inputs, 1 >::Zero();
    for ( std::size_t i = 0; i < 6; ++i )
    {
        out[static_cast< Eigen::Index >( i )] = v.d[i];
    }
    return out;
}

// (19), (14), (40), (38): a lone phase's defects, then the targets, then the given duration.
[[nodiscard]] inline Eigen::VectorXd constraints(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f )
{
    Eigen::VectorXd g( d.equations() );
    defects( d, u, f, g );
    dynamics::AveragedState< double > end = u.y.back();
    end[0] *= d.p0;
    end[5] *= d.m0;
    const std::vector< double > targets = transfer_targets( d.setup.transfer.target, end, u.duration );
    for ( std::size_t r = 0; r < d.targets; ++r )
    {
        g[d.target_row( r )] = targets[r];
    }
    if ( d.timed() )
    {
        g[d.duration_row()] = u.duration;
    }
    if ( const auto& given = d.setup.transfer.start; d.starts > 0 && given ) // (56): its elements, then its mass
    {
        dynamics::AveragedState< double > start = u.y.front();
        start[0] *= d.p0;
        start[5] *= d.m0;
        const std::vector< double > values = transfer_targets( *given, start, 0.0 );
        for ( std::size_t r = 0; r < values.size(); ++r )
        {
            g[d.start_row( r )] = values[r];
        }
        g[d.start_row( d.starts - 1 )] = u.y.front()[5];
    }
    for ( std::size_t q = 0; q < d.paths.size(); ++q ) // (82): the path rows, their slacks taken off below
    {
        const auto [c, k] = d.paths[q];
        if ( d.setup.transfer.path[c].function == PathFunction::SunAngle ) // (90)
        {
            g[d.path_row( q )] = sun_value( d, u, c, place_inputs_at( d, u, k ) );
            continue;
        }
        dynamics::AveragedState< double > x = u.y[k];
        x[0] *= d.p0;
        g[d.path_row( q )] = path_value( d.setup.transfer.path[c].function, x );
    }
    for ( std::size_t q = 0; q < d.interior.size(); ++q ) // (90), (91): inside the intervals
    {
        const auto& place = d.interior[q];
        g[d.interior_row( q )] =
            place_value( d, u, place.constraint, place_inputs_inside( d, u, f, place.interval, place.tau ) );
    }
    for ( std::size_t q = 0; q < d.lifts.size() && !u.lifted.empty(); ++q ) // spec 0029 (35): interpolant less lift
    {
        const PlaceInputs in = lift_inputs( d, u, f, q );
        for ( std::size_t r = 0; r < d.lift_width(); ++r )
        {
            g[d.lift_row( q ) + static_cast< Eigen::Index >( r )] =
                input_of( in, lifted_inputs[r] ) - u.lifted[q * d.lift_width() + r];
        }
    }
    for ( std::size_t j = 0; j < d.slacks.size() && j < u.slacks.size(); ++j ) // (58): a range's row less its slack
    {
        g[static_cast< Eigen::Index >( d.slacks[j].row )] -= u.slacks[j];
    }
    return g;
}

// The coefficient of point k's rates in interval i's Simpson and Hermite defects (0 where k is not in i).
struct Coefficients
{
    double simpson{ 0.0 };
    double hermite{ 0.0 };
};

[[nodiscard]] inline Coefficients coefficients( std::size_t k, std::size_t i, double h ) noexcept
{
    if ( k == 2 * i )
    {
        return { .simpson = -h / 6.0, .hermite = -h / 8.0 };
    }
    if ( k == 2 * i + 1 )
    {
        return { .simpson = -4.0 * h / 6.0, .hermite = 0.0 };
    }
    if ( k == 2 * i + 2 )
    {
        return { .simpson = -h / 6.0, .hermite = h / 8.0 };
    }
    return {};
}

// The intervals point k belongs to: one or two.
[[nodiscard]] inline std::vector< std::size_t > intervals_of( const Data& d, std::size_t k )
{
    std::vector< std::size_t > out;
    if ( k >= 1 && ( k - 1 ) / 2 < d.intervals() && k % 2 == 1 )
    {
        out.push_back( ( k - 1 ) / 2 );
        return out;
    }
    if ( k >= 2 )
    {
        out.push_back( k / 2 - 1 );
    }
    if ( k / 2 < d.intervals() )
    {
        out.push_back( k / 2 );
    }
    return out;
}

// The partials of the scaled rates at one point: 6 x ( 6 state + 5 costates + the fraction, zero where it is given, and
// the time (73), zero where the rates do not depend on it ). N: the duals' inputs, 12, or 13 with the time.
template< std::size_t N >
[[nodiscard]] Eigen::Matrix< double, 6, point_inputs > rate_partials_of(
    const Data& d, const Unpacked& u, std::size_t point )
{
    using D = math::Dual< double, math::Static< N > >;
    dynamics::AveragedState< D > yd;
    dynamics::Costates< D > ld;
    for ( int c = 0; c < 6; ++c )
    {
        yd[c] = D::variable( u.y[point][c], static_cast< std::size_t >( c ) );
    }
    for ( int c = 0; c < 5; ++c )
    {
        ld[c] = D::variable( u.lambda[point][c], 6 + static_cast< std::size_t >( c ) );
    }
    const D phi = u.phi.empty() ? D{ 0.0 } : D::variable( u.phi[point], 11 );
    const D time = [&]
    {
        if constexpr ( N == point_inputs )
        {
            return D::variable( time_of( d, u, point ), 12 );
        }
        else
        {
            return D{ time_of( d, u, point ) };
        }
    }();
    const auto r = scaled_rates( yd, ld, d.setup.transfer.model, d.p0, d.m0, u.phi.empty() ? nullptr : &phi, &time );
    Eigen::Matrix< double, 6, point_inputs > out = Eigen::Matrix< double, 6, point_inputs >::Zero();
    for ( int c = 0; c < 6; ++c )
    {
        for ( std::size_t k = 0; k < N; ++k )
        {
            out( c, static_cast< Eigen::Index >( k ) ) = r[c].d[k];
        }
    }
    return out;
}

[[nodiscard]] inline Eigen::Matrix< double, 6, point_inputs > rate_partials(
    const Data& d, const Unpacked& u, std::size_t point )
{
    return d.clocked() ? rate_partials_of< point_inputs >( d, u, point ) : rate_partials_of< 12 >( d, u, point );
}

// The second partials of nu^T rates at one point over ( state, costates, fraction, time (73) ), and its gradient; the
// time's row and column zero where the rates do not depend on it.
struct Curvature
{
    Eigen::Matrix< double, point_inputs, point_inputs > hessian;
    Eigen::Matrix< double, point_inputs, 1 > gradient;
};

template< std::size_t N >
[[nodiscard]] Curvature rate_curvature_of(
    const Data& d, const Unpacked& u, std::size_t point, const dynamics::AveragedState< double >& nu )
{
    using D = math::Dual< double, math::Static< N > >;
    using DD = math::Dual< D, math::Static< N > >;
    dynamics::AveragedState< DD > yd;
    dynamics::Costates< DD > ld;
    for ( int c = 0; c < 6; ++c )
    {
        const auto k = static_cast< std::size_t >( c );
        yd[c] = DD::variable( D::variable( u.y[point][c], k ), k );
    }
    for ( int c = 0; c < 5; ++c )
    {
        const std::size_t k = 6 + static_cast< std::size_t >( c );
        ld[c] = DD::variable( D::variable( u.lambda[point][c], k ), k );
    }
    const DD fraction = u.phi.empty() ? DD{ 0.0 } : DD::variable( D::variable( u.phi[point], 11 ), 11 );
    const DD time = [&]
    {
        if constexpr ( N == point_inputs )
        {
            return DD::variable( D::variable( time_of( d, u, point ), 12 ), 12 );
        }
        else
        {
            return DD{ time_of( d, u, point ) };
        }
    }();
    const auto r =
        scaled_rates( yd, ld, d.setup.transfer.model, d.p0, d.m0, u.phi.empty() ? nullptr : &fraction, &time );
    DD phi{ 0.0 };
    for ( int c = 0; c < 6; ++c )
    {
        phi = phi + nu[c] * r[c];
    }
    Curvature out{ .hessian = Eigen::Matrix< double, point_inputs, point_inputs >::Zero(),
                   .gradient = Eigen::Matrix< double, point_inputs, 1 >::Zero() };
    for ( std::size_t a = 0; a < N; ++a )
    {
        out.gradient[static_cast< Eigen::Index >( a )] = phi.v.d[a];
        for ( std::size_t b = 0; b < N; ++b )
        {
            out.hessian( static_cast< Eigen::Index >( a ), static_cast< Eigen::Index >( b ) ) = phi.d[a].d[b];
        }
    }
    return out;
}

[[nodiscard]] inline Curvature rate_curvature(
    const Data& d, const Unpacked& u, std::size_t point, const dynamics::AveragedState< double >& nu )
{
    return d.clocked() ? rate_curvature_of< point_inputs >( d, u, point, nu )
                       : rate_curvature_of< 12 >( d, u, point, nu );
}

// d lambda_k / d ( w_j, w_{j+1} ) = [ ( 1 - theta ) S_j, theta S_{j+1} ].
[[nodiscard]] inline Eigen::Matrix< double, 5, 8 > costate_partials( const Unpacked& u, std::size_t j, double theta )
{
    Eigen::Matrix< double, 5, 8 > l;
    l.leftCols< 4 >() = ( 1.0 - theta ) * u.nodes[j].first;
    l.rightCols< 4 >() = theta * u.nodes[j + 1].first;
    return l;
}

using Triplets = std::vector< Eigen::Triplet< double > >;

// (90): a Sun row's second partials over its 13 inputs and its gradient.
[[nodiscard]] inline Curvature sun_curvature_at(
    const Data& d, const Unpacked& u, std::size_t c, const PlaceInputs& in )
{
    using D = math::Dual< double, math::Static< point_inputs > >;
    using DD = math::Dual< D, math::Static< point_inputs > >;
    const auto seeded = []( double v, std::size_t n ) { return DD::variable( D::variable( v, n ), n ); };
    dynamics::AveragedState< DD > y;
    dynamics::Costates< DD > lambda;
    for ( int i = 0; i < 6; ++i )
    {
        y[i] = seeded( in.y[i], static_cast< std::size_t >( i ) );
    }
    for ( int i = 0; i < 5; ++i )
    {
        lambda[i] = seeded( in.lambda[i], 6 + static_cast< std::size_t >( i ) );
    }
    const DD v =
        sun_row( d, d.setup.transfer.path[c], !u.phi.empty(), y, lambda, seeded( in.phi, 11 ), seeded( in.t, 12 ) );
    Curvature out{ .hessian = Eigen::Matrix< double, point_inputs, point_inputs >::Zero(),
                   .gradient = Eigen::Matrix< double, point_inputs, 1 >::Zero() };
    for ( std::size_t a = 0; a < point_inputs; ++a )
    {
        out.gradient[static_cast< Eigen::Index >( a )] = v.v.d[a];
        for ( std::size_t b = 0; b < point_inputs; ++b )
        {
            out.hessian( static_cast< Eigen::Index >( a ), static_cast< Eigen::Index >( b ) ) = v.d[a].d[b];
        }
    }
    return out;
}

// (91), revision 31: a place's row's second partials over its 13 inputs and its gradient (a function of the state: its
// six alone).
[[nodiscard]] inline Curvature place_curvature_at(
    const Data& d, const Unpacked& u, std::size_t c, const PlaceInputs& in )
{
    const PathFunction function = d.setup.transfer.path[c].function;
    if ( function == PathFunction::SunAngle )
    {
        return sun_curvature_at( d, u, c, in );
    }
    using D6 = math::Dual< double, math::Static< 6 > >;
    using DD6 = math::Dual< D6, math::Static< 6 > >;
    dynamics::AveragedState< DD6 > x;
    for ( int i = 0; i < 6; ++i )
    {
        const auto n = static_cast< std::size_t >( i );
        x[i] = DD6::variable( D6::variable( in.y[i], n ), n );
    }
    x[0] = x[0] * d.p0;
    const DD6 v = path_value( function, x );
    Curvature out{ .hessian = Eigen::Matrix< double, point_inputs, point_inputs >::Zero(),
                   .gradient = Eigen::Matrix< double, point_inputs, 1 >::Zero() };
    for ( std::size_t a = 0; a < 6; ++a )
    {
        out.gradient[static_cast< Eigen::Index >( a )] = v.v.d[a];
        for ( std::size_t b = 0; b < 6; ++b )
        {
            out.hessian( static_cast< Eigen::Index >( a ), static_cast< Eigen::Index >( b ) ) = v.d[a].d[b];
        }
    }
    return out;
}

// (90): the unknowns a row of some points' inputs (13 each, in the points' order) and, `with_duration`, of the phase's
// duration (the last input) reads: each unknown with its column of d inputs / d unknown (the state; the costates
// through their two nodes; the fraction through its weights; the time linear in the durations). An unknown may come
// more than once.
using InputColumns = std::vector< std::pair< Eigen::Index, Eigen::VectorXd > >;

[[nodiscard]] inline InputColumns input_columns(
    const Data& d, const Unpacked& u, std::span< const std::size_t > points, bool with_duration )
{
    const auto width = static_cast< Eigen::Index >( point_inputs * points.size() + ( with_duration ? 1 : 0 ) );
    const auto unit = [width]( Eigen::Index i )
    {
        Eigen::VectorXd v = Eigen::VectorXd::Zero( width );
        v[i] = 1.0;
        return v;
    };
    InputColumns out;
    for ( std::size_t n = 0; n < points.size(); ++n )
    {
        const std::size_t k = points[n];
        const auto base = static_cast< Eigen::Index >( point_inputs * n );
        for ( int s = 0; s < 6 && d.state( k ) >= 0; ++s )
        {
            out.emplace_back( d.state( k ) + s, unit( base + s ) );
        }
        if ( d.law() )
        {
            const auto [j, theta] = d.segment( k );
            const Eigen::Matrix< double, 5, 8 > l = costate_partials( u, j, theta );
            for ( int s = 0; s < 8; ++s )
            {
                Eigen::VectorXd v = Eigen::VectorXd::Zero( width );
                v.segment< 5 >( base + 6 ) = l.col( s );
                out.emplace_back( s < 4 ? d.w( j ) + s : d.w( j + 1 ) + ( s - 4 ), std::move( v ) );
            }
        }
        for ( const auto& [index, share] : d.fraction_weights( k ) )
        {
            out.emplace_back( index, share * unit( base + 11 ) );
        }
        out.emplace_back( d.duration(), d.share( k ) * unit( base + 12 ) );
        for ( const Eigen::Index earlier : d.earlier )
        {
            out.emplace_back( earlier, unit( base + 12 ) );
        }
    }
    if ( with_duration )
    {
        out.emplace_back( d.duration(), unit( width - 1 ) );
    }
    return out;
}

// A row's Jacobian entries from its gradient over the inputs.
inline void input_entries( const InputColumns& columns, Eigen::Index row, const Eigen::VectorXd& g, Triplets& e )
{
    for ( const auto& [unknown, column] : columns )
    {
        if ( const double v = column.dot( g ); v != 0.0 )
        {
            e.emplace_back( row, unknown, v );
        }
    }
}

// (90), revision 30: an interior place's 13 inputs over its interval's ends' inputs and the duration (13 x 27): the
// Hermite state through the ends' states and their rates (their partials F, the step h T), the rest linear in tau.
using InteriorMap = Eigen::Matrix< double, point_inputs, 2 * point_inputs + 1 >;

[[nodiscard]] inline InteriorMap interior_map(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f,
    const std::vector< Eigen::Matrix< double, 6, point_inputs > >& partials, std::size_t i, double tau )
{
    const Hermite b = hermite( tau );
    const double step = d.h() * u.duration;
    const std::size_t k0 = 2 * i;
    const std::size_t k1 = 2 * i + 2;
    InteriorMap a = InteriorMap::Zero();
    a.block< 6, 6 >( 0, 0 ) += b.c0 * Eigen::Matrix< double, 6, 6 >::Identity();
    a.block< 6, point_inputs >( 0, 0 ) += b.d0 * step * partials[k0];
    a.block< 6, 6 >( 0, point_inputs ) += b.c1 * Eigen::Matrix< double, 6, 6 >::Identity();
    a.block< 6, point_inputs >( 0, point_inputs ) += b.d1 * step * partials[k1];
    a.block< 6, 1 >( 0, 2 * point_inputs ) = d.h() * ( b.d0 * f[k0] + b.d1 * f[k1] );
    constexpr auto inputs = static_cast< Eigen::Index >( point_inputs );
    for ( Eigen::Index c = 6; c < inputs; ++c ) // the costates, the fraction and the time, linear
    {
        a( c, c ) = 1.0 - tau;
        a( c, inputs + c ) = tau;
    }
    return a;
}

// The Sun's rows at the points: their Jacobian entries.
inline void sun_entries( const Data& d, const Unpacked& u, std::size_t q, Triplets& e )
{
    const auto [c, k] = d.paths[q];
    const std::array< std::size_t, 1 > points{ k };
    input_entries(
        input_columns( d, u, points, false ), d.path_row( q ), sun_gradient( d, u, c, place_inputs_at( d, u, k ) ), e );
}

// (90), (91): the interior rows' Jacobian entries, through their ends' rates.
inline void interior_entries(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f,
    const std::vector< Eigen::Matrix< double, 6, point_inputs > >& partials, Triplets& e )
{
    for ( std::size_t q = 0; q < d.interior.size(); ++q )
    {
        const auto& place = d.interior[q];
        const std::array< std::size_t, 2 > points{ 2 * place.interval, 2 * place.interval + 2 };
        const InteriorMap a = interior_map( d, u, f, partials, place.interval, place.tau );
        const Eigen::VectorXd g =
            a.transpose() *
            place_gradient( d, u, place.constraint, place_inputs_inside( d, u, f, place.interval, place.tau ) );
        input_entries( input_columns( d, u, points, true ), d.interior_row( q ), g, e );
    }
}

// Spec 0029 (35), revision 13: the lifted rows' Jacobian entries: their slots of a point's inputs, or of the interior
// map's (through the ends' inputs, their rates and the duration), less their own unknowns.
inline void lift_entries(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f,
    const std::vector< Eigen::Matrix< double, 6, point_inputs > >& partials, Triplets& e )
{
    constexpr auto inputs = static_cast< Eigen::Index >( point_inputs );
    for ( std::size_t q = 0; q < d.lifts.size(); ++q )
    {
        const Data::Lift& l = d.lifts[q];
        const Eigen::Index row = d.lift_row( q );
        if ( l.at_point() )
        {
            const std::array< std::size_t, 1 > points{ l.point };
            const InputColumns columns = input_columns( d, u, points, false );
            for ( std::size_t r = 0; r < d.lift_width(); ++r )
            {
                const Eigen::VectorXd g =
                    Eigen::VectorXd::Unit( inputs, static_cast< Eigen::Index >( lifted_inputs[r] ) );
                input_entries( columns, row + static_cast< Eigen::Index >( r ), g, e );
            }
        }
        else
        {
            const std::array< std::size_t, 2 > points{ 2 * l.interval, 2 * l.interval + 2 };
            const InteriorMap a = interior_map( d, u, f, partials, l.interval, l.tau );
            const InputColumns columns = input_columns( d, u, points, true );
            for ( std::size_t r = 0; r < d.lift_width(); ++r )
            {
                const Eigen::VectorXd g = a.row( static_cast< Eigen::Index >( lifted_inputs[r] ) ).transpose();
                input_entries( columns, row + static_cast< Eigen::Index >( r ), g, e );
            }
        }
        for ( std::size_t r = 0; r < d.lift_width(); ++r )
        {
            const auto o = static_cast< Eigen::Index >( r );
            e.emplace_back( row + o, d.lift( q ) + o, -1.0 );
        }
    }
}

// The Jacobian's parts. The identity parts of the defects and their column of T.
inline void defect_entries( const Data& d, const std::vector< dynamics::AveragedState< double > >& f, Triplets& e )
{
    const double h = d.h();
    const auto state_entry = [&]( Eigen::Index row, std::size_t k, int c, double v )
    {
        if ( d.state( k ) >= 0 )
        {
            e.emplace_back( row, d.state( k ) + c, v );
        }
    };
    for ( std::size_t i = 0; i < d.intervals(); ++i )
    {
        const std::size_t a = 2 * i;
        const Eigen::Index row = d.row( i );
        for ( int c = 0; c < 6; ++c )
        {
            state_entry( row + c, a + 2, c, 1.0 );
            state_entry( row + c, a, c, -1.0 );
            state_entry( row + 6 + c, a + 1, c, 1.0 );
            state_entry( row + 6 + c, a, c, -0.5 );
            state_entry( row + 6 + c, a + 2, c, -0.5 );
            e.emplace_back( row + c, d.duration(), -( h / 6.0 ) * ( f[a][c] + 4.0 * f[a + 1][c] + f[a + 2][c] ) );
            e.emplace_back( row + 6 + c, d.duration(), -( h / 8.0 ) * ( f[a][c] - f[a + 2][c] ) );
        }
    }
}

// Point k's rates' partials, weighted, into one defect's six rows.
inline void rate_entries(
    const Data& d, std::size_t k, std::size_t j, Eigen::Index row, double weight,
    const Eigen::Matrix< double, 6, point_inputs >& partials, const Eigen::Matrix< double, 6, 8 >& by_w, Triplets& e )
{
    const auto phi = d.fraction_weights( k );
    for ( int c = 0; c < 6; ++c )
    {
        for ( int s = 0; s < 6 && d.state( k ) >= 0; ++s )
        {
            e.emplace_back( row + c, d.state( k ) + s, weight * partials( c, s ) );
        }
        for ( int s = 0; s < 4 && d.law(); ++s )
        {
            e.emplace_back( row + c, d.w( j ) + s, weight * by_w( c, s ) );
            e.emplace_back( row + c, d.w( j + 1 ) + s, weight * by_w( c, 4 + s ) );
        }
        for ( const auto& [index, share] : phi )
        {
            e.emplace_back( row + c, index, weight * share * partials( c, 11 ) );
        }
        // (73): the time's column on the phase's T (s_k of it) and on each earlier phase's.
        if ( d.clocked() )
        {
            const double v = weight * partials( c, 12 );
            e.emplace_back( row + c, d.duration(), d.share( k ) * v );
            for ( const Eigen::Index earlier : d.earlier )
            {
                e.emplace_back( row + c, earlier, v );
            }
        }
    }
}

// The targets' rows (from `row`) on the end's state (its unknowns from `end`) and on the durations whose sum is the
// total T (a drifting target, 40): a lone phase's one, or every phase's (46).
inline void target_entries(
    const TransferTarget& target, const dynamics::AveragedState< double >& y, double p0, double m0, double total,
    Eigen::Index end, const std::vector< Eigen::Index >& durations, Eigen::Index row, Triplets& e )
{
    dynamics::AveragedState< D7 > x;
    for ( int c = 0; c < 6; ++c )
    {
        x[c] = D7::variable( y[c], static_cast< std::size_t >( c ) );
    }
    x[0] = x[0] * p0;
    x[5] = x[5] * m0;
    const auto targets = transfer_targets( target, x, D7::variable( total, 6 ) );
    for ( std::size_t r = 0; r < targets.size(); ++r )
    {
        const Eigen::Index at = row + static_cast< Eigen::Index >( r );
        for ( int c = 0; c < 6; ++c )
        {
            e.emplace_back( at, end + c, targets[r].d[static_cast< std::size_t >( c )] );
        }
        for ( const Eigen::Index t : durations )
        {
            if ( targets[r].d[6] != 0.0 )
            {
                e.emplace_back( at, t, targets[r].d[6] );
            }
        }
    }
}

using Partials = std::vector< Eigen::Matrix< double, 6, point_inputs > >;

// Spec 0029 increment 2: a point's inputs for a batch (73).
[[nodiscard]] inline dynamics::AveragedPoint batch_point( const Data& d, const Unpacked& u, std::size_t k )
{
    dynamics::AveragedPoint out;
    for ( std::size_t c = 0; c < 6; ++c )
    {
        out.inputs[c] = u.y[k][static_cast< Eigen::Index >( c )];
    }
    for ( std::size_t c = 0; c < 5; ++c )
    {
        out.inputs[6 + c] = u.lambda[k][static_cast< Eigen::Index >( c )];
    }
    out.inputs[11] = u.phi.empty() ? d.setup.transfer.model.fraction : u.phi[k]; // spec 0029 increment 5
    out.inputs[12] = time_of( d, u, k );
    return out;
}

[[nodiscard]] inline Error batch_error( const Error& e )
{
    return error( std::format( "the points' batch: {} (spec 0029 increment 2)", e.message ) );
}

// The points' rate partials: on the setup's batch where it has one (spec 0029 increment 2), else over the threads.
[[nodiscard]] inline std::expected< Partials, Error > point_partials( const Data& d, const Unpacked& u )
{
    Partials out( d.points() );
    if ( d.setup.batch == nullptr )
    {
        for_points( d.points(), d.setup.threads, [&]( std::size_t k ) { out[k] = rate_partials( d, u, k ); } );
        return out;
    }
    std::vector< dynamics::AveragedPoint > points( d.points() );
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        points[k] = batch_point( d, u, k );
    }
    std::vector< dynamics::AveragedPointPartials > blocks( d.points() );
    if ( auto r =
             d.setup.batch->partials( d.setup.transfer.model, d.p0, d.m0, d.clocked(), !u.phi.empty(), points, blocks );
         !r )
    {
        return std::unexpected{ batch_error( r.error() ) };
    }
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        out[k] =
            Eigen::Map< const Eigen::Matrix< double, 6, point_inputs, Eigen::RowMajor > >( blocks[k].jacobian.data() );
    }
    return out;
}

// The phase's part of the Jacobian: its defects' rows on its points' states (point 0's where it is an unknown), its
// nodes' w, its fractions and its T; the points' rate partials given.
inline void phase_entries(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f,
    const Partials& partials, Triplets& e )
{
    defect_entries( d, f, e );
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        std::size_t j = 0;
        Eigen::Matrix< double, 6, 8 > by_w = Eigen::Matrix< double, 6, 8 >::Zero();
        if ( d.law() )
        {
            const auto [node, theta] = d.segment( k );
            j = node;
            by_w = partials[k].middleCols< 5 >( 6 ) * costate_partials( u, j, theta );
        }
        for ( const std::size_t i : intervals_of( d, k ) )
        {
            const Coefficients q = coefficients( k, i, d.h() );
            const Eigen::Index row = d.row( i );
            rate_entries( d, k, j, row, q.simpson * u.duration, partials[k], by_w, e );
            if ( q.hermite != 0.0 )
            {
                rate_entries( d, k, j, row + 6, q.hermite * u.duration, partials[k], by_w, e );
            }
        }
    }
}

// The same, the partials over the threads (the phases and the hybrid transfer).
inline void phase_entries(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f, Triplets& e )
{
    Partials partials( d.points() );
    for_points( d.points(), d.setup.threads, [&]( std::size_t k ) { partials[k] = rate_partials( d, u, k ); } );
    phase_entries( d, u, f, partials, e );
}

// (82): the path rows on their points' states.
inline void path_entries( const Data& d, const Unpacked& u, Triplets& e )
{
    using D6 = math::Dual< double, math::Static< 6 > >;
    for ( std::size_t q = 0; q < d.paths.size(); ++q )
    {
        const auto [c, k] = d.paths[q];
        if ( d.setup.transfer.path[c].function == PathFunction::SunAngle )
        {
            sun_entries( d, u, q, e );
            continue;
        }
        dynamics::AveragedState< D6 > x;
        for ( int i = 0; i < 6; ++i )
        {
            x[i] = D6::variable( u.y[k][i], static_cast< std::size_t >( i ) );
        }
        x[0] = x[0] * d.p0;
        const D6 v = path_value( d.setup.transfer.path[c].function, x );
        for ( int i = 0; i < 6; ++i )
        {
            const double partial = v.d[static_cast< std::size_t >( i )];
            if ( partial != 0.0 )
            {
                e.emplace_back( d.path_row( q ), d.state( k ) + i, partial );
            }
        }
    }
}

// The sparse Jacobian of a lone phase's constraints (the points' rate partials given).
[[nodiscard]] inline SparseMatrix jacobian(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f,
    const Partials& partials )
{
    Triplets e;
    e.reserve( 12 * d.intervals() * 40 );
    phase_entries( d, u, f, partials, e );
    target_entries(
        d.setup.transfer.target, u.y.back(), d.p0, d.m0, u.duration, d.state( d.points() - 1 ), { d.duration() },
        d.target_row( 0 ), e );
    if ( d.timed() )
    {
        e.emplace_back( d.duration_row(), d.duration(), 1.0 );
    }
    if ( const auto& given = d.setup.transfer.start; d.starts > 0 && given ) // (56)
    {
        target_entries( *given, u.y.front(), d.p0, d.m0, 0.0, d.state( 0 ), {}, d.start_row( 0 ), e );
        e.emplace_back( d.start_row( d.starts - 1 ), d.state( 0 ) + 5, 1.0 );
    }
    path_entries( d, u, e );
    interior_entries( d, u, f, partials, e );
    lift_entries( d, u, f, partials, e );
    for ( std::size_t j = 0; j < d.slacks.size(); ++j ) // (58)
    {
        e.emplace_back( static_cast< Eigen::Index >( d.slacks[j].row ), d.slack( j ), -1.0 );
    }
    SparseMatrix out( d.equations(), d.unknowns() );
    out.setFromTriplets( e.begin(), e.end() );
    return out;
}

// An entry of the lower triangle (r, c in either order), where it is not zero.
inline void lower_entry( Triplets& e, Eigen::Index r, Eigen::Index c, double v )
{
    if ( v != 0.0 )
    {
        e.emplace_back( std::max( r, c ), std::min( r, c ), v );
    }
}

// (73): the time's terms of T nu_k^T f_k( t_k ), t_k = t_q + s_k T: on the phase's T, the point's state, its nodes' w
// and its fractions, and the earlier phases' durations (whose sum is t_q).
inline void time_curvature( const Data& d, const Unpacked& u, const std::vector< Curvature >& curvature, Triplets& e )
{
    const double t = u.duration;
    const Eigen::Index own = d.duration();
    const auto lower = [&e]( Eigen::Index r, Eigen::Index c, double v ) { lower_entry( e, r, c, v ); };
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        const Curvature& q = curvature[k];
        const double s = d.share( k );
        const double gt = q.gradient[12];
        const double htt = q.hessian( 12, 12 );
        // d2 / dT2 of T nu f( t_q + s T ) = 2 s nu f_t + T s^2 nu f_tt; against an earlier duration nu f_t + T s nu
        // f_tt, and between two earlier ones T nu f_tt.
        lower( own, own, 2.0 * s * gt + t * s * s * htt );
        for ( std::size_t p = 0; p < d.earlier.size(); ++p )
        {
            lower( d.earlier[p], own, gt + t * s * htt );
            for ( std::size_t r = 0; r <= p; ++r )
            {
                lower( d.earlier[p], d.earlier[r], t * htt );
            }
        }
        // The point's state, its nodes' w and its fractions: against T, s_k of the time's; against an earlier duration,
        // the time's.
        const auto against = [&]( Eigen::Index column, double v )
        {
            lower( own, column, t * s * v );
            for ( const Eigen::Index earlier : d.earlier )
            {
                lower( earlier, column, t * v );
            }
        };
        const Eigen::Index sk = d.state( k );
        for ( int a = 0; a < 6 && sk >= 0; ++a )
        {
            against( sk + a, q.hessian( a, 12 ) );
        }
        if ( d.law() )
        {
            const auto [j, theta] = d.segment( k );
            const Eigen::Matrix< double, 8, 1 > h_wt =
                costate_partials( u, j, theta ).transpose() * q.hessian.block< 5, 1 >( 6, 12 );
            for ( int a = 0; a < 4; ++a )
            {
                against( d.w( j ) + a, h_wt[a] );
                against( d.w( j + 1 ) + a, h_wt[4 + a] );
            }
        }
        for ( const auto& [index, weight] : d.fraction_weights( k ) )
        {
            against( index, weight * q.hessian( 11, 12 ) );
        }
    }
}

// (22): the Lagrangian's Hessian, the lower triangle. The objective (T, or the final mass) is linear; the defects add,
// per point, the second partials of T nu_k^T f_k over the point's state, its two nodes' w, its fractions and T (a
// phase's part, its multipliers among y's); the targets theirs over the last point and T (40).
// NOLINTBEGIN(readability-function-cognitive-complexity): the blocks' parts in order
// The weights nu_k of point k's rates in the Lagrangian: its defects' multipliers times their coefficients.
[[nodiscard]] inline std::vector< dynamics::AveragedState< double > > rate_weights(
    const Data& d, const Eigen::VectorXd& y )
{
    std::vector< dynamics::AveragedState< double > > nu( d.points(), dynamics::AveragedState< double >::Zero() );
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        for ( const std::size_t i : intervals_of( d, k ) )
        {
            const Coefficients q = coefficients( k, i, d.h() );
            const Eigen::Index row = d.row( i );
            nu[k] += q.simpson * y.segment< 6 >( row ) + q.hermite * y.segment< 6 >( row + 6 );
        }
    }
    return nu;
}

// The points' curvatures: on the setup's batch where it has one (spec 0029 increment 2), else over the threads.
[[nodiscard]] inline std::expected< std::vector< Curvature >, Error > point_curvature(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& nu )
{
    std::vector< Curvature > out( d.points() );
    if ( d.setup.batch == nullptr )
    {
        for_points( d.points(), d.setup.threads, [&]( std::size_t k ) { out[k] = rate_curvature( d, u, k, nu[k] ); } );
        return out;
    }
    std::vector< dynamics::AveragedPoint > points( d.points() );
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        points[k] = batch_point( d, u, k );
        for ( std::size_t c = 0; c < 6; ++c )
        {
            points[k].nu[c] = nu[k][static_cast< Eigen::Index >( c )];
        }
    }
    std::vector< dynamics::AveragedPointCurvature > blocks( d.points() );
    if ( auto r = d.setup.batch->curvature(
             d.setup.transfer.model, d.p0, d.m0, d.clocked(), !u.phi.empty(), points, blocks );
         !r )
    {
        return std::unexpected{ batch_error( r.error() ) };
    }
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        out[k].hessian = Eigen::Map< const Eigen::Matrix< double, point_inputs, point_inputs, Eigen::RowMajor > >(
            blocks[k].hessian.data() );
        out[k].gradient = Eigen::Map< const Eigen::Matrix< double, point_inputs, 1 > >( blocks[k].gradient.data() );
    }
    return out;
}

// The phase's part of the Lagrangian's Hessian, the points' curvatures given.
inline void phase_curvature( const Data& d, const Unpacked& u, const std::vector< Curvature >& curvature, Triplets& e )
{
    const double t = u.duration;
    const auto lower = [&e]( Eigen::Index r, Eigen::Index c, double v ) { lower_entry( e, r, c, v ); };
    for ( std::size_t k = 0; k < d.points(); ++k )
    {
        const Eigen::Index sk = d.state( k );
        if ( !d.law() ) // (46): a coast's point, its state and T alone
        {
            const Curvature& q = curvature[k];
            for ( int a = 0; a < 6 && sk >= 0; ++a )
            {
                for ( int b = 0; b <= a; ++b )
                {
                    lower( sk + a, sk + b, t * q.hessian( a, b ) );
                }
                lower( d.duration(), sk + a, q.gradient[a] );
            }
            continue;
        }
        const auto [j, theta] = d.segment( k );
        const Eigen::Matrix< double, 5, 8 > l = costate_partials( u, j, theta );
        const Curvature& q = curvature[k];
        const Eigen::Matrix< double, 6, 6 > h_yy = q.hessian.topLeftCorner< 6, 6 >();
        const Eigen::Matrix< double, 6, 8 > h_yw = q.hessian.block< 6, 5 >( 0, 6 ) * l;
        Eigen::Matrix< double, 8, 8 > h_ww = l.transpose() * q.hessian.block< 5, 5 >( 6, 6 ) * l;
        const Eigen::Matrix< double, 5, 1 > g_lambda = q.gradient.segment< 5 >( 6 );
        for ( int c = 0; c < 5; ++c )
        {
            h_ww.topLeftCorner< 4, 4 >() +=
                g_lambda[c] * ( 1.0 - theta ) * u.nodes[j].second[static_cast< std::size_t >( c )];
            h_ww.bottomRightCorner< 4, 4 >() +=
                g_lambda[c] * theta * u.nodes[j + 1].second[static_cast< std::size_t >( c )];
        }
        const Eigen::Matrix< double, 8, 1 > g_w = l.transpose() * g_lambda;
        // The unknowns of w_j and w_{j+1}, in order.
        std::array< Eigen::Index, 8 > w_index{};
        for ( int s = 0; s < 4; ++s )
        {
            w_index[static_cast< std::size_t >( s )] = d.w( j ) + s;
            w_index[4 + static_cast< std::size_t >( s )] = d.w( j + 1 ) + s;
        }
        if ( sk >= 0 )
        {
            for ( int a = 0; a < 6; ++a )
            {
                for ( int b = 0; b <= a; ++b )
                {
                    lower( sk + a, sk + b, t * h_yy( a, b ) );
                }
                for ( int b = 0; b < 8; ++b )
                {
                    lower( sk + a, w_index[static_cast< std::size_t >( b )], t * h_yw( a, b ) );
                }
                lower( d.duration(), sk + a, q.gradient[a] );
            }
        }
        for ( int a = 0; a < 8; ++a )
        {
            for ( int b = 0; b < 8; ++b )
            {
                const Eigen::Index ra = w_index[static_cast< std::size_t >( a )];
                const Eigen::Index rb = w_index[static_cast< std::size_t >( b )];
                if ( ra >= rb )
                {
                    lower( ra, rb, t * h_ww( a, b ) );
                }
            }
            lower( d.duration(), w_index[static_cast< std::size_t >( a )], g_w[a] );
        }
        // (37): the fraction's blocks, through its interpolation.
        const Eigen::Matrix< double, 8, 1 > h_wphi = l.transpose() * q.hessian.block< 5, 1 >( 6, 11 );
        const auto phi = d.fraction_weights( k );
        for ( const auto& [ia, wa] : phi )
        {
            for ( int a = 0; a < 6 && sk >= 0; ++a )
            {
                lower( sk + a, ia, t * wa * q.hessian( a, 11 ) );
            }
            for ( int a = 0; a < 8; ++a )
            {
                lower( w_index[static_cast< std::size_t >( a )], ia, t * wa * h_wphi[a] );
            }
            for ( const auto& [ib, wb] : phi )
            {
                if ( ia >= ib )
                {
                    lower( ia, ib, t * wa * wb * q.hessian( 11, 11 ) );
                }
            }
            lower( d.duration(), ia, wa * q.gradient[11] );
        }
    }
    if ( d.clocked() ) // (73)
    {
        time_curvature( d, u, curvature, e );
    }
}

// The same, the curvatures over the threads (the phases and the hybrid transfer).
inline void phase_curvature( const Data& d, const Unpacked& u, const Eigen::VectorXd& y, Triplets& e )
{
    const auto nu = rate_weights( d, y );
    std::vector< Curvature > curvature( d.points() );
    for_points(
        d.points(), d.setup.threads, [&]( std::size_t k ) { curvature[k] = rate_curvature( d, u, k, nu[k] ); } );
    phase_curvature( d, u, curvature, e );
}

// The targets' second partials on the end's state (its unknowns from `end`) and the durations whose sum is the total T,
// weighted by their multipliers (y's from `row`).
inline void target_curvature(
    const TransferTarget& target, const dynamics::AveragedState< double >& y_end, double p0, double m0, double total,
    Eigen::Index end, const std::vector< Eigen::Index >& durations, const Eigen::VectorXd& y, Eigen::Index row,
    Triplets& e )
{
    dynamics::AveragedState< DD7 > x;
    for ( int c = 0; c < 6; ++c )
    {
        const auto k = static_cast< std::size_t >( c );
        x[c] = DD7::variable( D7::variable( y_end[c], k ), k );
    }
    x[0] = x[0] * p0;
    x[5] = x[5] * m0;
    const DD7 duration = DD7::variable( D7::variable( total, 6 ), 6 );
    const auto targets = transfer_targets( target, x, duration );
    DD7 weighted{ 0.0 };
    for ( std::size_t r = 0; r < targets.size(); ++r )
    {
        weighted = weighted + y[row + static_cast< Eigen::Index >( r )] * targets[r];
    }
    for ( std::size_t a = 0; a < 6; ++a )
    {
        for ( std::size_t b = 0; b <= a; ++b )
        {
            lower_entry(
                e, end + static_cast< Eigen::Index >( a ), end + static_cast< Eigen::Index >( b ), weighted.d[a].d[b] );
        }
    }
    for ( std::size_t p = 0; p < durations.size(); ++p )
    {
        for ( std::size_t b = 0; b < 6; ++b )
        {
            lower_entry( e, durations[p], end + static_cast< Eigen::Index >( b ), weighted.d[6].d[b] );
        }
        for ( std::size_t q = 0; q <= p; ++q )
        {
            lower_entry( e, durations[p], durations[q], weighted.d[6].d[6] );
        }
    }
}

// (82): the path rows' second partials on their points' states, weighted by their multipliers.
inline void path_curvature( const Data& d, const Unpacked& u, const Eigen::VectorXd& y, Triplets& e )
{
    using D6 = math::Dual< double, math::Static< 6 > >;
    using DD6 = math::Dual< D6, math::Static< 6 > >;
    for ( std::size_t q = 0; q < d.paths.size(); ++q )
    {
        const double weight = y[d.path_row( q )];
        const auto [c, k] = d.paths[q];
        if ( weight == 0.0 || d.setup.transfer.path[c].function == PathFunction::SunAngle ) // (90): in the points'
        {
            continue;
        }
        dynamics::AveragedState< DD6 > x;
        for ( int i = 0; i < 6; ++i )
        {
            const auto n = static_cast< std::size_t >( i );
            x[i] = DD6::variable( D6::variable( u.y[k][i], n ), n );
        }
        x[0] = x[0] * d.p0;
        const DD6 v = path_value( d.setup.transfer.path[c].function, x );
        const Eigen::Index at = d.state( k );
        for ( std::size_t a = 0; a < 6; ++a )
        {
            for ( std::size_t b = 0; b <= a; ++b )
            {
                lower_entry(
                    e, at + static_cast< Eigen::Index >( a ), at + static_cast< Eigen::Index >( b ),
                    weight * v.d[a].d[b] );
            }
        }
    }
}

inline void node_curvature(
    const Data& d, const Unpacked& u, std::span< const std::size_t > points, const Eigen::VectorXd& nodes,
    Triplets& e );

// A row's second partials over the inputs, h, on the unknowns (J^T h J), and the costates' gradient `nodes` (13 a
// point, the costates' slots read) times their nodes' second partials (the stereographic map's curvature).
inline void input_curvature(
    const Data& d, const Unpacked& u, std::span< const std::size_t > points, const InputColumns& columns,
    const Eigen::MatrixXd& h, const Eigen::VectorXd& nodes, Triplets& e )
{
    for ( std::size_t a = 0; a < columns.size(); ++a )
    {
        const Eigen::VectorXd ha = h * columns[a].second;
        for ( std::size_t b = 0; b <= a; ++b )
        {
            const double v = columns[b].second.dot( ha );
            const bool twice = a != b && columns[a].first == columns[b].first; // the same unknown by two inputs
            lower_entry( e, columns[a].first, columns[b].first, twice ? 2.0 * v : v );
        }
    }
    node_curvature( d, u, points, nodes, e );
}

// The costates' gradient `nodes` (13 a point, the costates' slots read) times their nodes' second partials (the
// stereographic map's curvature).
inline void node_curvature(
    const Data& d, const Unpacked& u, std::span< const std::size_t > points, const Eigen::VectorXd& nodes, Triplets& e )
{
    for ( std::size_t n = 0; n < points.size() && d.law(); ++n )
    {
        const auto [j, theta] = d.segment( points[n] );
        const Eigen::Matrix< double, 5, 1 > g =
            nodes.segment< 5 >( static_cast< Eigen::Index >( point_inputs * n ) + 6 );
        Eigen::Matrix4d first = Eigen::Matrix4d::Zero();
        Eigen::Matrix4d second = Eigen::Matrix4d::Zero();
        for ( int c = 0; c < 5; ++c )
        {
            first += g[c] * ( 1.0 - theta ) * u.nodes[j].second[static_cast< std::size_t >( c )];
            second += g[c] * theta * u.nodes[j + 1].second[static_cast< std::size_t >( c )];
        }
        for ( int a = 0; a < 4; ++a )
        {
            for ( int b = 0; b <= a; ++b )
            {
                lower_entry( e, d.w( j ) + a, d.w( j ) + b, first( a, b ) );
                lower_entry( e, d.w( j + 1 ) + a, d.w( j + 1 ) + b, second( a, b ) );
            }
        }
    }
}

// (90): the Sun's rows' second partials, weighted by their multipliers, on the unknowns (no factor of the duration,
// as the defects have). At the points: J^T H J over the point's inputs and the costates' nodes. Inside the intervals
// (revision 30; (91): every path constraint's places there): A^T H A over the ends' inputs and the duration
// (interior_map), the nodes' curvature by the row's own costates' partials; the rest of its second partials, through
// the ends' rates, is in the rates' curvature (interior_weights adds the row's weights to their nu).
inline void sun_curvature( const Data& d, const Unpacked& u, const Eigen::VectorXd& y, Triplets& e )
{
    for ( std::size_t q = 0; q < d.paths.size() && d.law() && d.sun_paths(); ++q )
    {
        const auto [c, k] = d.paths[q];
        const double weight = y[d.path_row( q )];
        if ( weight == 0.0 || d.setup.transfer.path[c].function != PathFunction::SunAngle )
        {
            continue;
        }
        const Curvature h = sun_curvature_at( d, u, c, place_inputs_at( d, u, k ) );
        const std::array< std::size_t, 1 > points{ k };
        input_curvature(
            d, u, points, input_columns( d, u, points, false ), weight * Eigen::MatrixXd( h.hessian ),
            weight * Eigen::VectorXd( h.gradient ), e );
    }
    if ( d.interior.empty() )
    {
        return;
    }
    const auto f = rates( d, u );
    Partials partials( d.points() );
    for_points( d.points(), d.setup.threads, [&]( std::size_t k ) { partials[k] = rate_partials( d, u, k ); } );
    for ( std::size_t q = 0; q < d.interior.size(); ++q )
    {
        const double weight = y[d.interior_row( q )];
        if ( weight == 0.0 )
        {
            continue;
        }
        const auto& place = d.interior[q];
        const std::array< std::size_t, 2 > points{ 2 * place.interval, 2 * place.interval + 2 };
        const InteriorMap a = interior_map( d, u, f, partials, place.interval, place.tau );
        const Curvature h =
            place_curvature_at( d, u, place.constraint, place_inputs_inside( d, u, f, place.interval, place.tau ) );
        Eigen::VectorXd nodes = Eigen::VectorXd::Zero( 2 * point_inputs + 1 );
        nodes.segment< 5 >( 6 ) = weight * ( 1.0 - place.tau ) * h.gradient.segment< 5 >( 6 );
        nodes.segment< 5 >( point_inputs + 6 ) = weight * place.tau * h.gradient.segment< 5 >( 6 );
        input_curvature(
            d, u, points, input_columns( d, u, points, true ),
            weight * Eigen::MatrixXd( a.transpose() * h.hessian * a ), nodes, e );
    }
}

// (90), revision 30: the interior rows' share of the rates' weights nu: a row's state at tau holds d0 h T f( end 0 ) +
// d1 h T f( end 1 ), so its multiplier times d_e h times its state's partials weights end e's rates, whose curvature
// (times T, as the defects') then carries the row's second partials through the rates.
inline void interior_weights(
    const Data& d, const Unpacked& u, const Eigen::VectorXd& y, std::vector< dynamics::AveragedState< double > >& nu )
{
    if ( d.interior.empty() )
    {
        return;
    }
    const auto f = rates( d, u );
    for ( std::size_t q = 0; q < d.interior.size(); ++q )
    {
        const double weight = y[d.interior_row( q )];
        if ( weight == 0.0 )
        {
            continue;
        }
        const auto& place = d.interior[q];
        const Hermite b = hermite( place.tau );
        const Eigen::Matrix< double, point_inputs, 1 > g =
            place_gradient( d, u, place.constraint, place_inputs_inside( d, u, f, place.interval, place.tau ) );
        nu[2 * place.interval] += weight * b.d0 * d.h() * g.head< 6 >();
        nu[2 * place.interval + 2] += weight * b.d1 * d.h() * g.head< 6 >();
    }
}

// Spec 0029 (35), revision 13: the lifted rows' share of the rates' weights nu, as interior_weights': a state's slot
// inside an interval holds d0 h T f( end 0 ) + d1 h T f( end 1 ), its gradient a unit vector.
inline void lift_weights(
    const Data& d, const Eigen::VectorXd& y, std::vector< dynamics::AveragedState< double > >& nu )
{
    for ( std::size_t q = 0; q < d.lifts.size(); ++q )
    {
        const Data::Lift& l = d.lifts[q];
        if ( l.at_point() )
        {
            continue;
        }
        const Hermite b = hermite( l.tau );
        dynamics::AveragedState< double > g = dynamics::AveragedState< double >::Zero();
        g.head< 5 >() = y.segment< 5 >( d.lift_row( q ) );
        nu[2 * l.interval] += b.d0 * d.h() * g;
        nu[2 * l.interval + 2] += b.d1 * d.h() * g;
    }
}

// Spec 0029 (35): the lifted rows' second partials on the unknowns: the costates' slots by their nodes' curvature (the
// states' through the rates', lift_weights; the fraction linear).
inline void lift_curvature( const Data& d, const Unpacked& u, const Eigen::VectorXd& y, Triplets& e )
{
    constexpr auto inputs = static_cast< Eigen::Index >( point_inputs );
    for ( std::size_t q = 0; q < d.lifts.size() && d.law(); ++q )
    {
        const Data::Lift& l = d.lifts[q];
        const Eigen::Matrix< double, 5, 1 > g = y.segment< 5 >( d.lift_row( q ) + 5 );
        if ( g.isZero( 0.0 ) )
        {
            continue;
        }
        if ( l.at_point() )
        {
            const std::array< std::size_t, 1 > points{ l.point };
            Eigen::VectorXd nodes = Eigen::VectorXd::Zero( inputs );
            nodes.segment< 5 >( 6 ) = g;
            node_curvature( d, u, points, nodes, e );
            continue;
        }
        const std::array< std::size_t, 2 > points{ 2 * l.interval, 2 * l.interval + 2 };
        Eigen::VectorXd nodes = Eigen::VectorXd::Zero( 2 * inputs + 1 );
        nodes.segment< 5 >( 6 ) = ( 1.0 - l.tau ) * g;
        nodes.segment< 5 >( inputs + 6 ) = l.tau * g;
        node_curvature( d, u, points, nodes, e );
    }
}

// The Lagrangian's Hessian of a lone phase (the points' curvatures given).
[[nodiscard]] inline SparseMatrix hessian(
    const Data& d, const Unpacked& u, const Eigen::VectorXd& y, const std::vector< Curvature >& curvature )
{
    Triplets e;
    phase_curvature( d, u, curvature, e );
    target_curvature(
        d.setup.transfer.target, u.y.back(), d.p0, d.m0, u.duration, d.state( d.points() - 1 ), { d.duration() }, y,
        d.target_row( 0 ), e );
    if ( const auto& given = d.setup.transfer.start; d.starts > 0 && given ) // (56): the mass's row is linear
    {
        target_curvature( *given, u.y.front(), d.p0, d.m0, 0.0, d.state( 0 ), {}, y, d.start_row( 0 ), e );
    }
    path_curvature( d, u, y, e );
    sun_curvature( d, u, y, e );
    lift_curvature( d, u, y, e );
    SparseMatrix out( d.unknowns(), d.unknowns() );
    if ( out.rows() > 0 ) // clang's analyzer otherwise follows an empty matrix into Eigen's alloca of no elements
    {
        out.setFromTriplets( e.begin(), e.end() );
    }
    return out;
}
// NOLINTEND(readability-function-cognitive-complexity)

// (83), (90): a Sun row's excursion below its angle at tau inside interval i, the state y there on the interval's
// cubic Hermite, the law, the fraction and the time linear.
[[nodiscard]] inline double sun_excursion(
    const Data& d, const Unpacked& u, std::size_t c, std::size_t i, double tau,
    const dynamics::AveragedState< double >& y )
{
    const PlaceInputs a = place_inputs_at( d, u, 2 * i );
    const PlaceInputs b = place_inputs_at( d, u, 2 * i + 2 );
    const double angle = path_quantity(
        PathFunction::SunAngle, sun_value(
                                    d, u, c,
                                    PlaceInputs{ .y = y,
                                                 .lambda = ( 1.0 - tau ) * a.lambda + tau * b.lambda,
                                                 .phi = ( 1.0 - tau ) * a.phi + tau * b.phi,
                                                 .t = ( 1.0 - tau ) * a.t + tau * b.t } ) );
    return d.setup.transfer.path[c].min - angle;
}

// (83): each path constraint's worst excursion beyond its range (km; e; rad) on the intervals' cubic Hermite
// interpolants (through the ends' states and rates), at each interval's sixteenths other than its points; (91), a
// constraint with places of its own at its points too (a given start's aside, for a function of the state).
// Constraint c's excursion beyond its range at sixteenth j of interval i, y the interpolant there; 0 at a point with
// its own row, or the given start.
[[nodiscard]] inline double place_excursion(
    const Data& d, const Unpacked& u, std::size_t c, std::size_t i, int j, const dynamics::AveragedState< double >& y )
{
    const PathConstraint& con = d.setup.transfer.path[c];
    const bool sun = con.function == PathFunction::SunAngle;
    if ( j % 8 == 0 && ( con.places.empty() || ( i == 0 && j == 0 && d.joined < 0 && !sun ) ) )
    {
        return 0.0; // a point with its own row, or the given start
    }
    const double tau = static_cast< double >( j ) / 16.0;
    if ( sun )
    {
        return sun_excursion( d, u, c, i, tau, y );
    }
    dynamics::AveragedState< double > x = y;
    x[0] *= d.p0;
    const double v = path_quantity( con.function, path_value( con.function, x ) );
    const double below = std::isnan( con.min ) ? 0.0 : con.min - v;
    const double above = std::isnan( con.max ) ? 0.0 : v - con.max;
    return std::max( below, above );
}

[[nodiscard]] inline std::vector< double > path_excursions( const Data& d, const Unpacked& u )
{
    const auto& path = d.setup.transfer.path;
    std::vector< double > out( path.size(), 0.0 );
    if ( path.empty() )
    {
        return out;
    }
    const auto f = rates( d, u );
    const double step = d.h() * u.duration;
    for ( std::size_t i = 0; i < d.intervals(); ++i )
    {
        const auto& y0 = u.y[2 * i];
        const auto& y1 = u.y[2 * i + 2];
        const dynamics::AveragedState< double > m0 = step * f[2 * i];
        const dynamics::AveragedState< double > m1 = step * f[2 * i + 2];
        const int last = i + 1 == d.intervals() ? 16 : 15;
        for ( int j = 0; j <= last; ++j )
        {
            const double tau = static_cast< double >( j ) / 16.0;
            const double t2 = tau * tau;
            const double t3 = t2 * tau;
            const dynamics::AveragedState< double > y = ( 2.0 * t3 - 3.0 * t2 + 1.0 ) * y0 +
                                                        ( t3 - 2.0 * t2 + tau ) * m0 + ( -2.0 * t3 + 3.0 * t2 ) * y1 +
                                                        ( t3 - t2 ) * m1;
            for ( std::size_t c = 0; c < path.size(); ++c )
            {
                out[c] = std::max( out[c], place_excursion( d, u, c, i, j, y ) );
            }
        }
    }
    return out;
}

// (92), revision 31: the shares to add to each constraint with places of its own: in each interval where a row at one
// of its sixteenths would be violated (its value outside the slack's range by more than the row's tolerance), the
// sixteenth of the largest violation, unless a place is there already; none where its places hold it.
// The sixteenth of interval i where constraint c's row would be violated the most beyond its tolerance; -1 where
// none would be.
[[nodiscard]] inline int worst_sixteenth(
    const Data& d, const Unpacked& u, const std::vector< dynamics::AveragedState< double > >& f, std::size_t c,
    std::size_t i, const BoundaryRange& range, bool from_start )
{
    const double tolerance = path_tolerance( d.setup.transfer.path[c].function );
    double worst = 0.0;
    int at = -1;
    const int last = i + 1 == d.intervals() ? 16 : 15; // the last point with the last interval
    for ( int j = i == 0 && !from_start ? 1 : 0; j <= last; ++j )
    {
        const double v = place_value( d, u, c, place_inputs_inside( d, u, f, i, static_cast< double >( j ) / 16.0 ) );
        if ( const double violation = std::max( range.lower - v, v - range.upper ) - tolerance; violation > worst )
        {
            worst = violation;
            at = j;
        }
    }
    return at;
}

[[nodiscard]] inline std::vector< std::vector< double > > wanted_places( const Data& d, const Unpacked& u )
{
    const auto& path = d.setup.transfer.path;
    std::vector< std::vector< double > > out( path.size() );
    if ( std::ranges::all_of( path, []( const PathConstraint& c ) { return c.places.empty(); } ) )
    {
        return out;
    }
    const auto f = rates( d, u );
    const auto n = static_cast< double >( d.intervals() );
    for ( std::size_t c = 0; c < path.size(); ++c )
    {
        if ( path[c].places.empty() )
        {
            continue;
        }
        const BoundaryRange range = *path_range( path[c], d.p0 );
        const bool from_start = d.joined >= 0 || path[c].function == PathFunction::SunAngle;
        for ( std::size_t i = 0; i < d.intervals(); ++i )
        {
            const int at = worst_sixteenth( d, u, f, c, i, range, from_start );
            if ( at < 0 )
            {
                continue;
            }
            const double share = ( static_cast< double >( i ) + static_cast< double >( at ) / 16.0 ) / n;
            if ( std::ranges::none_of(
                     path[c].places, [share]( double p ) { return std::fabs( p - share ) <= 1e-12; } ) )
            {
                out[c].push_back( share );
            }
        }
    }
    return out;
}

} // namespace detail::collocation_impl

// The averaged state at s = 1 of the law of `nodes` (unit costates at s_j = j / ( K - 1 ), linear between them), the
// fractions (one for the transfer, one per node, or none: the model's) and the duration T, propagated from the start by
// increment 1's integrator: the collocation's law flown (test 18).
[[nodiscard]] std::expected< dynamics::AveragedState< double >, Error > law_end(
    const TransferSetup& s, const std::vector< dynamics::Costates< double > >& nodes, double duration,
    const std::vector< double >& fractions = {} );

// Spec 0028 (43): the averaged states at `times` [s from the law's start, increasing, within [ start, duration ]] of
// the law of `nodes` (unit costates at s_j = j / ( K - 1 ), linear between them) and its fractions (one, one per node,
// or none: the model's) over the duration, propagated from the setup's x0 at the law's time `start`: a stretch of a law
// flown from any state, as a replan's week is.
[[nodiscard]] std::expected< std::vector< dynamics::AveragedState< double > >, Error > law_states(
    const TransferSetup& s, const std::vector< dynamics::Costates< double > >& nodes, double duration, double start,
    const std::vector< double >& times, const std::vector< double >& fractions = {} );

namespace detail::collocation_impl
{

// (91), revision 31: a constraint's places sorted, repeats dropped.
[[nodiscard]] inline std::vector< double > places_of( const PathConstraint& c )
{
    std::vector< double > out = c.places;
    std::ranges::sort( out );
    const auto repeated = std::ranges::unique( out );
    out.erase( repeated.begin(), repeated.end() );
    return out;
}

// A share of the transfer's time, from 0 to 1 (spec 0028 (91), spec 0029 (35)); NaN is none.
[[nodiscard]] inline bool unit_share( double share )
{
    return share >= 0.0 && share <= 1.0;
}

// (82): path constraint c's range, a fixed start within it, and (91) its places' shares.
[[nodiscard]] inline std::expected< void, Error > check_path( const Data& d, std::size_t c )
{
    const auto& t = d.setup.transfer;
    const auto range = path_range( t.path[c], d.p0 );
    if ( !range )
    {
        return std::unexpected{ error( range.error().message ) };
    }
    const double tolerance = path_tolerance( t.path[c].function );
    const double at = path_value( t.path[c].function, t.x0 );
    if ( d.joined < 0 && t.path[c].function != PathFunction::SunAngle && // (90): of the law too, not the start's
         ( at < range->lower - tolerance || at > range->upper + tolerance ) )
    {
        return std::unexpected{ error(
            std::format(
                "the start's {} {} is outside the path constraint's range (spec 0028 (82))",
                path_name( t.path[c].function ), path_quantity( t.path[c].function, at ) ) ) };
    }
    for ( const double share : t.path[c].places ) // (91)
    {
        if ( !unit_share( share ) )
        {
            return std::unexpected{ error(
                std::format(
                    "the path constraint {}'s place {}: a share of the transfer's time from 0 to 1 (spec 0028 (91))",
                    path_name( t.path[c].function ), share ) ) };
        }
    }
    return {};
}

// (91), revision 31: constraint c's rows at its places of its own, at the points they fall on and inside the intervals.
inline void add_own_places( Data& d, std::size_t c, bool from_start )
{
    const auto n = static_cast< double >( d.intervals() );
    for ( const double share : places_of( d.setup.transfer.path[c] ) )
    {
        const double point = share * 2.0 * n;
        if ( const double whole = std::round( point ); std::fabs( point - whole ) <= 1e-9 )
        {
            const auto k = static_cast< std::size_t >( whole );
            if ( k > 0 || from_start )
            {
                d.paths.emplace_back( c, k );
            }
            continue;
        }
        const auto i = std::min( static_cast< std::size_t >( share * n ), d.intervals() - 1 );
        d.interior.push_back(
            Data::Interior{ .constraint = c, .interval = i, .tau = share * n - static_cast< double >( i ) } );
    }
}

// (90), revision 30: the Sun's line without places of its own at six places an interval, three a half interval.
inline void add_sun_interior( Data& d )
{
    const auto& path = d.setup.transfer.path;
    for ( std::size_t c = 0; c < path.size() && d.law(); ++c )
    {
        if ( path[c].function != PathFunction::SunAngle || !path[c].places.empty() )
        {
            continue;
        }
        for ( std::size_t i = 0; i < d.intervals(); ++i )
        {
            for ( const double tau : { 0.125, 0.25, 0.375, 0.625, 0.75, 0.875 } )
            {
                d.interior.push_back( Data::Interior{ .constraint = c, .interval = i, .tau = tau } );
            }
        }
    }
}

// (82): a bounded slack for each row at a point, then for each inside an interval.
inline void add_path_slacks( Data& d )
{
    const auto& path = d.setup.transfer.path;
    for ( std::size_t q = 0; q < d.paths.size(); ++q )
    {
        BoundaryRange r = *path_range( path[d.paths[q].first], d.p0 );
        r.row = static_cast< std::size_t >( d.path_row( q ) );
        d.slacks.push_back( r );
    }
    for ( std::size_t q = 0; q < d.interior.size(); ++q )
    {
        BoundaryRange r = *path_range( path[d.interior[q].constraint], d.p0 );
        r.row = static_cast< std::size_t >( d.interior_row( q ) );
        d.slacks.push_back( r );
    }
}

// (82): a row and a slack per path constraint and point that is an unknown, after the ranges'; a fixed start within
// each range. (91), revision 31: a constraint with places of its own holds at them instead, at the points they fall on
// and inside the intervals; (90)'s six a interval for the Sun's line without them.
[[nodiscard]] inline std::expected< void, Error > add_paths( Data& d )
{
    const auto& t = d.setup.transfer;
    for ( std::size_t c = 0; c < t.path.size(); ++c )
    {
        if ( auto checked = check_path( d, c ); !checked )
        {
            return checked;
        }
        // A state's constraint from point 1 where the start is given; the Sun's line (90) at point 0 too: its law is
        // free.
        const bool from_start = d.joined >= 0 || t.path[c].function == PathFunction::SunAngle;
        if ( !t.path[c].places.empty() )
        {
            add_own_places( d, c, from_start );
            continue;
        }
        for ( std::size_t point = from_start ? 0 : 1; point < d.points(); ++point )
        {
            d.paths.emplace_back( c, point );
        }
    }
    add_sun_interior( d );
    add_path_slacks( d );
    return {};
}

// Spec 0029 (35), revision 13: the lifted places from the setup's shares, as (91)'s places: at a point where 2 N s is
// within 1e-9 of a whole number, else inside interval min( floor( N s ), N - 1 ) at tau = N s - i; their unknowns and
// rows after the slacks' and the interior rows.
[[nodiscard]] inline std::expected< void, Error > add_lifts( Data& d )
{
    const auto n = static_cast< double >( d.intervals() );
    for ( const double share : d.setup.lifted )
    {
        if ( !unit_share( share ) )
        {
            return std::unexpected{ error(
                std::format(
                    "a lifted place's share {}: of the transfer's time, from 0 to 1 (spec 0029 (35))", share ) ) };
        }
        if ( !d.law() )
        {
            return std::unexpected{ error(
                "lifted places need the transfer's law, 2 nodes or more (spec 0029 (35))" ) };
        }
        const double point = share * 2.0 * n;
        if ( const double whole = std::round( point ); std::fabs( point - whole ) <= 1e-9 )
        {
            d.lifts.push_back( Data::Lift{ .point = static_cast< std::size_t >( whole ) } );
            continue;
        }
        const auto i = std::min( static_cast< std::size_t >( share * n ), d.intervals() - 1 );
        d.lifts.push_back( Data::Lift{ .interval = i, .tau = share * n - static_cast< double >( i ) } );
    }
    return {};
}

// Spec 0029 (35): the lifted unknowns of z set to their interpolants, their rows zero.
inline void set_lifts( const Data& d, Eigen::VectorXd& z )
{
    if ( d.lifts.empty() )
    {
        return;
    }
    const Unpacked u = unpack( d, z );
    const auto f = rates( d, u );
    for ( std::size_t q = 0; q < d.lifts.size(); ++q )
    {
        const PlaceInputs in = lift_inputs( d, u, f, q );
        for ( std::size_t r = 0; r < d.lift_width(); ++r )
        {
            z[d.lift( q ) + static_cast< Eigen::Index >( r )] = input_of( in, lifted_inputs[r] );
        }
    }
}

[[nodiscard]] inline std::expected< std::shared_ptr< const Data >, Error > data_of(
    const CollocationSetup& s, const std::vector< dynamics::Costates< double > >& centres )
{
    const std::size_t k = s.transfer.nodes;
    if ( k < 2 || s.intervals < k - 1 || s.intervals % ( k - 1 ) != 0 || centres.size() != k )
    {
        return std::unexpected{ error(
            std::format(
                "{} intervals for {} nodes: a whole number of intervals per node interval, and a centre per node",
                s.intervals, k ) ) };
    }
    const auto& t = s.transfer;
    const bool free = t.fraction != FractionForm::Given;
    if ( free != ( t.duration > 0.0 ) )
    {
        return std::unexpected{ error(
            "the fastest transfer takes the model's fraction and a free duration; the least propellant a given "
            "duration and a free fraction (spec 0028 (36) to (38))" ) };
    }
    const bool bounded = 0.0 < t.fraction_min && t.fraction_min <= t.fraction_max && t.fraction_max < 1.0; // not NaN
    if ( free && !bounded )
    {
        return std::unexpected{ error(
            std::format(
                "the fraction's bounds {} to {}: within ( 0, 1 ), the lower not above the upper", t.fraction_min,
                t.fraction_max ) ) };
    }
    std::size_t fractions = 0;
    if ( t.fraction == FractionForm::One )
    {
        fractions = 1;
    }
    else if ( t.fraction == FractionForm::PerNode )
    {
        fractions = k;
    }
    auto d = std::make_shared< Data >( Data{ .setup = s,
                                             .p0 = s.transfer.x0[0],
                                             .m0 = s.transfer.x0[5],
                                             .targets = target_constraints( s.transfer.target ).size(),
                                             .fractions = fractions } );
    if ( s.transfer.start ) // (56): point 0's state among the unknowns, after the phase's own
    {
        d->starts = target_constraints( *s.transfer.start ).size() + 1;
        d->joined = d->first + d->own();
    }
    // (58): the ranges' slacks, the target's then the start's, by their problem rows.
    for ( BoundaryRange r : boundary_ranges( s.transfer.target ) )
    {
        r.row = static_cast< std::size_t >( d->target_row( r.row ) );
        d->slacks.push_back( r );
    }
    if ( s.transfer.start )
    {
        for ( BoundaryRange r : boundary_ranges( *s.transfer.start ) )
        {
            r.row = static_cast< std::size_t >( d->start_row( r.row ) );
            d->slacks.push_back( r );
        }
    }
    if ( auto paths = add_paths( *d ); !paths )
    {
        return std::unexpected{ paths.error() };
    }
    if ( auto lifts = add_lifts( *d ); !lifts )
    {
        return std::unexpected{ lifts.error() };
    }
    for ( const auto& c : centres )
    {
        const dynamics::Costates< double > u = c / c.norm();
        d->centres.push_back( u );
        d->bases.push_back( complement( u ) );
    }
    return d;
}

// (36), (42): the first guess's fractions at the nodes: the warm start's, or what the rocket equation's time thrusting
// (the fastest first guess's at full thrust) over the duration asks; within their bounds; one for the transfer
// where there is one; 1 where the fraction is the model's.
[[nodiscard]] inline std::vector< double > start_fractions( const CollocationSetup& s, const Data& d, double duration )
{
    std::vector< double > phi( d.nodes(), 1.0 );
    if ( d.fractions == 0 )
    {
        return phi;
    }
    TransferSetup fastest = s.transfer;
    fastest.duration = 0.0;
    fastest.model.fraction = 1.0;
    const double thrusting = transfer_guess( fastest )[static_cast< Eigen::Index >( transfer_unknowns( fastest ) - 1 )];
    const double first = std::clamp( thrusting / duration, s.transfer.fraction_min, s.transfer.fraction_max );
    for ( std::size_t j = 0; j < d.nodes(); ++j )
    {
        double v = first;
        if ( !s.guess_nodes.empty() && !s.guess_fractions.empty() )
        {
            v = s.guess_fractions.size() == 1 ? s.guess_fractions.front() : s.guess_fractions[j];
        }
        phi[j] = std::clamp( v, s.transfer.fraction_min, s.transfer.fraction_max );
    }
    if ( d.fractions == 1 )
    {
        std::ranges::fill( phi, phi.front() );
    }
    return phi;
}

} // namespace detail::collocation_impl

namespace detail::collocation_impl
{

// A lone phase's values and Jacobian at z, the points' partials on the setup's batch where it has one.
[[nodiscard]] inline std::expected< SparseEvaluation, Error > derivatives_of( const Data& d, const Eigen::VectorXd& z )
{
    const Unpacked u = unpack( d, z );
    const auto f = rates( d, u );
    auto partials = point_partials( d, u );
    if ( !partials )
    {
        return std::unexpected{ partials.error() };
    }
    return SparseEvaluation{ .g = constraints( d, u, f ), .jacobian = jacobian( d, u, f, *partials ) };
}

// A lone phase's Lagrangian's Hessian at z, the points' curvatures on the setup's batch where it has one.
[[nodiscard]] inline std::expected< SparseMatrix, Error > hessian_of(
    const Data& d, const Eigen::VectorXd& z, const Eigen::VectorXd& y )
{
    const Unpacked u = unpack( d, z );
    auto nu = rate_weights( d, y );
    interior_weights( d, u, y, nu ); // (90), revision 30
    lift_weights( d, y, nu );        // spec 0029 (35)
    auto curvature = point_curvature( d, u, nu );
    if ( !curvature )
    {
        return std::unexpected{ curvature.error() };
    }
    return hessian( d, u, y, *curvature );
}

} // namespace detail::collocation_impl

namespace detail::collocation_impl
{
// (82), (90), (91): the path rows, named path.<function>[point], then those inside the intervals,
// path.<function>[interval+tau].
inline void add_path_rows( const Data& d, SparseProblem& p )
{
    for ( const auto& [c, k] : d.paths )
    {
        const PathFunction f = d.setup.transfer.path[c].function;
        p.constraints.push_back(
            Constraint{ .name = std::format( "path.{}[{}]", path_name( f ), k ),
                        .target = 0.0,
                        .tolerance = path_tolerance( f ) } );
    }
    for ( const auto& place : d.interior )
    {
        const PathFunction f = d.setup.transfer.path[place.constraint].function;
        p.constraints.push_back(
            Constraint{ .name = std::format( "path.{}[{}+{}]", path_name( f ), place.interval, place.tau ),
                        .target = 0.0,
                        .tolerance = path_tolerance( f ) } );
    }
}

// (58): a slack per range, named by its row, within the range; spec 0029 (35): then each lifted place's unknowns and
// rows.
inline void add_slacks_and_lifts( const Data& d, SparseProblem& p )
{
    for ( const BoundaryRange& r : d.slacks )
    {
        p.variables.push_back(
            Variable{
                .name = "range." + p.constraints[r.row].name, .scale = r.scale, .lower = r.lower, .upper = r.upper } );
    }
    for ( std::size_t q = 0; q < d.lifts.size(); ++q )
    {
        for ( std::size_t r = 0; r < d.lift_width(); ++r )
        {
            const std::string name = std::format( "lift[{}].{}", q, lifted_names[r] );
            p.variables.push_back( Variable{ .name = name } );
            p.constraints.push_back( Constraint{ .name = name, .target = 0.0, .tolerance = 1e-10 } );
        }
    }
}
} // namespace detail::collocation_impl

// (21) as a sparse problem on the data (the setup, the nodes' centres): the states (scale 1, the scaled units of (19)),
// the nodes' w (scale 1) and T (a day, at least an hour); the defects (tolerance 1e-10) and the targets of (14).
[[nodiscard]] SparseProblem collocation_problem( const std::shared_ptr< const detail::collocation_impl::Data >& d );

// The first guess: increment 2's (Edelbaum's first yaw, the rocket equation's time), its nodes normalised as the
// centres of (20) (w = 0), the states increment 1's propagation of that law at the points.
struct CollocationStart
{
    std::shared_ptr< const detail::collocation_impl::Data > data;
    Eigen::VectorXd z;
};

namespace detail::collocation_impl
{

// The problem's data: the nodes' centres the warm start's law (42) or the first guess's.
[[nodiscard]] inline std::expected< std::shared_ptr< const Data >, Error > start_data(
    const CollocationSetup& s, const Eigen::VectorXd& guess )
{
    std::vector< dynamics::Costates< double > > centres;
    if ( !s.guess_nodes.empty() )
    {
        if ( s.guess_nodes.size() != s.transfer.nodes ||
             ( s.guess_fractions.size() > 1 && s.guess_fractions.size() != s.transfer.nodes ) )
        {
            return std::unexpected{ error( "a warm start of one node per node, and one fraction or one per node" ) };
        }
        centres = s.guess_nodes;
    }
    for ( std::size_t j = 0; j < s.transfer.nodes && s.guess_nodes.empty(); ++j )
    {
        const auto at = static_cast< Eigen::Index >( 4 * j );
        dynamics::Costates< double > c;
        c << s.transfer.gauge, guess[at], guess[at + 1], guess[at + 2], guess[at + 3];
        centres.push_back( c );
    }
    return data_of( s, centres );
}

} // namespace detail::collocation_impl

namespace detail::collocation_impl
{

// (56): the first guess's transfer: the setup's, aimed at the target's inclination alone where the start's node is
// free.
[[nodiscard]] inline TransferSetup guess_transfer( const TransferSetup& t )
{
    TransferSetup out = t;
    if ( t.start && std::isnan( t.start->raan ) )
    {
        out.target.raan = std::numeric_limits< double >::quiet_NaN();
    }
    return out;
}

// A state turned about the pole: ( f, g ) and ( h, k ) by the angle (J2 turns every plane alike).
inline void turn( dynamics::AveragedState< double >& x, double angle )
{
    const double c = std::cos( angle );
    const double s = std::sin( angle );
    for ( const int a : { 1, 3 } )
    {
        const double u = x[a];
        const double v = x[a + 1];
        x[a] = c * u - s * v;
        x[a + 1] = s * u + c * v;
    }
}

// (56): a free start node: the start turned about the pole so that the first guess (aimed at the target's inclination
// alone) arrives in the target's plane, drifted to the guess's arrival. A warm start keeps its own start.
[[nodiscard]] inline std::expected< CollocationSetup, Error > turned_start( const CollocationSetup& given )
{
    CollocationSetup s = given;
    const auto& start = s.transfer.start;
    if ( !start || !std::isnan( start->raan ) || !s.guess_nodes.empty() )
    {
        return s;
    }
    const TransferTarget& t = s.transfer.target;
    if ( std::isnan( t.raan ) )
    {
        return std::unexpected{ error(
            "a free start node needs the target's node: with both free every start node is as good (spec 0028 "
            "(56))" ) };
    }
    const TransferSetup aimed = guess_transfer( s.transfer );
    const Eigen::VectorXd guess = transfer_guess( aimed );
    auto end = transfer_end( aimed, std::vector< double >( guess.begin(), guess.end() ) );
    if ( !end )
    {
        return std::unexpected{ end.error() };
    }
    const double arrival = std::atan2( ( *end )[4], ( *end )[3] );
    turn( s.transfer.x0, t.raan + t.node_rate * guess[guess.size() - 1] - arrival );
    return s;
}

} // namespace detail::collocation_impl

[[nodiscard]] std::expected< CollocationStart, Error > collocation_start( const CollocationSetup& given );

// What the unknowns z of the data reach.
[[nodiscard]] CollocationResult collocation_result( const detail::collocation_impl::Data& d, SqpResult sqp );

namespace detail::collocation_impl
{

// (92), revision 31: the unknowns of `from`'s answer z for the data `to` of the same transcription with more places:
// the transcription's as they are, each slack its row's value within its range.
[[nodiscard]] inline Eigen::VectorXd with_places( const Data& from, const Data& to, const Eigen::VectorXd& z )
{
    Eigen::VectorXd out = Eigen::VectorXd::Zero( to.unknowns() );
    const Eigen::Index kept = from.transcription();
    out.head( kept ) = z.head( kept );
    if ( !to.lifts.empty() && to.lifted() == from.lifted() ) // spec 0029 (35): the same lifts
    {
        out.segment( to.lift( 0 ), to.lifted() ) = z.segment( from.lift( 0 ), from.lifted() );
    }
    const Unpacked u = unpack( to, out );
    const Eigen::VectorXd g = constraints( to, u, rates( to, u ) );
    for ( std::size_t j = 0; j < to.slacks.size(); ++j )
    {
        const BoundaryRange& r = to.slacks[j];
        out[to.slack( j )] = std::clamp( g[static_cast< Eigen::Index >( r.row )] + u.slacks[j], r.lower, r.upper );
    }
    return out;
}

} // namespace detail::collocation_impl

// (92), revision 31: a solve's data and answer after the rounds of places (the data with the places added).
struct PlacesRefined
{
    std::shared_ptr< const detail::collocation_impl::Data > data;
    SqpResult sqp;
    std::size_t rounds{ 0 };
};

// (92): up to `rounds` rounds from a solve's answer: places added where the path constraints with places of their own
// leave their ranges between them, each solved again from the answer before (from an answer that meets the rows; the
// time limit the options' less the seconds since `since`; the iterations, evaluations and history all the solves').
[[nodiscard]] std::expected< PlacesRefined, Error > refine_places(
    std::shared_ptr< const detail::collocation_impl::Data > data, SqpResult sqp, const SqpOptions& options,
    std::size_t rounds, std::chrono::steady_clock::time_point since );

// (21) minimised from the first guess; (92), revision 31: then the setup's rounds of places.
[[nodiscard]] std::expected< CollocationResult, Error > collocated_transfer(
    const CollocationSetup& s, const SqpOptions& options = { .optimality = 1e-6 } );

// Spec 0028 (44): the optimum's sensitivity to its parameters q = ( the start's p [km], f, g, h, k, m [kg], the
// thrust's logarithm ): the partials of the law (the nodes' unit costates, the duration, the free fractions) and of the
// states at the points (point 0 the start's).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct CollocationSensitivity
{
    static constexpr int parameters = 7;
    using Column = Eigen::Matrix< double, 1, parameters >;
    std::vector< Eigen::Matrix< double, 5, parameters > > nodes{};
    Column duration{ Column::Zero() };
    std::vector< Column > fractions{};
    std::vector< Eigen::Matrix< double, 6, parameters > > states{};
    double residual{ 0.0 }; // the KKT system's relative residual
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::collocation_impl
{

// The data with the start or the thrust moved (the scales p0 and m0 kept: the unknowns mean the same).
[[nodiscard]] inline std::shared_ptr< const Data > moved( const Data& d, int parameter, double step )
{
    auto out = std::make_shared< Data >( d );
    if ( parameter < 6 )
    {
        out->setup.transfer.x0[parameter] += step;
    }
    else
    {
        out->setup.transfer.model.thrust *= std::exp( step );
    }
    return out;
}

// (44)'s right-hand side for parameter r: d/dq of ( J^T lambda, c ) at the optimum, by central differences of the
// constraints and their Jacobian (the rates are linear in the thrust, so the thrust's are exact to rounding).
[[nodiscard]] inline std::expected< Eigen::VectorXd, Error > parameter_partials(
    const Data& d, const Eigen::VectorXd& z, const Eigen::VectorXd& lambda, int r )
{
    const double scale = r < 6 ? std::max( std::fabs( d.setup.transfer.x0[r] ), r == 0 || r == 5 ? 1.0 : 1e-2 ) : 1.0;
    const double h = 1e-6 * scale;
    const auto up = collocation_problem( moved( d, r, h ) ).derivatives( z );
    const auto down = collocation_problem( moved( d, r, -h ) ).derivatives( z );
    if ( !up || !down )
    {
        return std::unexpected{ !up ? up.error() : down.error() };
    }
    const auto n = z.size();
    Eigen::VectorXd out( n + up->g.size() );
    out.head( n ) = ( up->jacobian.transpose() * lambda - down->jacobian.transpose() * lambda ) / ( 2.0 * h );
    out.tail( up->g.size() ) = ( up->g - down->g ) / ( 2.0 * h );
    return out;
}

// (44)'s matrix: [ W J^T A^T; J 0 0; A 0 0 ], W the Lagrangian's Hessian (both triangles), A the bounds held.
[[nodiscard]] inline SparseMatrix kkt_matrix(
    const SparseMatrix& lower, const SparseMatrix& j, const std::vector< Eigen::Index >& held )
{
    const Eigen::Index n = lower.rows();
    const Eigen::Index m = j.rows();
    const auto a = static_cast< Eigen::Index >( held.size() );
    Triplets e;
    for ( Eigen::Index c = 0; c < lower.outerSize(); ++c )
    {
        for ( SparseMatrix::InnerIterator it( lower, c ); it; ++it )
        {
            e.emplace_back( it.row(), it.col(), it.value() );
            if ( it.row() != it.col() )
            {
                e.emplace_back( it.col(), it.row(), it.value() );
            }
        }
    }
    for ( Eigen::Index c = 0; c < j.outerSize(); ++c )
    {
        for ( SparseMatrix::InnerIterator it( j, c ); it; ++it )
        {
            e.emplace_back( n + it.row(), it.col(), it.value() );
            e.emplace_back( it.col(), n + it.row(), it.value() );
        }
    }
    for ( Eigen::Index i = 0; i < a; ++i )
    {
        e.emplace_back( n + m + i, held[static_cast< std::size_t >( i )], 1.0 );
        e.emplace_back( held[static_cast< std::size_t >( i )], n + m + i, 1.0 );
    }
    SparseMatrix k( n + m + a, n + m + a );
    k.setFromTriplets( e.begin(), e.end() );
    return k;
}

} // namespace detail::collocation_impl

// (44): the sensitivity of the optimum r of the setup s (the setup it was solved with, its warm start included, so
// that the unknowns are the same) by the KKT system at it, K [ dz; dlambda ] = -d( grad L, c ) / dq: the Hessian and
// the Jacobian exact, the parameters' partials by central differences; a fraction at its bound held there.
[[nodiscard]] std::expected< CollocationSensitivity, Error > collocation_sensitivity(
    const CollocationSetup& s, const CollocationResult& r );

} // namespace lunorbit::problem
