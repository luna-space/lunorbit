// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Spec 0030 (3) to (5), (9) to (11), tier H: a law of spec 0028 flown in a model's dynamics with the thrust's arcs
// exact. A segment is flown piece by piece, each piece with the engine on or off throughout, from one edge of an arc to
// the next: the edge is a stop condition (4), cos^2 of the argument of latitude against cos^2 of the arcs' half-width.
// Each piece's end and its partials come from the two passes with events (spec 0009 revision 3), with the stop time's
// own partials; the pieces are chained here, the mass with them: linear in time on an arc, constant on a coast, its
// partials through the edges' times included.
#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <expected>
#include <format>
#include <span>
#include <utility>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/host/two_pass_events.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// Spec 0030 (4): cos^2 of the argument of latitude of the state x ( r, v ), counted from the ascending node on the
// frame's equator: ( r . n )^2 / ( | r |^2 | n |^2 ), n = z x ( r x v ).
template< math::Real S >
[[nodiscard]] S node_score( const Vec< S, 6 >& x ) noexcept
{
    const S hx = x[1] * x[5] - x[2] * x[4];
    const S hy = x[2] * x[3] - x[0] * x[5];
    const S rn = x[1] * hx - x[0] * hy;
    const S r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    return rn * rn / ( r2 * ( hx * hx + hy * hy ) );
}

// (4) as a stop condition: the score less cos^2 of the half-width; falling where an arc ends, rising where one begins.
// E: the error type of the dynamics it stops (a stop condition shares it).
template< class E = NoError >
struct ArcEdge
{
    double threshold{ 0.0 };

    template< time_frames::TimeScale Sc, class Dt, class T, int N >
    Expected< T, E > operator()(
        const time_frames::Epoch< Sc >& /*t*/, const Dt& /*dt*/, const Vec< T, N >& x ) const noexcept
    {
        return node_score( Vec< T, 6 >{ x.template head< 6 >() } ) - threshold;
    }
};

// Spec 0041 (2) as a stop condition: the base model's shadow factor nu at the state less the threshold; falling where
// the spacecraft goes into the shadow, rising where it comes out. The Sun's and the occulters' places move with the
// epoch, which the event's partials carry through dt.
template< class F >
struct ShadowEdge
{
    const F* f{ nullptr };
    double light{ 0.5 };

    template< time_frames::TimeScale Sc, class Dt, class T, int N >
    Expected< T, typename F::Error > operator()(
        const time_frames::Epoch< Sc >& t, const Dt& dt, const Vec< T, N >& x ) const noexcept
    {
        const auto nu = f->shadow( t, dt, Vec< T, 6 >{ x.template head< 6 >() } );
        if ( !nu )
        {
            return Unexpected{ nu.error() };
        }
        return *nu - light;
    }
};

// A base whose shadow factor a ShadowEdge reads (spec 0028 (76)'s `shadow`).
template< class F >
concept Shaded = requires( const F& f, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Vec6d& x ) {
    f.shadow( t, 0.0, x );
    f.has_contacts();
};

// Spec 0041 (3): the engine's two switches, within a thrust arc (spec 0030 (4); always where the engine has no arcs)
// and in the light (spec 0041 (2); always without eclipses); on where both hold.
struct EngineState
{
    bool arc{ true };
    bool lit{ true };

    [[nodiscard]] bool on() const noexcept { return arc && lit; }
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0030 (2): a law in the normalised time s = ( t - start ) / duration: its K nodes equally spaced in s, the
// costates linear between them. L: double, or the dual of the partials (the costates and the duration its columns).
template< class L = double >
struct NormalisedLaw
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    Tdb start{};
    L duration{ 1.0 }; // s
    std::vector< Costates< L > > values{};

    template< math::Real S, math::Real Dt >
    [[nodiscard]] Costates< S > at( const Tdb& t_ref, const Dt& dt ) const
    {
        const auto last = static_cast< double >( values.size() - 1 );
        const S s = ( S{ ( t_ref - start ).to_seconds() } + S{ dt } ) / S{ duration } * last;
        const double place = std::clamp( std::floor( math::primal( s ) ), 0.0, last - 1.0 );
        const auto i = static_cast< std::size_t >( place );
        const S w = s - place;
        Costates< S > out;
        for ( int j = 0; j < 5; ++j )
        {
            const S a{ values[i][j] };
            const S b{ values[i + 1][j] };
            out[j] = a + w * ( b - a );
        }
        return out;
    }
};

// A node Jacobian to the state alone, d a / d( r, v ): a piece's base (spec 0030 increment 5).
using StateJacobian = Eigen::Matrix< double, 3, 6 >;

// Spec 0030 (3), (5): one piece of a segment: the model's dynamics f and, with the engine on, the thrust along the
// law's direction over the mass m( t ) = intercept - flow ( t - origin ). A switched model as f is (its shadow's
// contacts still end the steps); the engine's own switch is the piece's end, not a mode.
template< class F, class L = double >
struct ArcPiece
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    using Error = F::Error;
    using Mode = F::Mode;
    static constexpr std::size_t switch_count = F::switch_count;
    static constexpr bool continuous_switches = dynamics::continuous_switches< F >;

    const F* f{ nullptr };
    const NormalisedLaw< L >* law{ nullptr };
    double mu{ 0.0 }; // km^3/s^2, of the elements the law reads
    bool on{ true };
    L thrust{ 0.0 };    // kN
    double flow{ 0.0 }; // kg/s with the engine on
    L intercept{ 0.0 }; // the mass at `origin` [kg]
    Tdb origin{};

    template< math::Real S, math::Real Dt >
    [[nodiscard]] Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        auto xdot = ( *f )( t_ref, dt, x );
        if ( !xdot || !on )
        {
            return xdot;
        }
        const Vec3< S > a = acceleration( t_ref, dt, x );
        for ( int k = 0; k < 3; ++k )
        {
            ( *xdot )[3 + k] = ( *xdot )[3 + k] + a[k];
        }
        return xdot;
    }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] Expected< Vec< S, 6 >, Error > operator()(
        const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x, const Mode& /*mode*/ ) const
    {
        return ( *this )( t_ref, dt, x );
    }

    // The thrust's acceleration with the engine on: along the law's direction over the mass of (5).
    template< math::Real S, math::Real Dt >
    [[nodiscard]] Vec3< S > acceleration( const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        const Costates< S > lambda = law->template at< S >( t_ref, dt );
        const Vec3< S > u = steered_direction( x, lambda, mu );
        const S m = S{ intercept } - flow * ( S{ ( t_ref - origin ).to_seconds() } + S{ dt } );
        const S a = S{ thrust } / m;
        Vec3< S > out;
        for ( int k = 0; k < 3; ++k )
        {
            out[k] = a * u[k];
        }
        return out;
    }

    // Spec 0030 increment 5: the node Jacobian (lobatto.hpp's OwnNodeJacobian) as the model's in the state's columns
    // alone (node_capacity: the base's parameters are constants) plus the thrust's in all C, whose parameters (the
    // law's, the duration, the intercept) reach the thrust alone: the values of the whole evaluated in C columns, each
    // column's sum the same two terms, at a third of the cost where the model is a field of high degree.
    static constexpr std::size_t node_capacity = local_capacities[0];

    template< std::size_t C >
        requires std::same_as< L, math::Dual< double, math::Static< C > > >
    [[nodiscard]] Expected< NodeJacobian< C >, Error > node_jacobian(
        const Tdb& t_ref, double dt, const Vec6d& x, const Mode& mode ) const
    {
        const auto base =
            dynamics::node_jacobian< node_capacity >( InMode< F >{ .model = f, .mode = mode }, t_ref, dt, x );
        if ( !base )
        {
            return Unexpected{ base.error() };
        }
        return with_thrust< C >( base->template leftCols< 6 >(), t_ref, dt, x );
    }

    template< std::size_t C >
        requires std::same_as< L, math::Dual< double, math::Static< C > > >
    [[nodiscard]] Expected< NodeJacobian< C >, Error > node_jacobian(
        const Tdb& t_ref, double dt, const Vec6d& x ) const
    {
        const auto base = dynamics::node_jacobian< node_capacity >( *f, t_ref, dt, x );
        if ( !base )
        {
            return Unexpected{ base.error() };
        }
        return with_thrust< C >( base->template leftCols< 6 >(), t_ref, dt, x );
    }

    // The base's node Jacobian to the state, `base` (3 x 6), with the thrust's added in C columns (each column's sum
    // the dynamics': base and thrust).
    template< std::size_t C >
        requires std::same_as< L, math::Dual< double, math::Static< C > > >
    [[nodiscard]] NodeJacobian< C > with_thrust(
        const StateJacobian& base, const Tdb& t_ref, double dt, const Vec6d& x ) const
    {
        NodeJacobian< C > out = NodeJacobian< C >::Zero();
        if ( on )
        {
            Vec< L, 6 > xd;
            for ( int i = 0; i < 6; ++i )
            {
                xd[i] = L::variable( x[i], static_cast< std::size_t >( i ) );
            }
            const Vec3< L > a = acceleration( t_ref, dt, xd );
            for ( int r = 0; r < 3; ++r )
            {
                for ( std::size_t c = 0; c < C; ++c )
                {
                    out( r, static_cast< Eigen::Index >( c ) ) = a[r].d[c];
                }
            }
        }
        out.template leftCols< 6 >() += base;
        return out;
    }

    [[nodiscard]] bool has_contacts() const noexcept { return f->has_contacts(); }

    template< math::Real S, math::Real Dt >
    [[nodiscard]] auto switching( const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        return f->switching( t_ref, dt, x );
    }

    [[nodiscard]] Mode next_mode( const Mode& m, std::size_t j, bool rising ) const noexcept
    {
        return f->next_mode( m, j, rising );
    }
};

// Spec 0030 (1) to (5): a segment to fly: its two epochs and what they move by for a unit of the duration (s_j and
// s_{j+1}, (10)), the state and the mass at its start, the engine, the arcs' threshold cos^2 of their half-width (0 or
// less: the engine on throughout), the law, and the nodes whose costates are parameters (those the segment reads; at
// most `max_arc_nodes`); spec 0041 (2), (3): with eclipses the engine is off in the shadow too.
inline constexpr std::size_t max_arc_nodes = 3;

struct ArcSegment
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    Tdb start{};
    Tdb end{};
    double start_rate{ 0.0 };
    double end_rate{ 0.0 };
    Vec6d x{ Vec6d::Zero() };
    double mass{ 0.0 };   // kg
    double thrust{ 0.0 }; // kN
    double flow{ 0.0 };   // kg/s
    double mu{ 0.0 };
    double threshold{ 0.0 };
    NormalisedLaw< double > law{};
    std::vector< std::size_t > active{};
    // Spec 0041 (2): the engine off where the base's shadow factor is below `light` (the base must have a shadow).
    bool eclipses{ false };
    double light{ 0.5 };

    [[nodiscard]] std::size_t columns() const noexcept { return 6 + 5 * active.size() + 2; }
    [[nodiscard]] std::size_t duration_column() const noexcept { return 6 + 5 * active.size(); }
    [[nodiscard]] std::size_t mass_column() const noexcept { return 6 + 5 * active.size() + 1; }
};

// The segment's end: the state, the mass, the time with the engine on, the switches met; and their partials to the
// segment's columns: the start state (6), the active nodes' costates (5 each, in `active`'s order), the duration, the
// start's mass.
struct ArcSegmentEnd
{
    Vec6d x{ Vec6d::Zero() };
    double mass{ 0.0 };
    double on_time{ 0.0 };
    std::size_t switches{ 0 };
    Eigen::MatrixXd dx{};
    Eigen::RowVectorXd dmass{};
    Eigen::RowVectorXd don{};
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::arcs_impl
{

// The segment's law with the parameters' columns: the active nodes' costates from column 6, then the duration.
template< class D >
[[nodiscard]] NormalisedLaw< D > dual_law( const ArcSegment& s )
{
    const std::size_t n = s.active.size();
    NormalisedLaw< D > law{ .start = s.law.start, .duration = D::variable( s.law.duration, 6 + 5 * n ) };
    for ( const auto& value : s.law.values )
    {
        Costates< D > v;
        for ( int j = 0; j < 5; ++j )
        {
            v[j] = D{ value[j] };
        }
        law.values.push_back( v );
    }
    for ( std::size_t a = 0; a < n; ++a )
    {
        for ( std::size_t j = 0; j < 5; ++j )
        {
            law.values[s.active[a]][static_cast< int >( j )] =
                D::variable( s.law.values[s.active[a]][static_cast< int >( j )], 6 + 5 * a + j );
        }
    }
    return law;
}

inline Error segment_error()
{
    return Error{ .component = "dynamics.arcs",
                  .message = "a segment needs a law of two nodes or more, at most three active nodes within the duals' "
                             "columns, and an end after its start" };
}

// Spec 0041 (2): a segment with eclipses needs a base with a shadow (a radiation pressure term with occulters).
template< class F >
[[nodiscard]] std::optional< Error > eclipses_refused( const F& base, const ArcSegment& s )
{
    if ( !s.eclipses )
    {
        return std::nullopt;
    }
    if constexpr ( Shaded< F > )
    {
        if ( base.has_contacts() && s.light > 0.0 && s.light < 1.0 )
        {
            return std::nullopt;
        }
    }
    return Error{ .component = "dynamics.arcs",
                  .message = "a segment with eclipses needs a model with the body's shadow (a radiation pressure term "
                             "with occulters) and a light's threshold within ( 0, 1 ) (spec 0041 (2))" };
}

// Spec 0041 (2): whether the base's light at ( t, x ) is the threshold's or more.
template< class F >
[[nodiscard]] std::expected< bool, Error > lit_at(
    const F& base, const ArcSegment& s, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Vec6d& x )
{
    if constexpr ( Shaded< F > )
    {
        const auto nu = base.shadow( t, 0.0, x );
        if ( !nu )
        {
            return std::unexpected{ Error{ .component = "dynamics.arcs", .message = "the shadow at a piece's start" } };
        }
        return *nu >= s.light;
    }
    else
    {
        return true;
    }
}

// Spec 0041 (3): the engine's state at the segment's start.
template< class F >
[[nodiscard]] std::expected< EngineState, Error > engine_at_start( const F& base, const ArcSegment& s )
{
    EngineState e{ .arc = !( s.threshold > 0.0 ) || node_score( s.x ) >= s.threshold, .lit = true };
    if ( s.eclipses )
    {
        const auto lit = lit_at( base, s, s.start, s.x );
        if ( !lit )
        {
            return std::unexpected{ lit.error() };
        }
        e.lit = *lit;
    }
    return e;
}

// Spec 0041 (3): the edges a piece watches, those whose crossing may turn the engine on or off: with it on, both; off
// outside an arc, the arc's edge (and the light's if in the shadow too); off in the shadow within an arc, the light's.
struct Watched
{
    bool arc{ false };
    bool shadow{ false };
};

[[nodiscard]] inline Watched watched( const ArcSegment& s, const EngineState& e ) noexcept
{
    return Watched{ .arc = s.threshold > 0.0 && ( e.lit || !e.arc ), .shadow = s.eclipses && ( e.arc || !e.lit ) };
}

// Calls run( stop ) with the stop conditions a piece of the engine's state e watches: the arc's edge first, then the
// light's; none where the engine neither has arcs nor eclipses.
template< class F, class Run >
[[nodiscard]] auto with_edges( const F& base, const ArcSegment& s, const EngineState& e, const Run& run )
{
    const Watched w = watched( s, e );
    const StopCondition< ArcEdge< typename F::Error > > arc{ .g = { .threshold = s.threshold },
                                                             .crossing = e.arc ? Crossing::Falling : Crossing::Rising };
    if constexpr ( Shaded< F > )
    {
        const StopCondition< ShadowEdge< F > > shadow{ .g = { .f = &base, .light = s.light },
                                                       .crossing = e.lit ? Crossing::Falling : Crossing::Rising };
        if ( w.arc && w.shadow )
        {
            return run( stop_conditions( arc, shadow ) );
        }
        if ( w.shadow )
        {
            return run( shadow );
        }
    }
    if ( w.arc )
    {
        return run( arc );
    }
    return run( NoStop{} );
}

// Spec 0041 (3): the engine's state after a piece that stopped at the edge `by` of those it watched (with_edges's
// order) at ( t, x ): that switch turned, the other one read where the piece did not watch it.
template< class F >
[[nodiscard]] std::expected< EngineState, Error > engine_after(
    const F& base, const ArcSegment& s, EngineState e, std::uint8_t by,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Vec6d& x )
{
    const Watched w = watched( s, e );
    if ( w.arc && by == 0 )
    {
        e.arc = !e.arc;
        if ( s.eclipses && !w.shadow )
        {
            const auto lit = lit_at( base, s, t, x );
            if ( !lit )
            {
                return std::unexpected{ lit.error() };
            }
            e.lit = *lit;
        }
        return e;
    }
    e.lit = !e.lit;
    if ( s.threshold > 0.0 && !w.arc )
    {
        e.arc = node_score( x ) >= s.threshold;
    }
    return e;
}

// (9) to (11): the pieces' totals to the segment's columns, chained piece by piece.
struct Chain
{
    Eigen::MatrixXd dx;
    Eigen::RowVectorXd dm;
    Eigen::RowVectorXd dt;
    Eigen::RowVectorXd don;
    time_frames::Epoch< time_frames::TimeScale::TDB > t;
};

[[nodiscard]] inline Chain chain_start( const ArcSegment& s )
{
    const auto q = static_cast< Eigen::Index >( s.columns() );
    Chain c{ .dx = Eigen::MatrixXd::Zero( 6, q ),
             .dm = Eigen::RowVectorXd::Zero( q ),
             .dt = Eigen::RowVectorXd::Zero( q ),
             .don = Eigen::RowVectorXd::Zero( q ),
             .t = s.start };
    c.dx.leftCols< 6 >().setIdentity();
    c.dm[static_cast< Eigen::Index >( s.mass_column() )] = 1.0;
    c.dt[static_cast< Eigen::Index >( s.duration_column() )] = s.start_rate;
    return c;
}

// A piece's end e (its partials to its start, its parameters and its start's epoch) chained onto c, and the segment's
// end `out` moved to it; f the piece's dynamics in double (the rate at a fixed end).
template< class Fp >
[[nodiscard]] std::expected< void, Error > chain_piece(
    const ArcSegment& s, const Fp& f, bool on, const TwoPassEnd& e, Chain& c, ArcSegmentEnd& out )
{
    const std::size_t n = s.active.size();
    const std::size_t k = 5 * n + 2;
    const auto q = static_cast< Eigen::Index >( s.columns() );
    const auto col_t = static_cast< Eigen::Index >( s.duration_column() );
    const Eigen::MatrixXd& l = e.x.all; // 6 x ( 6 + k + 1 ): the piece's start, its parameters, its start's epoch
    const auto last = static_cast< Eigen::Index >( 6 + k );
    const auto b = static_cast< Eigen::Index >( 6 + 5 * n + 1 );
    // The intercept's total: the mass at the start, and the start's epoch (the origin stays; (5)).
    const Eigen::RowVectorXd db = c.dm + ( on ? s.flow : 0.0 ) * c.dt;
    Eigen::MatrixXd dx_end = l.leftCols< 6 >() * c.dx + l.col( b ) * db + l.col( last ) * c.dt;
    dx_end.middleCols( 6, col_t - 6 + 1 ) += l.middleCols( 6, col_t - 6 + 1 );
    Eigen::RowVectorXd dt_end = Eigen::RowVectorXd::Zero( q );
    if ( e.stopped )
    {
        dt_end = e.t_dot.leftCols( 6 ) * c.dx + e.t_dot[b] * db + e.t_dot[last] * c.dt;
        dt_end.middleCols( 6, col_t - 6 + 1 ) += e.t_dot.middleCols( 6, col_t - 6 + 1 );
    }
    else // (10): the segment's end, a fixed epoch in the passes, moves with the duration
    {
        dt_end[col_t] = s.end_rate;
        const auto rate = f( e.t, 0.0, e.x.x );
        if ( !rate )
        {
            return std::unexpected{ Error{ .component = "dynamics.arcs",
                                           .message = "the dynamics at the segment's end" } };
        }
        dx_end += *rate * dt_end;
    }
    const double span = ( e.t - c.t ).to_seconds();
    if ( on )
    {
        out.mass -= s.flow * span;
        out.on_time += span;
        c.dm = c.dm - s.flow * ( dt_end - c.dt );
        c.don = c.don + ( dt_end - c.dt );
    }
    out.x = e.x.x;
    c.dx = dx_end;
    c.dt = dt_end;
    c.t = e.t;
    return {};
}

} // namespace detail::arcs_impl

// Spec 0030 (9) to (11): the segment flown through its pieces, with its partials. C: the columns of pass 2's duals,
// at least 6 + 5 * active + 2 + 1.
template< std::size_t C, class F >
[[nodiscard]] std::expected< ArcSegmentEnd, Error > fly_arcs(
    const F& base, const ArcSegment& s, const typename F::Mode& mode0 = {}, const TwoPassOptions& options = {},
    const EventSettings& events = {} )
{
    using D = math::Dual< double, math::Static< C > >;
    const std::size_t n = s.active.size();
    const std::size_t k = 5 * n + 2; // the piece's parameters: the costates, the duration, the mass's intercept
    if ( n > max_arc_nodes || 6 + k + 1 > C || s.law.values.size() < 2 || !( s.start < s.end ) )
    {
        return std::unexpected{ detail::arcs_impl::segment_error() };
    }
    if ( const auto refused = detail::arcs_impl::eclipses_refused( base, s ) )
    {
        return std::unexpected{ *refused };
    }
    auto engine = detail::arcs_impl::engine_at_start( base, s );
    if ( !engine )
    {
        return std::unexpected{ engine.error() };
    }
    const NormalisedLaw< D > law = detail::arcs_impl::dual_law< D >( s );
    ArcSegmentEnd out{ .x = s.x, .mass = s.mass };
    detail::arcs_impl::Chain c = detail::arcs_impl::chain_start( s );
    for ( ;; )
    {
        const bool on = engine->on();
        const ArcPiece< F, double > f{ .f = &base,
                                       .law = &s.law,
                                       .mu = s.mu,
                                       .on = on,
                                       .thrust = s.thrust,
                                       .flow = s.flow,
                                       .intercept = out.mass,
                                       .origin = c.t };
        const ArcPiece< F, D > fl{ .f = &base,
                                   .law = &law,
                                   .mu = s.mu,
                                   .on = on,
                                   .thrust = D{ s.thrust },
                                   .flow = s.flow,
                                   .intercept = D::variable( out.mass, 6 + 5 * n + 1 ),
                                   .origin = c.t };
        auto arc = detail::arcs_impl::with_edges(
            base, s, *engine, [&]( const auto& stop )
            { return propagate_two_pass_events< C >( f, fl, k, stop, c.t, out.x, s.end, mode0, options, events ); } );
        if ( !arc )
        {
            return std::unexpected{ arc.error() };
        }
        if ( const auto ok = detail::arcs_impl::chain_piece( s, f, on, arc->end, c, out ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        if ( !arc->end.stopped )
        {
            break;
        }
        engine = detail::arcs_impl::engine_after( base, s, *engine, arc->nominal.state.stopped_by, arc->end.t, out.x );
        if ( !engine )
        {
            return std::unexpected{ engine.error() };
        }
        ++out.switches;
    }
    out.dx = c.dx;
    out.dmass = c.dm;
    out.don = c.don;
    return out;
}

// Spec 0030 increment 5: a segment's flight in pass 1 alone, each piece's arc and pass 2's nodes on it kept, for a
// pass 2 from the base's node Jacobians found elsewhere (fly_arcs_from: on the host's threads or a device, the
// segments' nodes in one batch). The same steps and events as fly_arcs's.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
template< class F >
struct ArcFlight
{
    struct Piece
    {
        bool on{ true };
        EngineState engine{}; // spec 0041 (3): what the piece watched
        time_frames::Epoch< time_frames::TimeScale::TDB > origin{};
        double intercept{ 0.0 };
        EventPassOne< typename F::Mode, F::switch_count > pass1{};
        EventNodes nodes{};
    };

    LobattoTableau tableau{};
    std::vector< Piece > pieces{};
    ArcSegmentEnd end{}; // the segment's end without its partials: fly_arcs_values's, bitwise

    // The nodes of every piece, in order: where fly_arcs_from takes the base's Jacobians.
    [[nodiscard]] std::size_t node_count() const noexcept
    {
        std::size_t total = 0;
        for ( const Piece& p : pieces )
        {
            total += p.nodes.nodes.size();
        }
        return total;
    }

    // The mode of the base at node i of node_count()'s order.
    template< class Visit >
    void for_each_node( const Visit& visit ) const
    {
        for ( const Piece& p : pieces )
        {
            for ( std::size_t j = 0; j < p.nodes.nodes.size(); ++j )
            {
                visit( p.nodes.nodes[j], p.pass1.modes[p.nodes.step[j]] );
            }
        }
    }
};
// NOLINTEND(readability-redundant-member-init)

template< class F >
[[nodiscard]] std::expected< ArcFlight< F >, Error > fly_arcs_pass1(
    const F& base, const ArcSegment& s, const typename F::Mode& mode0 = {}, const TwoPassOptions& options = {},
    const EventSettings& events = {} )
{
    if ( s.active.size() > max_arc_nodes || s.law.values.size() < 2 || !( s.start < s.end ) )
    {
        return std::unexpected{ detail::arcs_impl::segment_error() };
    }
    auto tableau = lobatto_tableau( options.nodes );
    if ( !tableau )
    {
        return std::unexpected{ tableau.error() };
    }
    if ( const auto refused = detail::arcs_impl::eclipses_refused( base, s ) )
    {
        return std::unexpected{ *refused };
    }
    auto engine = detail::arcs_impl::engine_at_start( base, s );
    if ( !engine )
    {
        return std::unexpected{ engine.error() };
    }
    ArcFlight< F > flight{ .tableau = *tableau, .pieces = {}, .end = { .x = s.x, .mass = s.mass } };
    auto t = s.start;
    for ( ;; )
    {
        const bool on = engine->on();
        const ArcPiece< F, double > f{ .f = &base,
                                       .law = &s.law,
                                       .mu = s.mu,
                                       .on = on,
                                       .thrust = s.thrust,
                                       .flow = s.flow,
                                       .intercept = flight.end.mass,
                                       .origin = t };
        auto one = detail::arcs_impl::with_edges(
            base, s, *engine, [&]( const auto& stop )
            { return two_pass_events_pass1( f, stop, t, flight.end.x, s.end, mode0, options, events ); } );
        if ( !one )
        {
            return std::unexpected{ one.error() };
        }
        const auto end = one->nominal.trajectory.end;
        const bool stopped = one->nominal.state.stopped;
        const std::uint8_t by = one->nominal.state.stopped_by;
        EventNodes nodes = event_nodes( flight.tableau, *one );
        flight.pieces.push_back(
            typename ArcFlight< F >::Piece{ .on = on,
                                            .engine = *engine,
                                            .origin = t,
                                            .intercept = flight.end.mass,
                                            .pass1 = std::move( *one ),
                                            .nodes = std::move( nodes ) } );
        if ( on )
        {
            const double span = ( end.t - t ).to_seconds();
            flight.end.mass -= s.flow * span;
            flight.end.on_time += span;
        }
        flight.end.x = end.x;
        t = end.t;
        if ( !stopped )
        {
            break;
        }
        engine = detail::arcs_impl::engine_after( base, s, *engine, by, t, flight.end.x );
        if ( !engine )
        {
            return std::unexpected{ engine.error() };
        }
        ++flight.end.switches;
    }
    return flight;
}

// The base's node Jacobians to the state at a flight's nodes (node_count()'s order), each in its step's mode, on this
// thread: what fly_arcs_from takes, as fly_arcs's pass 2 evaluates them.
template< class F >
[[nodiscard]] std::expected< std::vector< StateJacobian >, Error > base_jacobians(
    const F& base, const ArcFlight< F >& flight )
{
    std::vector< StateJacobian > out;
    out.reserve( flight.node_count() );
    std::expected< void, Error > failed{};
    flight.for_each_node(
        [&]( const LobattoNode< time_frames::TimeScale::TDB >& node, const F::Mode& mode )
        {
            if ( !failed )
            {
                return;
            }
            const auto j = node_jacobian< ArcPiece< F >::node_capacity >(
                InMode< F >{ .model = &base, .mode = mode }, node.t_ref, node.dt, node.x );
            if ( !j )
            {
                failed = std::unexpected{ to_error(
                    IntegrationError< typename F::Error >{ .status = IntegrationStatus::DynamicsFailed,
                                                           .dynamics = j.error() } ) };
                return;
            }
            out.push_back( j->template leftCols< 6 >() );
        } );
    if ( !failed )
    {
        return std::unexpected{ failed.error() };
    }
    return out;
}

// Pass 2 of a segment's flight from the base's node Jacobians to the state at its nodes (node_count()'s order, each
// in its step's mode): the thrust's columns added at each node, the steps solved, the pieces chained: fly_arcs's
// result, bitwise where the Jacobians are base_jacobians'.
template< std::size_t C, class F >
[[nodiscard]] std::expected< ArcSegmentEnd, Error > fly_arcs_from(
    const F& base, const ArcSegment& s, ArcFlight< F > flight, std::span< const StateJacobian > base_jacobians,
    const EventSettings& events = {} )
{
    using D = math::Dual< double, math::Static< C > >;
    const std::size_t n = s.active.size();
    const std::size_t k = 5 * n + 2;
    if ( n > max_arc_nodes || 6 + k + 1 > C || s.law.values.size() < 2 || !( s.start < s.end ) )
    {
        return std::unexpected{ detail::arcs_impl::segment_error() };
    }
    if ( base_jacobians.size() != flight.node_count() )
    {
        return std::unexpected{ Error{
            .component = "dynamics.arcs",
            .message = std::format(
                "{} base Jacobians for a flight of {} nodes", base_jacobians.size(), flight.node_count() ) } };
    }
    const NormalisedLaw< D > law = detail::arcs_impl::dual_law< D >( s );
    ArcSegmentEnd out{ .x = s.x, .mass = s.mass };
    detail::arcs_impl::Chain c = detail::arcs_impl::chain_start( s );
    std::size_t offset = 0;
    std::vector< NodeJacobian< C > > jac;
    for ( std::size_t i = 0; i < flight.pieces.size(); ++i )
    {
        auto& piece = flight.pieces[i];
        const ArcPiece< F, double > f{ .f = &base,
                                       .law = &s.law,
                                       .mu = s.mu,
                                       .on = piece.on,
                                       .thrust = s.thrust,
                                       .flow = s.flow,
                                       .intercept = piece.intercept,
                                       .origin = piece.origin };
        const ArcPiece< F, D > fl{ .f = &base,
                                   .law = &law,
                                   .mu = s.mu,
                                   .on = piece.on,
                                   .thrust = D{ s.thrust },
                                   .flow = s.flow,
                                   .intercept = D::variable( piece.intercept, 6 + 5 * n + 1 ),
                                   .origin = piece.origin };
        const auto& nodes = piece.nodes.nodes;
        jac.resize( nodes.size() );
        for ( std::size_t j = 0; j < nodes.size(); ++j )
        {
            jac[j] =
                fl.template with_thrust< C >( base_jacobians[offset + j], nodes[j].t_ref, nodes[j].dt, nodes[j].x );
        }
        offset += nodes.size();
        const std::span< const NodeJacobian< C > > js{ jac };
        auto arc = detail::arcs_impl::with_edges(
            base, s, piece.engine,
            [&]( const auto& stop )
            {
                return two_pass_events_from< C >(
                    f, fl, k, stop, std::move( piece.pass1 ), flight.tableau, piece.nodes, js, events );
            } );
        if ( !arc )
        {
            return std::unexpected{ arc.error() };
        }
        if ( const auto ok = detail::arcs_impl::chain_piece( s, f, piece.on, arc->end, c, out ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        if ( arc->end.stopped != ( i + 1 < flight.pieces.size() ) )
        {
            return std::unexpected{ Error{ .component = "dynamics.arcs",
                                           .message = "a flight whose pieces end otherwise than pass 1's" } };
        }
        out.switches += arc->end.stopped ? 1U : 0U;
    }
    out.dx = c.dx;
    out.dmass = c.dm;
    out.don = c.don;
    return out;
}

// The same flight without its partials (pass 1 alone, the same steps and events as `fly_arcs`'s: the same bits): the
// end's state, mass, time with the engine on and switches.
template< class F >
[[nodiscard]] std::expected< ArcSegmentEnd, Error > fly_arcs_values(
    const F& base, const ArcSegment& s, const typename F::Mode& mode0 = {}, const TwoPassOptions& options = {},
    const EventSettings& events = {} )
{
    if ( s.law.values.size() < 2 || !( s.start < s.end ) )
    {
        return std::unexpected{ Error{ .component = "dynamics.arcs",
                                       .message = "a segment needs a law of two nodes or more and an end after its "
                                                  "start" } };
    }
    if ( const auto refused = detail::arcs_impl::eclipses_refused( base, s ) )
    {
        return std::unexpected{ *refused };
    }
    auto engine = detail::arcs_impl::engine_at_start( base, s );
    if ( !engine )
    {
        return std::unexpected{ engine.error() };
    }
    const Dop853Settings settings = detail::two_pass_impl::pass1_settings( options.state );
    ArcSegmentEnd out{ .x = s.x, .mass = s.mass };
    auto t = s.start;
    for ( ;; )
    {
        const bool on = engine->on();
        const ArcPiece< F, double > f{ .f = &base,
                                       .law = &s.law,
                                       .mu = s.mu,
                                       .on = on,
                                       .thrust = s.thrust,
                                       .flow = s.flow,
                                       .intercept = out.mass,
                                       .origin = t };
        auto arc = detail::arcs_impl::with_edges(
            base, s, *engine,
            [&]( const auto& stop )
            {
                return propagate_events(
                    f, settings, events, stop, t, out.x, s.end, 0.0, mode0, options.state.reserve );
            } );
        if ( !arc )
        {
            return std::unexpected{ arc.error() };
        }
        const auto& end = arc->trajectory.end;
        if ( on )
        {
            const double span = ( end.t - t ).to_seconds();
            out.mass -= s.flow * span;
            out.on_time += span;
        }
        out.x = end.x;
        t = end.t;
        if ( !arc->state.stopped )
        {
            break;
        }
        engine = detail::arcs_impl::engine_after( base, s, *engine, arc->state.stopped_by, t, out.x );
        if ( !engine )
        {
            return std::unexpected{ engine.error() };
        }
        ++out.switches;
    }
    return out;
}

} // namespace lunorbit::dynamics
