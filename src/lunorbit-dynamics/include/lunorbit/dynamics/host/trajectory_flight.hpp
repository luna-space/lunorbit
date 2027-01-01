// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A trajectory flown (spec 0032 section 6.4), tier H: each arc in its direction (the plan, section 6.2) in its
// dynamics' model, with its thrust law over the mass, until its duration or its event; the arcs from states on
// threads; each meeting's gaps. One immutable model per dynamics, shared by every thread; the thrust outside it, as
// spec 0030's arcs add it; the mass in closed form beside the six components (spec 0027 (3)), which the model's drag
// and radiation pressure see. A fraction below 100 % flies the arc piece by piece, the engine on in arcs centred on the
// nodes and their edges found exactly (spec 0030 (4), increment 3.6). With partials (section 6.5, increment 3.7) each
// arc's pieces keep pass 1 for spec 0009's pass 2 with events, chained onto the arc's columns and the trajectory's.
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <thread>
#include <utility>
#include <variant>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>

#include "lunorbit/dynamics/costate_law.hpp"
#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/arc_plan.hpp"
#include "lunorbit/dynamics/host/arcs.hpp"
#include "lunorbit/dynamics/host/body_chain.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/point_function.hpp"
#include "lunorbit/dynamics/host/state_jacobians.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/two_pass.hpp"
#include "lunorbit/dynamics/host/two_pass_events.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/lobatto.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/dynamics/thrust.hpp"
#include "lunorbit/dynamics/thrust_law.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit::dynamics
{

// A dynamics' node Jacobians to the state for pass 2 (section 6.5, increment 3.7 (b)): a batch made from its model and
// its parameters' values (the mass the reference's); each dynamics' nodes over the whole trajectory go to it in one
// call. The host's: host_state_jacobians; a device's: TurnedStateJacobians over its node-Jacobian batch, unturned.
using StateJacobianFactory = std::function< std::expected< std::unique_ptr< StateJacobianBatch >, Error >(
    const Model&, std::span< const double > ) >;

// NOLINTBEGIN(readability-redundant-member-init)

// Places along an arc (section 7.6, increment 4.5): the arc's name and shares of its time from its earlier boundary,
// each in [ 0, 1 ] (0 and 1 its ends); or (spec 0042 section 4.3, part 3) epochs within the arc as flown, each held:
// no column moves a place's epoch there, where a share's place moves with the arc's ends. One of the two.
struct ArcPlaces
{
    std::string arc{};
    std::vector< double > shares{};
    std::vector< time_frames::Epoch< time_frames::TimeScale::TDB > > epochs{};
};

// The models a trajectory is flown in, kept from one flight to the next (FlightSettings::models): building them reads
// the universe's files, hundreds of milliseconds beside a flight's few. Used again where the universe, the spacecraft,
// the dynamics and the reference mass (where a term has a mass) are the same, to the bit, and built anew where one is
// not, so that a flight's result does not depend on it (ADR-0028: a workspace). It holds the last few universes', each
// its last few lists of dynamics' models, its axes' (axes_transforms) and its ephemerides (kept_ephemerides): a tool
// that flies a leg, turns a state and solves reads the files once (spec 0040 section 4), and a universe shares it with
// those made from it (the resolved one, a changed copy, an answer's: spec 0042 section 4.5). A file changed on disk
// meanwhile is not seen. Safe to share between threads: one builds, the others wait for it.
class FlightModels
{
public:
    struct Kept; // trajectory_flight.cpp

    FlightModels();
    ~FlightModels();
    FlightModels( const FlightModels& ) = delete;
    FlightModels& operator=( const FlightModels& ) = delete;
    FlightModels( FlightModels&& ) = delete;
    FlightModels& operator=( FlightModels&& ) = delete;

    [[nodiscard]] Kept& kept() const noexcept { return *kept_; }

private:
    std::unique_ptr< Kept > kept_;
};

struct FlightSettings
{
    Options options{};                        // DOP853's tolerances and limits; event_tolerance for `until`
    bool keep_solutions{ false };             // each arc's stored steps in the result
    std::size_t threads{ 1 };                 // the chains flown at once; 0: the hardware's
    double event_search{ 100.0 * 86'400.0 };  // [s] an `until` event searched this long for each occurrence
    bool partials{ false };                   // section 6.5: each end's and each meeting's partials by the variables
    std::size_t nodes{ 6 };                   // pass 2's Lobatto nodes per step
    StateJacobianFactory batch{};             // none: each arc's nodes on its own thread, in its pass 2
    std::vector< ArcPlaces > places{};        // section 7.6: the states (and rows) at places along arcs
    std::shared_ptr< FlightModels > models{}; // none: each flight builds its own
    // Spec 0042 section 4.3 (part 3), with `partials`: columns beyond the trajectory's free values (control points'
    // states as wholes, dynamics' parameters), after them; TrajectoryFlight::columns names every one.
    FlightColumns columns{};
};

// One end of an arc flown: its epoch, its state about its dynamics' centre [km, km/s] and its mass [kg].
struct FlightEnd
{
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{};
    Vec6d x{ Vec6d::Zero() };
    double mass{ 0.0 };
};

// Spec 0041 (5): the engine's state from an epoch of an arc's flight on.
struct EngineChange
{
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{};
    bool on{ false };
};

struct FlownArc
{
    ArcDirection direction{ ArcDirection::Forward };
    FlightEnd start{};         // its earlier boundary
    FlightEnd end{};           // its later
    double on_time{ 0.0 };     // [s] the engine on
    std::size_t switches{ 0 }; // the engine's switches: the edges of the thrust's arcs, the light's (spec 0041 2.6)
    // The engine's state at the arc's origin, then at each switch, in the order flown (spec 0041 (5)); empty where it
    // does not switch (a coast, or the engine on throughout).
    std::vector< EngineChange > engine{};
    // Kept: the pieces in the order flown (one, or one per occurrence of its event).
    std::vector< Trajectory< double, 6, time_frames::TimeScale::TDB > > solution{};
    // With FlightSettings::partials: each end's rows ( x, mass, epoch ) by the trajectory's variables.
    EndPartials start_partials{};
    EndPartials end_partials{};
    // With FlightSettings::places (section 7.6): the states at the arc's places in the order of their shares (or of
    // their epochs), and with partials their rows by the trajectory's variables.
    std::vector< FlightEnd > places{};
    std::vector< EndPartials > place_partials{};
};

// A meeting's gaps (section 2.2 rule 4): the backward side's less the forward side's, the forward (earlier) side taken
// about the backward (later) side's centre where their dynamics' centres differ (spec 0036 section 5).
struct MeetingGap
{
    std::size_t boundary{ 0 };
    double epoch{ 0.0 }; // s
    Vec3d position{ Vec3d::Zero() };
    Vec3d velocity{ Vec3d::Zero() };
    double mass{ 0.0 };
    EndPartials partials{};         // with FlightSettings::partials: the gaps' rows ( position, velocity, mass, epoch )
    FlightEnd earlier{};            // the forward side's end about the later side's centre
    EndPartials earlier_partials{}; // with FlightSettings::partials: its rows
    FlightEnd later{};              // the other side: the backward arc's start, or the control point's state
    EndPartials later_partials{};   // with FlightSettings::partials: its rows
};

struct TrajectoryFlight
{
    std::vector< FlownArc > arcs{};                // in flight order
    std::vector< MeetingGap > meetings{};          // the plan's
    std::vector< TrajectoryVariable > variables{}; // the partials' columns (trajectory_variables)
    // With partials, every column's name in order: the variables' paths, then FlightSettings::columns' (a control
    // point's state `NAME.x` to `NAME.vz`, a parameter `DYNAMICS.NAME`).
    std::vector< std::string > columns{};
};

// NOLINTEND(readability-redundant-member-init)

// A model's dynamics at given parameters' values on the host's threads (HostStateJacobians), owning both.
class ModelStateJacobians final : public StateJacobianBatch
{
public:
    [[nodiscard]] static std::expected< std::unique_ptr< ModelStateJacobians >, Error > make(
        const Model& model, std::span< const double > p, std::size_t threads )
    {
        std::unique_ptr< ModelStateJacobians > out{ new ModelStateJacobians( p ) };
        auto f = model.dynamics( std::span< const double >{ out->p_ } );
        if ( !f )
        {
            return std::unexpected{ f.error() };
        }
        out->f_.emplace( *f );
        out->batch_.emplace( *out->f_, threads );
        return out;
    }

    ModelStateJacobians( const ModelStateJacobians& ) = delete;
    ModelStateJacobians& operator=( const ModelStateJacobians& ) = delete;
    ModelStateJacobians( ModelStateJacobians&& ) = delete;
    ModelStateJacobians& operator=( ModelStateJacobians&& ) = delete;
    ~ModelStateJacobians() override = default;

    [[nodiscard]] std::expected< void, Error > evaluate(
        std::span< const Node > nodes, std::span< StateJacobian > out ) override
    {
        if ( !batch_ )
        {
            return std::unexpected{ Error{ .component = "dynamics.flight", .message = "the batch was not made" } };
        }
        return batch_->evaluate( nodes, out );
    }

private:
    explicit ModelStateJacobians( std::span< const double > p )
        : p_( p.begin(), p.end() )
    {
    }

    std::vector< double > p_;
    std::optional< ModelDynamics< double > > f_;
    std::optional< HostStateJacobians< ModelDynamics< double > > > batch_;
};

// The flight's batches on the host's threads.
[[nodiscard]] inline StateJacobianFactory host_state_jacobians( std::size_t threads )
{
    return [threads](
               const Model& model,
               std::span< const double > p ) -> std::expected< std::unique_ptr< StateJacobianBatch >, Error >
    {
        auto b = ModelStateJacobians::make( model, p, threads );
        if ( !b )
        {
            return std::unexpected{ b.error() };
        }
        return std::unique_ptr< StateJacobianBatch >{ std::move( *b ) };
    };
}

// An arc's piece: the model's dynamics f and, with the engine on, the thrust along the law's direction over the mass
// m( t ) = intercept - flow ( t - origin ) (spec 0030 (5)). A switched model as f is (its shadow's contacts still end
// the steps). D: the direction (thrust_law.hpp); L: double, or the dual of pass 2 (the parameters on their columns).
template< class F, class D, class L = double >
struct ThrustedArc
{
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    using Error = F::Error;
    using Mode = F::Mode;
    static constexpr std::size_t switch_count = F::switch_count;
    static constexpr bool continuous_switches = dynamics::continuous_switches< F >;

    const F* f{ nullptr };
    D direction{};
    bool on{ true };
    L thrust{ 0.0 };    // kN
    L flow{ 0.0 };      // kg/s
    L intercept{ 0.0 }; // the mass at `origin` [kg]
    Tdb origin;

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

    // The mass at t_ref + dt.
    template< math::Real S, math::Real Dt >
    [[nodiscard]] S mass( const Tdb& t_ref, const Dt& dt ) const
    {
        return S{ intercept } - S{ flow } * ( S{ ( t_ref - origin ).to_seconds() } + S{ dt } );
    }

    // The law's direction at t_ref + dt: of the state alone, or of the time too (a costates law, section 7.9).
    template< math::Real S, math::Real Dt >
    [[nodiscard]] Vec3< S > direction_at( const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        if constexpr ( requires { direction( t_ref, dt, x ); } )
        {
            return direction( t_ref, dt, x );
        }
        else
        {
            return direction( x );
        }
    }

    // The thrust's acceleration with the engine on: along the law's direction over the mass.
    template< math::Real S, math::Real Dt >
    [[nodiscard]] Vec3< S > acceleration( const Tdb& t_ref, const Dt& dt, const Vec< S, 6 >& x ) const
    {
        const Vec3< S > u = direction_at( t_ref, dt, x );
        const S a = S{ thrust } / mass< S >( t_ref, dt );
        Vec3< S > out;
        for ( int k = 0; k < 3; ++k )
        {
            out[k] = a * u[k];
        }
        return out;
    }

    // Spec 0030 increment 5: the base's node Jacobian to the state, `base` (3 x 6), with the thrust's added in C
    // columns (the state's, then the parameters' as L seeds them).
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

// The error of a stop condition whose axes' pole is outside the Earth orientation table.
template< class E >
[[nodiscard]] E orientation_error() noexcept
{
    return E{ .kind = ModelErrorKind::EarthOrientation };
}

// Section 10.6: an arc's event of a function: its setup in the arc's dynamics, the value it reaches, and whether it is
// an angle taken across its wrap from the value.
// NOLINTBEGIN(readability-redundant-member-init)
struct FunctionEvent
{
    FunctionSetup setup{};
    double value{ 0.0 };
    bool wraps{ false };
};
// NOLINTEND(readability-redundant-member-init)

// Section 10.6: g = f( x about the body, in the axes ) - VALUE at t + dt, its rates through dt (the axes' turn, the
// body's motion); an angle's across its wrap from VALUE, into ( -pi, pi ] (a constant shift: its derivatives f's).
template< class E, class Dt, class T, int N >
[[nodiscard]] Expected< T, E > reached_value(
    const FunctionEvent& e, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Dt& dt,
    const Vec< T, N >& x )
{
    Vec6< T > y{ x.template head< 6 >() };
    if ( e.setup.about )
    {
        const auto b = e.setup.about->state_at( t, dt );
        if ( !b )
        {
            return Unexpected{ E{ .kind = ModelErrorKind::Ephemeris } };
        }
        for ( int i = 0; i < 6; ++i )
        {
            y[i] = y[i] - ( *b )[i];
        }
    }
    const auto turn = point_axes( e.setup, t, dt );
    if ( !turn )
    {
        return Unexpected{ E{ .kind = turn.error() == time_frames::TimeError::OutsideEphemerides ||
                                              turn.error() == time_frames::TimeError::OutsideOrientation
                                          ? ModelErrorKind::Ephemeris
                                          : ModelErrorKind::EarthOrientation } };
    }
    const Mat3< T > rows = turn->rows.template cast< T >();
    const Mat3< T > rate = turn->rate.template cast< T >();
    const Vec6< T > pair = turn->pair.template cast< T >();
    const T zero{ 0.0 };
    T g = point_value( point_data( e.setup ), y, zero, zero, rows, rate, pair ) - e.value;
    if ( e.wraps )
    {
        constexpr double turn_angle = 2.0 * std::numbers::pi;
        g = g - turn_angle * std::round( math::primal( g ) / turn_angle );
    }
    return g;
}

// An arc's event as a stop condition (section 6.1): r . v (apogee falling, perigee rising) or the height above the
// equator of its axes (a node; ICRF's: z, section 7.1), the pole at the state's epoch where the axes are of date; or a
// function reaching a value (section 10.6).
template< class E >
struct ArcEventFunction
{
    bool node{ false };
    OrbitAxesView axes{};
    const FunctionEvent* function{ nullptr };

    template< time_frames::TimeScale Sc, class Dt, class T, int N >
    Expected< T, E > operator()( const time_frames::Epoch< Sc >& t, const Dt& dt, const Vec< T, N >& x ) const
    {
        if ( function != nullptr )
        {
            return reached_value< E >( *function, t, dt, x );
        }
        if ( node )
        {
            if ( axes.icrf() )
            {
                return x[2];
            }
            const auto p = axes_pole( axes, t, dt );
            if ( !p )
            {
                return Unexpected{ orientation_error< E >() };
            }
            return pole_height( Vec< T, 6 >{ x.template head< 6 >() }, *p );
        }
        return x[0] * x[3] + x[1] * x[4] + x[2] * x[5];
    }
};

// Spec 0030 (4) as a stop condition: cos^2 of the argument of latitude less cos^2 of the arcs' half-width, the
// threshold a dual on its column in pass 2's duals of any of the C columns (section 6.5: a piece's layouts), so that an
// edge's time carries its partial; a constant in any other evaluation (pass 1, the event's rate).
template< class E, std::size_t... C >
struct FractionEdge
{
    double threshold{ 0.0 };
    std::size_t column{ 0 };
    OrbitAxesView axes{}; // the nodes' equator (section 7.1)

    template< time_frames::TimeScale Sc, class Dt, class T, int N >
    Expected< T, E > operator()( const time_frames::Epoch< Sc >& t, const Dt& dt, const Vec< T, N >& x ) const
    {
        const Vec< T, 6 > x6{ x.template head< 6 >() };
        T score;
        if ( axes.icrf() )
        {
            score = node_score( x6 );
        }
        else
        {
            const auto p = axes_pole( axes, t, dt );
            if ( !p )
            {
                return Unexpected{ orientation_error< E >() };
            }
            score = pole_node_score( x6, *p );
        }
        if constexpr ( ( std::same_as< T, math::Dual< double, math::Static< C > > > || ... ) )
        {
            return score - T::variable( threshold, column );
        }
        else
        {
            return score - threshold;
        }
    }
};

namespace detail::flight_impl
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
using Base = ModelDynamics< double >;
using PassOne = EventPassOne< Base::Mode, Base::switch_count >;
inline constexpr std::string_view component = "dynamics.flight";

// Pass 2's columns (section 6.5): a piece's in duals of C, the state's, the law's L parameters, the thrust, the flow,
// the mass line's intercept, the threshold, then the start's epoch; a law of two parameters in 16, a costates law's
// two nodes, offset and span (section 7.9) in 24. An arc's fixed layout, a costates law's nodes after it, five each.
template< std::size_t L, std::size_t C >
struct PieceColumns
{
    static constexpr std::size_t law = 6;
    static constexpr std::size_t thrust = 6 + L;
    static constexpr std::size_t flow = thrust + 1;
    static constexpr std::size_t intercept = thrust + 2;
    static constexpr std::size_t threshold = thrust + 3;
    static constexpr std::size_t parameters = L + 4;
    static constexpr std::size_t inputs = 6 + parameters + 1;
    static constexpr std::size_t capacity = C;
    using Dual = math::Dual< double, math::Static< C > >;
};
using LawColumns = PieceColumns< 2, 16 >;
using CostateColumns = PieceColumns< 12, 24 >;
using Dual = LawColumns::Dual;
using EdgeStop = StopCondition< FractionEdge< Base::Error, LawColumns::capacity, CostateColumns::capacity > >;
namespace arc_column
{
inline constexpr Eigen::Index mass = 6;
inline constexpr Eigen::Index epoch = 7;
inline constexpr Eigen::Index duration = 8;
inline constexpr Eigen::Index law = 9; // and 10
inline constexpr Eigen::Index thrust = 11;
inline constexpr Eigen::Index flow = 12;
inline constexpr Eigen::Index threshold = 13;
inline constexpr int count = 14; // then a costates law's nodes, five columns each
} // namespace arc_column
// An impulse's columns in the arc's layout (section 7.3): delta_v in the duration's place, its law's on the law's, the
// drop in the thrust's and its thruster's specific impulse in the flow's.
namespace impulse_column
{
inline constexpr Eigen::Index delta_v = arc_column::duration;
inline constexpr Eigen::Index drop = arc_column::thrust;
inline constexpr Eigen::Index specific_impulse = arc_column::flow;
} // namespace impulse_column
using ArcRow = Eigen::Matrix< double, 1, Eigen::Dynamic >;
using ArcRows = Eigen::Matrix< double, 6, Eigen::Dynamic >;
using ArcEndRows = Eigen::Matrix< double, 8, Eigen::Dynamic >;

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = std::string{ component }, .message = std::move( message ), .path = std::move( path ) };
}

// Section 9.4's chain of `target` about `center` in a dynamics' model: from its ephemerides (kept alive by `owner`,
// none where the model outlives the chain), or in a three-body dynamics on the model's circles (section 11.3), where a
// body the model does not move is an error.
[[nodiscard]] inline std::expected< BodyChain, std::string > model_chain(
    const Model& model, std::shared_ptr< const void > owner, const UniverseBody& target, const UniverseBody& center )
{
    if ( const auto circles = circular_motion( model ) )
    {
        const auto t = circles->which( target.name );
        const auto c = circles->which( center.name );
        if ( !t || !c )
        {
            return std::unexpected{ circles->refusal( t ? center.name : target.name ) };
        }
        return BodyChain::circular( circles->bodies, circles->epoch, *t, *c, target.name, center.name );
    }
    if ( !target.naif_id || !center.naif_id )
    {
        return std::unexpected{ std::format(
            "{}'s and {}'s NAIF ids: the universe resolved gives them", target.name, center.name ) };
    }
    return BodyChain::resolve(
        std::shared_ptr< const time_frames::SpkKernels >( std::move( owner ), &model.kernels() ), *target.naif_id,
        *center.naif_id, target.name, center.name );
}

// NOLINTBEGIN(readability-redundant-member-init)

// A dynamics' model and what its arcs need: the centre's gm and where the mass parameter sits (none: no term with a
// mass); with such terms, a second model of them alone (section 6.5: their mass column) and its mass parameter.
// Section 10.3: the universe's axes that turn with two bodies, each its chain in a model's ephemerides resolved once,
// as the model is built (an error kept for the axes' use), and its tier-K view taken there (spans of buffers: valid as
// the model moves; the chains shared by the copies); in a three-body dynamics the model's circles (section 11.3). Spec
// 0034 section 2.3: the universe's body axes' orientations (the Moon's, another body's IAU model) resolved there too.
class RotatingChains
{
public:
    RotatingChains() = default;

    RotatingChains( const UniverseDescription& universe, const Model& model )
    {
        if ( std::ranges::any_of(
                 universe.axes, []( const UniverseAxes& a )
                 { return a.type != AxesType::Rotating && a.model && *a.model != AxesModel::Itrf; } ) )
        {
            bodies_ = std::make_shared< const BodyOrientations >( universe );
        }
        using detail::trajectory_impl::named;
        const std::optional< CircularMotion > circles = circular_motion( model );
        for ( const UniverseAxes& a : universe.axes )
        {
            if ( a.type != AxesType::Rotating || !a.secondary )
            {
                continue;
            }
            Entry e{ .axes = a.name };
            const UniverseBody* first = named( universe.bodies, a.body.name );
            const UniverseBody* second = named( universe.bodies, a.secondary->name );
            if ( circles )
            {
                const auto f = circles->which( a.body.name );
                const auto s = circles->which( a.secondary->name );
                if ( f && s )
                {
                    e.circles =
                        Circles{ .bodies = circles->bodies, .epoch = circles->epoch, .first = *f, .second = *s };
                }
                else
                {
                    e.error = circles->refusal( f ? a.secondary->name : a.body.name );
                }
            }
            else if ( first == nullptr || second == nullptr || !first->naif_id || !second->naif_id )
            {
                e.error = std::format(
                    "{}'s and {}'s NAIF ids: the universe resolved gives them", a.body.name, a.secondary->name );
            }
            else if (
                auto c = BodyChain::resolve(
                    std::shared_ptr< const time_frames::SpkKernels >(
                        std::shared_ptr< const void >{}, &model.kernels() ),
                    *second->naif_id, *first->naif_id, second->name, first->name ) )
            {
                e.chain = std::make_shared< const BodyChain >( std::move( *c ) );
                e.table = e.chain->table();
                e.pairs = e.chain->pairs();
            }
            else
            {
                e.error = std::move( c.error() );
            }
            entries_.push_back( std::move( e ) );
        }
    }

    // The axes' view (fixed at their epoch or of date), or why there is none.
    [[nodiscard]] std::expected< OrbitAxesView, std::string > view( const UniverseAxes& a ) const
    {
        const auto e = std::ranges::find( entries_, a.name, &Entry::axes );
        if ( e == entries_.end() )
        {
            return std::unexpected{ std::format( "the axes {} turn with two bodies: name both", a.name ) };
        }
        if ( e->circles )
        {
            return OrbitAxesView{ .source = PoleSource::Circular,
                                  .fixed = a.epoch.has_value(),
                                  .epoch = a.epoch.value_or( Tdb{} ),
                                  .circles = e->circles->bodies,
                                  .circles_epoch = e->circles->epoch,
                                  .first = e->circles->first,
                                  .second = e->circles->second };
        }
        if ( !e->chain )
        {
            return std::unexpected{ e->error };
        }
        return OrbitAxesView{ .source = PoleSource::Rotating,
                              .fixed = a.epoch.has_value(),
                              .epoch = a.epoch.value_or( Tdb{} ),
                              .chain = e->table,
                              .pairs = e->pairs };
    }

    // A body's axes' view (spec 0034 section 2.3): its body-fixed axes or its equator, of date or fixed at their epoch,
    // or why there is none.
    [[nodiscard]] std::expected< OrbitAxesView, std::string > body_view( const UniverseAxes& a ) const
    {
        if ( !bodies_ )
        {
            return std::unexpected{ std::format(
                "the axes {} have no body's orientation (model pa, me or iau; the universe resolved)", a.name ) };
        }
        const auto o = bodies_->of( a.name );
        if ( !o )
        {
            return std::unexpected{ o.error() };
        }
        OrbitAxesView v{ .source = o->iau ? PoleSource::Iau : PoleSource::Pck,
                         .fixed = a.epoch.has_value(),
                         .epoch = a.epoch.value_or( Tdb{} ),
                         .pck_frame = o->frame,
                         .iau = o->iau.get(),
                         .equator = a.type == AxesType::Equator };
        if ( o->files )
        {
            v.pck = o->files->table();
        }
        return v;
    }

private:
    struct Circles
    {
        CircularBodies bodies{};
        Tdb epoch{};
        CircularBody first{ CircularBody::Primary };
        CircularBody second{ CircularBody::Secondary };
    };

    struct Entry
    {
        std::string axes{};
        std::optional< Circles > circles{}; // section 11.3
        std::shared_ptr< const BodyChain > chain{};
        time_frames::ChainTable table{};
        std::span< const time_frames::PointPair > pairs{};
        std::string error{};
    };

    std::vector< Entry > entries_;
    std::shared_ptr< const BodyOrientations > bodies_; // its files and models shared by the copies, the views' owner
};

struct FlownModel
{
    std::string name{};
    Model model;
    double gm{ 0.0 };
    std::optional< std::size_t > mass{};
    std::optional< Model > massive{};
    std::size_t massive_mass{ 0 };
    double reference_mass{ 0.0 }; // the parameter `mass`'s value: a batch's
    RotatingChains chains{};      // the universe's rotating axes in the model's ephemerides (section 10.3)
};

// An arc ready to fly: its model, its direction, its end (a duration, an epoch or an event), its thrust, its columns.
struct ArcSetup
{
    const FlownModel* model{ nullptr };
    bool backward{ false };
    std::optional< double > duration{}; // s
    std::optional< Tdb > end_epoch{};   // an end at an epoch (section 12.1): its duration from the origin's epoch
    std::optional< ArcEvent > until{};
    std::optional< ThrustLaw > law{};    // none: a coast
    Mat3d law_rows{ Mat3d::Identity() }; // a costates law's axes' rows in ICRF at their epoch (section 7.9)
    double thrust{ 0.0 };                // kN
    double flow{ 0.0 };                  // kg/s
    double specific_impulse{ 0.0 };      // s
    // Spec 0030 (4): cos^2 of the thrust's arcs' half-width pi phi / 2 for the fraction phi; none: on throughout.
    std::optional< double > threshold{};
    double fraction{ 1.0 };
    OrbitAxesView fraction_axes{}; // the equator whose nodes centre the fraction's arcs (section 7.1)
    bool eclipses{ false };        // spec 0041 (2): the engine off where the shadow factor is below `light`
    double light{ 0.5 };
    OrbitAxesView event_axes{};                              // a node event's
    std::shared_ptr< const FunctionEvent > function_event{}; // a function's event (section 10.6)
    // An impulse (section 7.3): its delta_v along `law` [km/s], the rocket equation with `specific_impulse` or a drop.
    bool impulse{ false };
    double delta_v{ 0.0 };
    bool rocket{ false };
    double drop{ 0.0 }; // kg
    ArcColumns columns{};
    std::string path{};
    Eigen::Index width{ arc_column::count }; // pass 2's arc columns: a costates law's nodes after the fixed layout
    // Spec 0042 (7): its dynamics' parameters asked as columns (FlightSettings::columns), by their index in the model,
    // each one's column of the trajectory's, and the first of their columns among the arc's (after the nodes').
    std::vector< std::size_t > parameters{};
    std::vector< std::size_t > parameter_columns{};
    Eigen::Index parameters_at{ arc_column::count };
};

// NOLINTEND(readability-redundant-member-init)

using detail::trajectory_impl::has_mass;

// A dynamics' model (section 6.4) with the trajectory's spacecraft, where it has one, and a parameter `mass` (the
// reference mass) where a term has a mass, so that each arc gives it its own; with partials, the terms with a mass
// alone as a second model.
[[nodiscard]] inline std::expected< FlownModel, Error > flown_model(
    const UniverseDescription& universe, const TrajectoryDescription& t, const std::string& name, double reference_mass,
    bool partials )
{
    const auto craft =
        t.spacecraft.name.empty() ? std::nullopt : std::optional< std::string_view >{ t.spacecraft.name };
    auto d = model_description( universe, name, craft, reference_mass );
    if ( !d )
    {
        return std::unexpected{ d.error() };
    }
    const bool massive = std::ranges::any_of( d->dynamics.forces, has_mass );
    if ( massive )
    {
        if ( !craft )
        {
            return std::unexpected{ error(
                "spacecraft", std::format(
                                  "the mass acts in '{}' (drag or radiation pressure) and is a spacecraft's: none is "
                                  "named",
                                  name ) ) };
        }
        if ( std::ranges::find( d->parameters, std::string{ "mass" }, &ParameterDescription::name ) !=
             d->parameters.end() )
        {
            return std::unexpected{ error(
                std::format( "dynamics.{}.parameters", name ),
                "a parameter named 'mass' is the flight's own: the spacecraft's mass" ) };
        }
        d->parameters.push_back( ParameterDescription{ .name = "mass", .value = reference_mass } );
        if ( d->spacecraft )
        {
            d->spacecraft->mass_parameter = "mass";
        }
    }
    std::optional< ModelDescription > alone;
    if ( massive && partials )
    {
        alone = *d;
        std::erase_if( alone->dynamics.forces, []( const ForceDescription& f ) { return !has_mass( f ); } );
    }
    auto model = build( std::move( *d ) );
    if ( !model )
    {
        return std::unexpected{ model.error() };
    }
    const auto* center = detail::trajectory_impl::named(
        universe.bodies, detail::trajectory_impl::named( universe.dynamics, name )->center.name );
    // The model's centre's gm where the universe has none: a three-body dynamics' barycentre's, its bodies' sum.
    const ModelDescription& built = model->description();
    const auto model_center = std::ranges::find( built.bodies, built.dynamics.center, &BodyDescription::name );
    const double model_gm = model_center != built.bodies.end() ? model_center->gm : 0.0;
    FlownModel m{ .name = name, .model = std::move( *model ), .gm = center->gm.value_or( model_gm ) };
    m.chains = RotatingChains( universe, m.model );
    if ( massive )
    {
        m.mass = m.model.parameter_index( "mass" );
        m.reference_mass = reference_mass;
    }
    if ( alone )
    {
        auto second = build( std::move( *alone ) );
        if ( !second )
        {
            return std::unexpected{ second.error() };
        }
        m.massive_mass = second->parameter_index( "mass" ).value_or( 0 );
        m.massive = std::move( *second );
    }
    return m;
}

// One model per dynamics the arcs in flight use (flown_model).
[[nodiscard]] inline std::expected< std::vector< FlownModel >, Error > build_models(
    const UniverseDescription& universe, const TrajectoryDescription& t, double reference_mass, bool partials )
{
    std::vector< FlownModel > out;
    for ( const TimelineEntry& a : t.timeline )
    {
        if ( a.type != EntryType::Flight || std::ranges::find( out, a.dynamics.name, &FlownModel::name ) != out.end() )
        {
            continue;
        }
        auto m = flown_model( universe, t, a.dynamics.name, reference_mass, partials );
        if ( !m )
        {
            return std::unexpected{ m.error() };
        }
        out.push_back( std::move( *m ) );
    }
    return out;
}

// How a piece ended: at its far epoch, at an edge of the thrust's arcs, at the arc's event, at a costates law's node
// epoch inside the arc (section 7.9), or at the light's edge (spec 0041 (2)).
enum class PieceEnd : std::uint8_t
{
    Time,
    Edge,
    Event,
    Node,
    Shadow,
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// A piece's pass 1 kept for pass 2 (section 6.5): the engine, its mass line, the base's mass, the edges it looked for
// (the fraction's, the light's crossing), how it ended, and the steps with their events.
struct PieceRecord
{
    Tdb start;
    bool on{ false };
    double line_mass{ 0.0 };
    Tdb line_origin;
    double base_mass{ 0.0 }; // the base's mass parameter over the piece: the line's intercept, or the coast's mass
    Tdb base_start;          // and the epoch it holds at
    std::optional< EdgeStop > edge;
    std::optional< Crossing > shadow{};
    PieceEnd ended{ PieceEnd::Time };
    PassOne pass1;
    // With a batch (increment 3.7 (b)): pass 2's nodes and the base's Jacobians to the state there at the reference
    // mass.
    EventNodes nodes{};
    std::vector< StateJacobian > base{};
    std::size_t places{ 0 }; // section 7.6: the places the piece's end is
};
// NOLINTEND(readability-redundant-member-init)

// The light's edge as a stop condition (spec 0041 (2)): the base's shadow factor less the threshold.
using ShadowStop = StopCondition< ShadowEdge< Base > >;

// Calls run( stop, kind ) with the stop conditions a piece watches, in this order: the fraction's edge where it has
// one, the light's where it watches it (spec 0041 2.6), the arc's event where it ends at one; kind maps the flight's
// end state (stopped, by which) to a PieceEnd.
template< class Run >
[[nodiscard]] auto with_stops(
    const ArcSetup& s, const Base& base, const std::optional< EdgeStop >& edge, const std::optional< Crossing >& shadow,
    const Run& run )
{
    using Kinds = std::array< PieceEnd, 3 >;
    const auto finish = [&]( const Kinds& kinds, const auto&... c )
    {
        const auto kind = [kinds]( bool is_stopped, std::uint8_t by )
        { return is_stopped ? kinds[std::min< std::size_t >( by, kinds.size() - 1 )] : PieceEnd::Time; };
        if constexpr ( sizeof...( c ) == 0 )
        {
            return run( NoStop{}, kind );
        }
        else if constexpr ( sizeof...( c ) == 1 )
        {
            return run( c..., kind );
        }
        else
        {
            return run( stop_conditions( c... ), kind );
        }
    };
    const auto with_event = [&]( Kinds kinds, std::size_t n, const auto&... c )
    {
        if ( const auto& until = s.until )
        {
            const bool rising = until->event == ArcEventKind::Perigee || until->event == ArcEventKind::AscendingNode;
            Crossing crossing = rising ? Crossing::Rising : Crossing::Falling;
            if ( until->reached() )
            {
                crossing = until->direction; // section 10.6
            }
            const StopCondition< ArcEventFunction< Base::Error > > event{
                .g = { .node = until->node(), .axes = s.event_axes, .function = s.function_event.get() },
                .crossing = crossing
            };
            kinds[n] = PieceEnd::Event;
            return finish( kinds, c..., event );
        }
        return finish( kinds, c... );
    };
    const auto with_shadow = [&]( Kinds kinds, std::size_t n, const auto&... c )
    {
        if ( shadow )
        {
            const ShadowStop light{ .g = { .f = &base, .light = s.light }, .crossing = *shadow };
            kinds[n] = PieceEnd::Shadow;
            return with_event( kinds, n + 1, c..., light );
        }
        return with_event( kinds, n, c... );
    };
    Kinds kinds{ PieceEnd::Time, PieceEnd::Time, PieceEnd::Time };
    if ( edge )
    {
        kinds[0] = PieceEnd::Edge;
        return with_shadow( kinds, 1, *edge );
    }
    return with_shadow( kinds, 0 );
}

// The edges a piece watches (spec 0041 2.6): the fraction's, and the light's crossing.
struct Watching
{
    std::optional< EdgeStop > edge;
    std::optional< Crossing > shadow;
};

// One piece flown from `at` with the dynamics f (its base f.f), the engine on or off throughout (spec 0030 (5)): until
// t_max, the next edge it watches, or the arc's event where it ends at one. With `record`, pass 1 of spec 0009
// revision 3 (the same steps and bits) kept there.
template< class F >
[[nodiscard]] std::expected< PieceEnd, Error > fly_piece(
    const F& f, const ArcSetup& s, const FlightSettings& settings, const Watching& w, const Tdb& t_max, FlightEnd& at,
    std::vector< Trajectory< double, 6, time_frames::TimeScale::TDB > >& kept, PieceRecord* record )
{
    const EventSettings events{ .tol_t = settings.options.event_tolerance,
                                .cooldown = 10.0 * settings.options.event_tolerance };
    return with_stops(
        s, *f.f, w.edge, w.shadow,
        [&]( const auto& stop, const auto& kind ) -> std::expected< PieceEnd, Error >
        {
            if ( record != nullptr )
            {
                auto one = two_pass_events_pass1(
                    f, stop, at.epoch, at.x, t_max, typename F::Mode{}, TwoPassOptions{ .state = settings.options },
                    events );
                if ( !one )
                {
                    return std::unexpected{ one.error() };
                }
                const PieceEnd ended = kind( one->nominal.state.stopped, one->nominal.state.stopped_by );
                at.epoch = one->nominal.trajectory.end.t;
                at.x = one->nominal.trajectory.end.x;
                if ( settings.keep_solutions )
                {
                    kept.push_back( one->nominal.trajectory );
                }
                record->ended = ended;
                record->pass1 = std::move( *one );
                return ended;
            }
            auto arc = propagate_events(
                f, dop853_settings( settings.options ), events, stop, at.epoch, at.x, t_max, 0.0, typename F::Mode{},
                settings.options.reserve );
            if ( !arc )
            {
                return std::unexpected{ arc.error() };
            }
            const PieceEnd ended = kind( arc->state.stopped, arc->state.stopped_by );
            at.epoch = arc->trajectory.end.t;
            at.x = arc->trajectory.end.x;
            if ( settings.keep_solutions )
            {
                kept.push_back( std::move( arc->trajectory ) );
            }
            return ended;
        } );
}

// Where an arc's flight stands between its pieces: the engine's switches (spec 0041 (3)), the mass's line while it is
// on, m( t ) = line_mass - flow ( t - line_origin ) (set where it comes on, so that the restarts at an event's
// occurrences keep it), and the event's occurrences found.
struct PieceState
{
    EngineState engine{ .arc = false, .lit = true };
    double line_mass{ 0.0 };
    Tdb line_origin;
    Tdb search_from;
    std::int32_t found{ 0 };
};

// An arc's time limits from its origin: its end where it has a duration or an epoch, and the time an event's occurrence
// is searched for, both signed by its direction.
struct ArcLimits
{
    std::optional< Tdb > end;
    time_frames::Duration search;
};

[[nodiscard]] inline std::expected< ArcLimits, Error > arc_limits(
    const ArcSetup& s, const FlightSettings& settings, const Tdb& origin )
{
    const double sign = s.backward ? -1.0 : 1.0;
    const auto span = [&]( double seconds ) -> std::expected< time_frames::Duration, Error >
    {
        const auto d = time_frames::Duration::nearest( sign * seconds );
        if ( !d )
        {
            return std::unexpected{ error( s.path, std::format( "{} s is out of an epoch's range", seconds ) ) };
        }
        return *d;
    };
    const auto search = span( settings.event_search );
    if ( !search )
    {
        return std::unexpected{ search.error() };
    }
    ArcLimits out{ .end = std::nullopt, .search = *search };
    if ( const auto& e = s.end_epoch )
    {
        // Section 12.1: an epoch on the wrong side of the origin is the flight's error.
        if ( s.backward ? origin < *e : *e < origin )
        {
            return std::unexpected{ error(
                s.path + ".end", std::format(
                                     "the end {} lies {} the arc's start {}: it flies {}", *e,
                                     s.backward ? "after" : "before", origin, s.backward ? "backward" : "forward" ) ) };
        }
        out.end = *e;
        return out;
    }
    if ( s.duration )
    {
        const auto length = span( *s.duration );
        if ( !length )
        {
            return std::unexpected{ length.error() };
        }
        out.end = origin + *length;
    }
    return out;
}

// The pole of the fraction's axes at t (ICRF's z for ICRF's), or the error at the arc's thrust's axes.
[[nodiscard]] inline std::expected< Vec3d, Error > fraction_pole( const ArcSetup& s, const Tdb& t )
{
    const auto p = axes_pole( s.fraction_axes, t, 0.0 );
    if ( !p )
    {
        return std::unexpected{ error(
            s.path + ".thrust.axes", std::format( "the axes' pole at {}: {}", t, describe( p.error() ) ) ) };
    }
    return *p;
}

// An orbit in the equator's plane has no nodes, where the thrust's arcs are centred.
[[nodiscard]] inline std::optional< Error > without_nodes( const ArcSetup& s, const Tdb& t, const Vec6d& x )
{
    const Vec3d h = x.head< 3 >().cross( x.tail< 3 >() );
    if ( s.fraction_axes.icrf() )
    {
        if ( std::hypot( h[0], h[1] ) > 1e-9 * h.norm() )
        {
            return std::nullopt;
        }
    }
    else
    {
        const auto p = fraction_pole( s, t );
        if ( !p )
        {
            return p.error();
        }
        if ( p->cross( h ).norm() > 1e-9 * h.norm() )
        {
            return std::nullopt;
        }
    }
    return error(
        s.path + ".thrust.fraction",
        "the orbit lies in the equator's plane: its nodes, where the thrust's arcs are centred, are not defined" );
}

// The base's mass over a piece (spec 0027 (3)): the line's while the engine is on, the piece's first mass on a coast.
inline void set_mass( Base& base, std::vector< double >& p, const ArcSetup& s, bool on, double mass, const Tdb& start )
{
    if ( const auto& index = s.model->mass )
    {
        p[*index] = mass;
        base.mass_in_time = true;
        base.mass_start = start;
        base.external_rate = true;
        base.mass_rate = on ? -s.flow : 0.0;
    }
}

// Section 10.6: an angle's event ended at its far side, where g jumps through +-pi across the wrap: no event.
[[nodiscard]] inline bool far_side( const ArcSetup& s, const FlightEnd& at )
{
    if ( !s.function_event || !s.function_event->wraps )
    {
        return false;
    }
    const auto g = reached_value< Base::Error >( *s.function_event, at.epoch, 0.0, at.x );
    return g && std::abs( *g ) > std::numbers::pi / 2.0;
}

// After a piece: an edge (the engine switched by switch_engine), an event's occurrence counted, or the arc's end. None:
// fly on.
[[nodiscard]] inline std::optional< std::expected< void, Error > > after_piece(
    PieceEnd ended, const ArcSetup& s, const FlightSettings& settings, bool timed, PieceState& k, const FlightEnd& at )
{
    switch ( ended )
    {
    case PieceEnd::Edge:
    case PieceEnd::Shadow:
        return std::nullopt;
    case PieceEnd::Event:
        if ( far_side( s, at ) )
        {
            k.search_from = at.epoch; // section 10.6: an angle's wrap, no event
            return std::nullopt;
        }
        if ( ++k.found == s.until.value_or( ArcEvent{} ).occurrence )
        {
            return std::expected< void, Error >{};
        }
        k.search_from = at.epoch;
        return std::nullopt;
    case PieceEnd::Node:
        return std::nullopt;
    case PieceEnd::Time:
        break;
    }
    if ( timed )
    {
        return std::expected< void, Error >{};
    }
    return std::unexpected{ error(
        s.path + ".end", std::format(
                             "occurrence {} of the event not found within {} s {} {}", k.found + 1,
                             settings.event_search, s.backward ? "before" : "after", k.search_from ) ) };
}

// The fraction's switch at ( t, x ): on throughout with a law and no fraction, on within the arcs at the nodes with
// one; off without a law.
[[nodiscard]] inline std::expected< bool, Error > on_at( const ArcSetup& s, const Tdb& t, const Vec6d& x )
{
    if ( !s.law || !s.threshold )
    {
        return s.law.has_value();
    }
    if ( s.fraction_axes.icrf() )
    {
        return node_score( x ) >= *s.threshold;
    }
    const auto p = fraction_pole( s, t );
    if ( !p )
    {
        return std::unexpected{ p.error() };
    }
    return pole_node_score( x, *p ) >= *s.threshold;
}

// Whether the engine of an arc has eclipses: a thrust arc's `eclipses: coast` (spec 0041 2.6).
[[nodiscard]] inline bool shadowed( const ArcSetup& s ) noexcept
{
    return s.law.has_value() && s.eclipses;
}

// The light's switch at ( t, x ) (spec 0041 (2)): the base's shadow factor the threshold or more.
[[nodiscard]] inline std::expected< bool, Error > lit_at(
    const Base& base, const ArcSetup& s, const Tdb& t, const Vec6d& x )
{
    const auto nu = base.shadow( t, 0.0, x );
    if ( !nu )
    {
        return std::unexpected{ error(
            s.path + ".thrust.eclipses", std::format( "the shadow factor at {}: {}", t, describe( nu.error() ) ) ) };
    }
    return *nu >= s.light;
}

// The engine's two switches at ( t, x ) (spec 0041 (3)): the fraction's (on_at) and the light's (in the light without
// eclipses).
[[nodiscard]] inline std::expected< EngineState, Error > engine_at(
    const Base& base, const ArcSetup& s, const Tdb& t, const Vec6d& x )
{
    const auto arc = on_at( s, t, x );
    if ( !arc )
    {
        return std::unexpected{ arc.error() };
    }
    EngineState e{ .arc = *arc, .lit = true };
    if ( shadowed( s ) )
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

// The edge of the thrust's arcs a piece looks for (spec 0030 (4)), `arc` the fraction's switch; none with the engine
// on throughout. Along increasing time an arc ends with the score falling and begins with it rising; backward the
// reverse. An orbit in the equator's plane refused.
[[nodiscard]] inline std::expected< std::optional< EdgeStop >, Error > edge_of(
    const ArcSetup& s, std::optional< double > threshold, bool arc, const FlightEnd& at )
{
    if ( !threshold )
    {
        return std::nullopt;
    }
    if ( auto refused = without_nodes( s, at.epoch, at.x ) )
    {
        return std::unexpected{ std::move( *refused ) };
    }
    return EdgeStop{ .g = { .threshold = *threshold,
                            .column = s.law && std::holds_alternative< CostatesLaw >( *s.law )
                                          ? CostateColumns::threshold
                                          : LawColumns::threshold,
                            .axes = s.fraction_axes },
                     .crossing = arc == s.backward ? Crossing::Rising : Crossing::Falling };
}

// The edges a piece of the engine's state e watches (spec 0041 2.6, as fly_arcs's): the fraction's where the light
// allows the engine on or the arc is off, the light's where the arc allows it or the light is off. The light's crossing
// along increasing time: into the shadow falling, so that a backward flight looks for the edge rising.
[[nodiscard]] inline std::expected< Watching, Error > watching(
    const ArcSetup& s, const EngineState& e, const FlightEnd& at )
{
    const std::optional< double > threshold = s.law ? s.threshold : std::nullopt;
    const bool eclipses = shadowed( s );
    Watching w;
    if ( threshold && ( !eclipses || e.lit || !e.arc ) )
    {
        auto edge = edge_of( s, threshold, e.arc, at );
        if ( !edge )
        {
            return std::unexpected{ std::move( edge.error() ) };
        }
        w.edge = std::move( *edge );
    }
    if ( eclipses && ( e.arc || !e.lit ) )
    {
        w.shadow = e.lit == s.backward ? Crossing::Rising : Crossing::Falling;
    }
    return w;
}

// After a piece that ended at an edge it watched (spec 0041 (3)): that switch turned, the other read again at `at`
// where the piece did not watch it; where the engine changes, the mass's line set there and, with `counted`, the switch
// counted and listed (spec 0041 (5)).
[[nodiscard]] inline std::expected< void, Error > switch_engine(
    const Base& base, const ArcSetup& s, const Watching& w, PieceEnd ended, PieceState& k, const FlightEnd& at,
    FlownArc* counted )
{
    if ( ended != PieceEnd::Edge && ended != PieceEnd::Shadow )
    {
        return {};
    }
    const bool was = k.engine.on();
    if ( ended == PieceEnd::Edge )
    {
        k.engine.arc = !k.engine.arc;
        if ( shadowed( s ) && !w.shadow )
        {
            const auto lit = lit_at( base, s, at.epoch, at.x );
            if ( !lit )
            {
                return std::unexpected{ lit.error() };
            }
            k.engine.lit = *lit;
        }
    }
    else
    {
        k.engine.lit = !k.engine.lit;
        if ( s.law && s.threshold && !w.edge )
        {
            const auto arc = on_at( s, at.epoch, at.x );
            if ( !arc )
            {
                return std::unexpected{ arc.error() };
            }
            k.engine.arc = *arc;
        }
    }
    if ( k.engine.on() != was )
    {
        if ( counted != nullptr )
        {
            ++counted->switches;
            counted->engine.push_back( EngineChange{ .epoch = at.epoch, .on = k.engine.on() } );
        }
        k.line_mass = at.mass;
        k.line_origin = at.epoch;
    }
    return {};
}

// A `costates` law over an arc (section 7.9): its nodes' costates, their epochs (the arc's earlier end first and its
// later end last, t_i = t_start + i T / ( K - 1 ) between), the span between two, its axes' rows and the centre's gm;
// each piece reads the two nodes about it (piece_direction) and ends at the next node epoch inside the arc (node_cut).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct CostatePieces
{
    std::vector< Costates< double > > nodes{};
    std::vector< Tdb > epochs{};
    double span{ 1.0 }; // s
    Mat3d rows{ Mat3d::Identity() };
    double mu{ 0.0 };
    bool backward{ false };
};
// NOLINTEND(readability-redundant-member-init)

// The arc's length [s] flown from `origin`: its duration, or the time to its end's epoch in its direction (section
// 12.1).
[[nodiscard]] inline double arc_length( const ArcSetup& s, const Tdb& origin )
{
    if ( const auto& e = s.end_epoch )
    {
        const double d = ( *e - origin ).to_seconds();
        return s.backward ? -d : d;
    }
    return s.duration.value_or( 0.0 );
}

// The law of a costates arc flown from `origin` (its later end when flown backward), its epochs as arc_limits places
// the far end.
[[nodiscard]] inline CostatePieces costate_pieces( const ArcSetup& s, const CostatesLaw& law, const Tdb& origin )
{
    const double length = arc_length( s, origin );
    const std::size_t k = law.nodes.size();
    CostatePieces out{ .rows = s.law_rows, .mu = s.model->gm, .backward = s.backward };
    for ( const CostateNode& n : law.nodes )
    {
        out.nodes.push_back( n.value );
    }
    const auto span = []( double seconds )
    {
        const auto d = time_frames::Duration::nearest( seconds ); // checked by arc_limits
        return d ? *d : time_frames::Duration{};
    };
    const Tdb start = s.backward ? origin + span( -length ) : origin;
    out.epochs.push_back( start );
    for ( std::size_t i = 1; i + 1 < k; ++i )
    {
        const double share = static_cast< double >( i ) / static_cast< double >( k - 1 );
        out.epochs.push_back( start + span( share * length ) );
    }
    out.epochs.push_back( s.backward ? origin : origin + span( length ) );
    out.span = length > 0.0 ? length / static_cast< double >( k - 1 ) : 1.0;
    return out;
}

// The two nodes a piece from t reads: i with t_i <= t < t_{i+1} flown forward, t_i < t <= t_{i+1} backward.
[[nodiscard]] inline std::size_t segment_of( const CostatePieces& law, const Tdb& t )
{
    const std::size_t last = law.epochs.size() - 2;
    std::size_t i = 0;
    while ( i < last && ( law.backward ? law.epochs[i + 1] < t : law.epochs[i + 1] <= t ) )
    {
        ++i;
    }
    return i;
}

// The direction over a piece from t: the law's own, or a costates law's between the two nodes about t.
template< class D >
[[nodiscard]] D piece_direction( const D& d, const Tdb& /*t*/ )
{
    return d;
}

[[nodiscard]] inline CostateDirection<> piece_direction( const CostatePieces& law, const Tdb& t )
{
    const std::size_t i = segment_of( law, t );
    return CostateDirection<>{ .rows = law.rows,
                               .mu = law.mu,
                               .from = law.nodes[i],
                               .to = law.nodes[i + 1],
                               .offset = ( t - law.epochs[i] ).to_seconds() / law.span,
                               .span = law.span,
                               .epoch = t };
}

template< class D >
using PieceDirection =
    std::remove_cvref_t< decltype( piece_direction( std::declval< const D& >(), std::declval< const Tdb& >() ) ) >;

// A piece's pass-2 layout by its law's direction: a costates law's, or the laws' of two parameters.
template< class D >
struct ColumnsOf
{
    using type = LawColumns;
};

template<>
struct ColumnsOf< CostatePieces >
{
    using type = CostateColumns;
};

template< class D >
using ColumnsFor = ColumnsOf< D >::type;

// The direction over a piece from t in pass 2's duals: the law's own (its parameters on their columns already), or a
// costates law's with its two nodes, offset and span on CostateColumns' law columns 6 to 17.
template< class DD >
[[nodiscard]] DD dual_piece_direction( const DD& d, const Tdb& /*t*/ )
{
    return d;
}

[[nodiscard]] inline CostateDirection< CostateColumns::Dual > dual_piece_direction(
    const CostatePieces& law, const Tdb& t )
{
    using D = CostateColumns::Dual;
    constexpr std::size_t first = CostateColumns::law;
    const CostateDirection<> v = piece_direction( law, t );
    CostateDirection< D > out{ .rows = v.rows,
                               .mu = v.mu,
                               .offset = D::variable( v.offset, first + 10 ),
                               .span = D::variable( v.span, first + 11 ),
                               .epoch = v.epoch };
    for ( std::size_t j = 0; j < 5; ++j )
    {
        const auto r = static_cast< Eigen::Index >( j );
        out.from[r] = D::variable( v.from[r], first + j );
        out.to[r] = D::variable( v.to[r], first + 5 + j );
    }
    return out;
}

template< class DD >
using DualPieceDirection = std::remove_cvref_t< decltype( dual_piece_direction(
    std::declval< const DD& >(), std::declval< const Tdb& >() ) ) >;

// Node i's epoch t_i = t_start + sigma_i T by the arc's columns (section 7.9): t_start its origin flown forward, its
// origin less T backward; sigma_i = i / ( K - 1 ).
[[nodiscard]] inline ArcRow node_epoch_row( const CostatePieces& law, const ArcSetup& s, std::size_t i )
{
    const double sigma = static_cast< double >( i ) / static_cast< double >( law.nodes.size() - 1 );
    ArcRow out = ArcRow::Zero( s.width );
    out[arc_column::epoch] = 1.0;
    out[arc_column::duration] = law.backward ? sigma - 1.0 : sigma;
    return out;
}

// The rows of a piece's law parameters by its arc's columns: a law's two on the arc's law columns; a costates law's two
// nodes on their own columns, its offset ( t - t_i ) / Delta moved by -( d t_i + offset d Delta ) / Delta and its span
// Delta = T / ( K - 1 ) (section 7.9).
template< class D >
[[nodiscard]] Eigen::MatrixXd law_inputs( const D& /*d*/, const ArcSetup& s, const Tdb& /*start*/ )
{
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero( 2, s.width );
    out( 0, arc_column::law ) = 1.0;
    out( 1, arc_column::law + 1 ) = 1.0;
    return out;
}

[[nodiscard]] inline Eigen::MatrixXd law_inputs( const CostatePieces& law, const ArcSetup& s, const Tdb& start )
{
    const std::size_t i = segment_of( law, start );
    const double offset = piece_direction( law, start ).offset;
    Eigen::MatrixXd out = Eigen::MatrixXd::Zero( 12, s.width );
    out.block( 0, arc_column::count + static_cast< Eigen::Index >( 5 * i ), 10, 10 ).setIdentity();
    ArcRow span = ArcRow::Zero( s.width );
    span[arc_column::duration] = 1.0 / static_cast< double >( law.nodes.size() - 1 );
    out.row( 10 ) = -( node_epoch_row( law, s, i ) + offset * span ) / law.span;
    out.row( 11 ) = span;
    return out;
}

// A piece's time end's epoch row: `fallback` (the arc's end, a place's), or where it ended at a node, the node's.
template< class D >
[[nodiscard]] ArcRow piece_end_row(
    const D& /*d*/, const ArcSetup& /*s*/, const PieceRecord& /*r*/, const ArcRow& fallback )
{
    return fallback;
}

[[nodiscard]] inline ArcRow piece_end_row(
    const CostatePieces& law, const ArcSetup& s, const PieceRecord& r, const ArcRow& fallback )
{
    if ( r.ended != PieceEnd::Node )
    {
        return fallback;
    }
    const std::size_t i = segment_of( law, r.start );
    return node_epoch_row( law, s, law.backward ? i : i + 1 );
}

// The node epoch inside the arc a piece from t ends at (a costates law's next, in the flight's direction); none.
template< class D >
[[nodiscard]] std::optional< Tdb > node_cut( const D& /*d*/, const Tdb& /*t*/ )
{
    return std::nullopt;
}

[[nodiscard]] inline std::optional< Tdb > node_cut( const CostatePieces& law, const Tdb& t )
{
    const std::size_t i = segment_of( law, t );
    if ( law.backward )
    {
        return i > 0 ? std::optional< Tdb >{ law.epochs[i] } : std::nullopt;
    }
    return i + 2 < law.epochs.size() ? std::optional< Tdb >{ law.epochs[i + 1] } : std::nullopt;
}

// Whichever of a and b the flight meets first.
[[nodiscard]] inline Tdb first_met( bool backward, const Tdb& a, const Tdb& b )
{
    const bool a_first = backward ? b < a : a < b;
    return a_first ? a : b;
}

// A piece's record started in `records` (none kept without them).
[[nodiscard]] inline PieceRecord* start_record(
    std::vector< PieceRecord >* records, const Tdb& start, const PieceState& k, double base_mass, const Tdb& base_start,
    const Watching& w )
{
    if ( records == nullptr )
    {
        return nullptr;
    }
    records->push_back(
        PieceRecord{ .start = start,
                     .on = k.engine.on(),
                     .line_mass = k.line_mass,
                     .line_origin = k.line_origin,
                     .base_mass = base_mass,
                     .base_start = base_start,
                     .edge = w.edge,
                     .shadow = w.shadow,
                     .ended = PieceEnd::Time,
                     .pass1 = {} } );
    return &records->back();
}

// A piece that ended at its time limit where that is a node epoch (`node`) ended at the node.
inline void at_node( PieceEnd& ended, bool node, PieceRecord* record )
{
    if ( !node || ended != PieceEnd::Time )
    {
        return;
    }
    ended = PieceEnd::Node;
    if ( record != nullptr )
    {
        record->ended = PieceEnd::Node;
    }
}

// An arc's pieces flown from `at` in the model's dynamics `base` (its parameters p), with the law's direction where the
// engine is on: until its duration, or each occurrence of its event in turn; with a fraction below 100 % the engine
// switched at each edge of the arcs centred on the nodes (spec 0030 (4)), in ICRF's axes about the dynamics' centre;
// with eclipses, at each edge of the light (spec 0041 2.6); with a costates law, a piece ended at each node epoch
// inside the arc (section 7.9). With `records`, each piece's pass 1 kept.
template< class D >
[[nodiscard]] std::expected< void, Error > fly_pieces(
    Base& base, std::vector< double >& p, const D& direction, const ArcSetup& s, const FlightSettings& settings,
    FlightEnd& at, FlownArc& out, std::vector< PieceRecord >* records )
{
    const auto limits = arc_limits( s, settings, at.epoch );
    if ( !limits )
    {
        return std::unexpected{ limits.error() };
    }
    if ( limits->end && *limits->end == at.epoch )
    {
        return {}; // an arc of no length
    }
    const auto engine = engine_at( base, s, at.epoch, at.x );
    if ( !engine )
    {
        return std::unexpected{ engine.error() };
    }
    PieceState k{
        .engine = *engine, .line_mass = at.mass, .line_origin = at.epoch, .search_from = at.epoch, .found = 0
    };
    if ( s.law && ( s.threshold || s.eclipses ) )
    {
        out.engine.push_back( EngineChange{ .epoch = at.epoch, .on = k.engine.on() } );
    }
    for ( ;; )
    {
        const auto w = watching( s, k.engine, at );
        if ( !w )
        {
            return std::unexpected{ w.error() };
        }
        const bool on = k.engine.on();
        const double base_mass = on ? k.line_mass : at.mass;
        const Tdb base_start = on ? k.line_origin : at.epoch;
        set_mass( base, p, s, on, base_mass, base_start );
        const std::optional< Tdb > cut = node_cut( direction, at.epoch );
        const Tdb t_max = cut.value_or( limits->end.value_or( k.search_from + limits->search ) );
        const Tdb piece_start = at.epoch;
        PieceRecord* record = start_record( records, piece_start, k, base_mass, base_start, *w );
        const ThrustedArc< Base, PieceDirection< D > > f{ .f = &base,
                                                          .direction = piece_direction( direction, piece_start ),
                                                          .on = on,
                                                          .thrust = s.thrust,
                                                          .flow = s.flow,
                                                          .intercept = k.line_mass,
                                                          .origin = k.line_origin };
        auto ended = fly_piece( f, s, settings, *w, t_max, at, out.solution, record );
        if ( !ended )
        {
            return std::unexpected{ ended.error() };
        }
        at_node( *ended, cut.has_value(), record );
        if ( on )
        {
            at.mass = k.line_mass - s.flow * ( at.epoch - k.line_origin ).to_seconds();
            out.on_time += std::abs( ( at.epoch - piece_start ).to_seconds() );
        }
        if ( auto ok = switch_engine( base, s, *w, *ended, k, at, &out ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        if ( auto done = after_piece( *ended, s, settings, limits->end.has_value(), k, at ) )
        {
            return *done;
        }
    }
}

// Section 7.6's places (increment 4.5): the arc flown again from `at` (its origin) with its thrust, law and fraction
// but not its event (s has none), each piece ended at the next place's epoch as at a duration (`times`, in the flight's
// direction); the state at each place. With `records`, each piece's pass 1 kept with the places its end is, and
// `leading` the places at the origin itself.
template< class D >
[[nodiscard]] std::expected< std::vector< FlightEnd >, Error > fly_place_pieces(
    Base& base, std::vector< double >& p, const D& direction, const ArcSetup& s, const FlightSettings& settings,
    FlightEnd at, const std::vector< Tdb >& times, std::vector< PieceRecord >* records, std::size_t& leading )
{
    std::vector< FlightEnd > out;
    leading = 0;
    const auto engine = engine_at( base, s, at.epoch, at.x );
    if ( !engine )
    {
        return std::unexpected{ engine.error() };
    }
    PieceState k{
        .engine = *engine, .line_mass = at.mass, .line_origin = at.epoch, .search_from = at.epoch, .found = 0
    };
    std::vector< Trajectory< double, 6, time_frames::TimeScale::TDB > > unkept;
    std::size_t next = 0;
    while ( next < times.size() )
    {
        if ( times[next] == at.epoch )
        {
            out.push_back( at );
            if ( records == nullptr || records->empty() )
            {
                ++leading;
            }
            else
            {
                ++records->back().places;
            }
            ++next;
            continue;
        }
        const auto w = watching( s, k.engine, at );
        if ( !w )
        {
            return std::unexpected{ w.error() };
        }
        const bool on = k.engine.on();
        const double base_mass = on ? k.line_mass : at.mass;
        const Tdb base_start = on ? k.line_origin : at.epoch;
        set_mass( base, p, s, on, base_mass, base_start );
        PieceRecord* record = start_record( records, at.epoch, k, base_mass, base_start, *w );
        const ThrustedArc< Base, PieceDirection< D > > f{ .f = &base,
                                                          .direction = piece_direction( direction, at.epoch ),
                                                          .on = on,
                                                          .thrust = s.thrust,
                                                          .flow = s.flow,
                                                          .intercept = k.line_mass,
                                                          .origin = k.line_origin };
        const std::optional< Tdb > cut = node_cut( direction, at.epoch );
        const Tdb t_max = cut ? first_met( s.backward, *cut, times[next] ) : times[next];
        auto ended = fly_piece( f, s, settings, *w, t_max, at, unkept, record );
        if ( !ended )
        {
            return std::unexpected{ ended.error() };
        }
        at_node( *ended, cut && at.epoch != times[next], record );
        if ( on )
        {
            at.mass = k.line_mass - s.flow * ( at.epoch - k.line_origin ).to_seconds();
        }
        if ( auto ok = switch_engine( base, s, *w, *ended, k, at, nullptr ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    return out;
}

// Where an arc's chain of pieces stands (spec 0030 (9) to (11) on section 6.5's arc columns): the state's, the mass's
// and the epoch's rows at the next piece's start, and the mass line's intercept (its origin's motion in it).
struct PieceChain
{
    ArcRows dx;
    ArcRow dm;
    ArcRow dt;
    ArcRow db;
};

// A piece's end by its dynamics' parameters asked as columns (spec 0042 (7)), from zero at the piece's start: the
// state's 6 x K and, at a stop, its time's row (the state's then with (10)); empty where none is asked.
struct ParameterEnd
{
    Eigen::Matrix< double, 6, Eigen::Dynamic > x;
    ArcRow t;
};

// Pass 2 of a piece: its end by the piece's columns, and by its dynamics' parameters asked.
struct PieceEnds
{
    TwoPassEnd end;
    ParameterEnd parameters;
};

// A piece's end e (its partials to the piece's columns, layout Cols) chained onto c: its inputs in the arc's columns
// (the law's `law`), the stop's time or the arc's fixed end, the mass along its line; its own part by the dynamics'
// parameters asked, `by`, on their columns (what they moved before the piece comes through its inputs). `end_row`:
// the epoch's row of a time end; f the piece's dynamics in double (the rate at a fixed end).
template< class Cols, class F >
[[nodiscard]] std::expected< void, Error > chain_piece(
    const ArcSetup& s, const F& f, const PieceRecord& r, const TwoPassEnd& e, const ParameterEnd& by,
    const ArcRow& end_row, const Eigen::MatrixXd& law, PieceChain& c )
{
    Eigen::MatrixXd in = Eigen::MatrixXd::Zero( Cols::inputs, s.width );
    in.topRows< 6 >() = c.dx;
    in.middleRows( Cols::law, law.rows() ) = law;
    in( Cols::thrust, arc_column::thrust ) = 1.0;
    in( Cols::flow, arc_column::flow ) = 1.0;
    in.row( Cols::intercept ) = r.on ? c.db : c.dm;
    in( Cols::threshold, arc_column::threshold ) = 1.0;
    in.row( Cols::inputs - 1 ) = c.dt;
    ArcRows dx = e.x.all * in;
    dx.middleCols( s.parameters_at, by.x.cols() ) += by.x;
    ArcRow dt = end_row;
    ArcRows moved = dx;
    if ( e.stopped )
    {
        dt = e.t_dot * in;
        dt.segment( s.parameters_at, by.t.cols() ) += by.t;
    }
    else
    {
        const auto rate = f( e.t, 0.0, e.x.x );
        if ( !rate )
        {
            return std::unexpected{ error( s.path, "the dynamics at the arc's end" ) };
        }
        moved += *rate * dt;
    }
    if ( r.on )
    {
        c.dm = c.db - s.flow * dt;
        c.dm[arc_column::flow] -= ( e.t - r.line_origin ).to_seconds();
    }
    c.dx = moved;
    c.dt = dt;
    return {};
}

// The terms with a mass alone (section 6.5), for their mass column: their model's dynamics over its parameters, the
// mass among them at `mass`.
struct MassiveTerms
{
    const Base* dynamics{ nullptr };
    std::vector< double >* p{ nullptr };
    std::size_t mass{ 0 };
};

[[nodiscard]] inline Error dynamics_failed( const Base::Error& e )
{
    return to_error( IntegrationError< Base::Error >{ .status = IntegrationStatus::DynamicsFailed, .dynamics = e } );
}

// The terms with a mass at a node at the mass m: their acceleration, and with `jacobian` its Jacobian to the state.
struct MassiveAt
{
    Vec3d a{ Vec3d::Zero() };
    StateJacobian j{ StateJacobian::Zero() };
};

[[nodiscard]] inline std::expected< MassiveAt, Error > massive_at(
    const MassiveTerms& massive, const LobattoNode< time_frames::TimeScale::TDB >& node, double m, bool jacobian )
{
    ( *massive.p )[massive.mass] = m;
    MassiveAt out;
    if ( !jacobian )
    {
        const auto a = ( *massive.dynamics )( node.t_ref, node.dt, node.x );
        if ( !a )
        {
            return std::unexpected{ dynamics_failed( a.error() ) };
        }
        out.a = a->tail< 3 >();
        return out;
    }
    using D6 = math::Dual< double, math::Static< 6 > >;
    Vec< D6, 6 > xd;
    for ( int i = 0; i < 6; ++i )
    {
        xd[i] = D6::variable( node.x[i], static_cast< std::size_t >( i ) );
    }
    const auto a = ( *massive.dynamics )( node.t_ref, node.dt, xd );
    if ( !a )
    {
        return std::unexpected{ dynamics_failed( a.error() ) };
    }
    for ( int r = 0; r < 3; ++r )
    {
        out.a[r] = ( *a )[3 + r].v;
        for ( int c = 0; c < 6; ++c )
        {
            out.j( r, c ) = ( *a )[3 + r].d[static_cast< std::size_t >( c )];
        }
    }
    return out;
}

// The base's node Jacobian to the state: the batch's at the reference mass (none: the base's own at the piece's mass).
[[nodiscard]] inline std::expected< StateJacobian, Error > base_jacobian(
    const Base& base, const LobattoNode< time_frames::TimeScale::TDB >& node, const Base::Mode& mode,
    const StateJacobian* batched )
{
    if ( batched != nullptr )
    {
        return *batched;
    }
    const auto j = node_jacobian< local_capacities[0] >(
        InMode< Base >{ .model = &base, .mode = mode }, node.t_ref, node.dt, node.x );
    if ( !j )
    {
        return std::unexpected{ dynamics_failed( j.error() ) };
    }
    return StateJacobian{ j->template leftCols< 6 >() };
}

// The node Jacobian at a piece's node (section 6.5, layout Cols): the model's to the state in the piece's mass, the
// thrust's columns, and the terms with a mass, a_m linear in 1 / m, on the intercept's column (-a_m / m) and with the
// engine on the flow's ( a_m ( t - origin ) / m ). From a batch at the reference mass m_ref, the terms with a mass
// corrected by ( m_ref / m - 1 ) times their Jacobian there, which is ( 1 - m / m_ref ) times theirs at m.
template< class Cols, class FL >
[[nodiscard]] std::expected< NodeJacobian< Cols::capacity >, Error > piece_jacobian(
    const Base& base, const MassiveTerms& massive, const FL& fl, const PieceRecord& r,
    const LobattoNode< time_frames::TimeScale::TDB >& node, const Base::Mode& mode, const StateJacobian* batched,
    double m_ref )
{
    auto j = base_jacobian( base, node, mode, batched );
    if ( !j )
    {
        return std::unexpected{ j.error() };
    }
    if ( massive.dynamics == nullptr )
    {
        return fl.template with_thrust< Cols::capacity >( *j, node.t_ref, node.dt, node.x );
    }
    const double elapsed = ( node.t_ref - r.base_start ).to_seconds() + node.dt;
    const double m = r.on ? r.base_mass - fl.flow.v * elapsed : r.base_mass;
    const auto at = massive_at( massive, node, m, batched != nullptr );
    if ( !at )
    {
        return std::unexpected{ at.error() };
    }
    if ( batched != nullptr )
    {
        *j += ( 1.0 - m / m_ref ) * at->j;
    }
    NodeJacobian< Cols::capacity > out = fl.template with_thrust< Cols::capacity >( *j, node.t_ref, node.dt, node.x );
    out.col( Cols::intercept ) -= at->a / m;
    if ( r.on )
    {
        out.col( Cols::flow ) += at->a * ( elapsed / m );
    }
    return out;
}

// An arc of no length: its end moves with its duration at its origin's rate.
template< class D >
[[nodiscard]] std::expected< void, Error > no_length(
    Base& base, std::vector< double >& p, const D& direction, const ArcSetup& s, const FlightEnd& origin,
    const ArcRow& end_row, PieceChain& c )
{
    const auto engine = engine_at( base, s, origin.epoch, origin.x );
    if ( !engine )
    {
        return std::unexpected{ engine.error() };
    }
    const bool on = engine->on();
    set_mass( base, p, s, on, origin.mass, origin.epoch );
    const ThrustedArc< Base, PieceDirection< D > > f{ .f = &base,
                                                      .direction = piece_direction( direction, origin.epoch ),
                                                      .on = on,
                                                      .thrust = s.thrust,
                                                      .flow = s.flow,
                                                      .intercept = origin.mass,
                                                      .origin = origin.epoch };
    const auto rate = f( origin.epoch, 0.0, origin.x );
    if ( !rate )
    {
        return std::unexpected{ dynamics_failed( rate.error() ) };
    }
    const ArcRow moved = end_row - c.dt;
    c.dx += *rate * moved;
    if ( on )
    {
        c.dm -= s.flow * moved;
    }
    c.dt = end_row;
    return {};
}

// Spec 0042 (7) on one piece, for its dynamics' parameters asked as columns: the forcing at the piece's nodes from the
// model in dual parameters (parameter_jacobians, the terms with a mass on the piece's own mass line, p as set_mass
// left it), each step's Lobatto solve on the piece's own Jacobians to the state (`jac`'s first six columns) with the
// forcing in the parameters' place, composed from zero at the piece's start; at a stop the time's row from the stop's
// partial by the state there (stop_time_by_state: no stop reads a dynamics' parameter) and (10). The model's shadow
// contacts are continuous switches, so no saltation; `arc` the piece's own pass 2 (its steps, its end).
template< std::size_t C, class F, class Stop, class Arc >
[[nodiscard]] std::expected< ParameterEnd, Error > parameter_end(
    const F& f, const Stop& stop, const EventSettings& events, const ArcSetup& s, const PieceRecord& r,
    std::span< const double > p, const LobattoTableau& tableau, const EventNodes& nodes,
    std::span< const NodeJacobian< C > > jac, const Arc& arc )
{
    static_assert( continuous_switches< Base > );
    constexpr std::size_t wide = local_capacities.back(); // the state's six columns and up to max_arc_parameters
    static_assert( 6 + max_arc_parameters <= wide );
    const auto count = static_cast< Eigen::Index >( s.parameters.size() );
    const std::optional< ParameterMassLine > line =
        s.model->mass ? std::optional{ ParameterMassLine{ .start = r.base_start, .rate = r.on ? -s.flow : 0.0 } }
                      : std::nullopt;
    Eigen::Matrix< double, 3, Eigen::Dynamic > forcing;
    if ( auto ok = parameter_jacobians( s.model->model, p, nodes.nodes, s.parameters, line, forcing ); !ok )
    {
        return std::unexpected{ error( s.path, ok.error().message ) };
    }
    const auto& steps = arc.nominal.trajectory.segments;
    const std::size_t stages = tableau.nodes;
    StepTangent< wide > l = StepTangent< wide >::Identity();
    std::vector< NodeJacobian< wide > > at_nodes( stages );
    for ( std::size_t i = 0; i < steps.size(); ++i )
    {
        for ( std::size_t j = 0; j < stages; ++j )
        {
            const std::size_t node = nodes.first[i] + j;
            at_nodes[j].setZero();
            at_nodes[j].template leftCols< 6 >() = jac[node].template leftCols< 6 >();
            at_nodes[j].middleCols( 6, count ) =
                forcing.middleCols( static_cast< Eigen::Index >( node ) * count, count );
        }
        LobattoStep< wide > step;
        if ( !lobatto_solve< wide >( tableau, steps[i].h, std::span< const NodeJacobian< wide > >{ at_nodes }, step ) )
        {
            return std::unexpected{ error( s.path, describe( IntegrationStatus::SingularCollocation ) ) };
        }
        l = compose_step< wide >( step.y, l );
    }
    ParameterEnd out{ .x = l.middleCols( 6, count ), .t = ArcRow::Zero( count ) };
    if ( !arc.nominal.state.stopped )
    {
        return out;
    }
    const auto by_state = stop_time_by_state< C >( f, stop, events, arc.nominal, arc.modes.back() );
    if ( !by_state )
    {
        return std::unexpected{ error( s.path, by_state.error().message ) };
    }
    const auto& end = arc.nominal.trajectory.end;
    const auto rate = f( end.t, 0.0, end.x );
    if ( !rate )
    {
        return std::unexpected{ error( s.path, "the dynamics at the arc's end" ) };
    }
    out.t = *by_state * out.x;
    out.x += *rate * out.t;
    return out;
}

// Pass 2 of one piece (section 6.5, layout Cols): its node Jacobians, the steps' solves and their composition with
// the stop; then its end by its dynamics' parameters asked (spec 0042 (7); p the base's parameters).
template< class Cols, class F, class FL >
[[nodiscard]] std::expected< PieceEnds, Error > piece_pass2(
    const Base& base, const MassiveTerms& massive, const F& f, const FL& fl, const ArcSetup& s,
    std::span< const double > p, const LobattoTableau& tableau, const EventSettings& events, PieceRecord& r )
{
    if ( r.base.empty() )
    {
        r.nodes = event_nodes( tableau, r.pass1 );
    }
    const EventNodes& nodes = r.nodes;
    std::vector< NodeJacobian< Cols::capacity > > jac( nodes.nodes.size() );
    for ( std::size_t j = 0; j < nodes.nodes.size(); ++j )
    {
        auto nj = piece_jacobian< Cols >(
            base, massive, fl, r, nodes.nodes[j], r.pass1.modes[nodes.step[j]], r.base.empty() ? nullptr : &r.base[j],
            s.model->reference_mass );
        if ( !nj )
        {
            return std::unexpected{ nj.error() };
        }
        jac[j] = *nj;
    }
    const std::span< const NodeJacobian< Cols::capacity > > js{ jac };
    return with_stops(
        s, base, r.edge, r.shadow,
        [&]( const auto& stop, const auto& /*kind*/ ) -> std::expected< PieceEnds, Error >
        {
            auto arc = two_pass_events_from< Cols::capacity >(
                f, fl, Cols::parameters, stop, std::move( r.pass1 ), tableau, nodes, js, events );
            if ( !arc )
            {
                return std::unexpected{ arc.error() };
            }
            ParameterEnd by{ .x = {}, .t = {} };
            if ( !s.parameters.empty() )
            {
                auto asked = parameter_end< Cols::capacity >( f, stop, events, s, r, p, tableau, nodes, js, *arc );
                if ( !asked )
                {
                    return std::unexpected{ asked.error() };
                }
                by = std::move( *asked );
            }
            return PieceEnds{ .end = std::move( arc->end ), .parameters = std::move( by ) };
        } );
}

// Pass 2's chain over an arc's pieces on this thread (section 6.5) onto c: each piece's end chained, a time end's epoch
// row end_row( i ) for piece i (a node's where it ended at one), then each( i, c ). D, DD: the law's direction in
// double and in pass 2's duals (a costates law's: its pieces, each piece's duals made for it).
template< class D, class DD, class EndRow, class Each >
[[nodiscard]] std::expected< void, Error > pieces_pass2(
    Base& base, std::vector< double >& p, const D& direction, const DD& dual_direction, const ArcSetup& s,
    const FlightSettings& settings, std::vector< PieceRecord >& records, const EndRow& end_row, const Each& each,
    PieceChain& c )
{
    using Cols = ColumnsFor< D >;
    using PieceDual = Cols::Dual;
    const FlownModel& fm = *s.model;
    const auto tableau = lobatto_tableau( settings.nodes );
    if ( !tableau )
    {
        return std::unexpected{ tableau.error() };
    }
    const EventSettings events{ .tol_t = settings.options.event_tolerance,
                                .cooldown = 10.0 * settings.options.event_tolerance };
    std::vector< double > pm;
    std::optional< Base > massive_dynamics;
    if ( fm.massive )
    {
        pm.assign( fm.massive->parameters().begin(), fm.massive->parameters().end() );
        auto d = fm.massive->dynamics( std::span< const double >{ pm } );
        if ( !d )
        {
            return std::unexpected{ d.error() };
        }
        massive_dynamics = *d;
    }
    const MassiveTerms massive{ .dynamics = massive_dynamics ? &*massive_dynamics : nullptr,
                                .p = &pm,
                                .mass = fm.massive_mass };
    for ( std::size_t i = 0; i < records.size(); ++i )
    {
        PieceRecord& r = records[i];
        if ( r.on && ( i == 0 || !records[i - 1].on ) )
        {
            c.db = c.dm + s.flow * c.dt; // the line set where the engine comes on (its origin a number)
        }
        set_mass( base, p, s, r.on, r.base_mass, r.base_start );
        const ThrustedArc< Base, PieceDirection< D > > f{ .f = &base,
                                                          .direction = piece_direction( direction, r.start ),
                                                          .on = r.on,
                                                          .thrust = s.thrust,
                                                          .flow = s.flow,
                                                          .intercept = r.line_mass,
                                                          .origin = r.line_origin };
        const ThrustedArc< Base, DualPieceDirection< DD >, PieceDual > fl{
            .f = &base,
            .direction = dual_piece_direction( dual_direction, r.start ),
            .on = r.on,
            .thrust = PieceDual::variable( s.thrust, Cols::thrust ),
            .flow = PieceDual::variable( s.flow, Cols::flow ),
            .intercept = PieceDual::variable( r.line_mass, Cols::intercept ),
            .origin = r.line_origin
        };
        const auto ends = piece_pass2< Cols >( base, massive, f, fl, s, p, *tableau, events, r );
        if ( !ends )
        {
            return std::unexpected{ ends.error() };
        }
        if ( auto ok = chain_piece< Cols >(
                 s, f, r, ends->end, ends->parameters, piece_end_row( direction, s, r, end_row( i ) ),
                 law_inputs( direction, s, r.start ), c );
             !ok )
        {
            return std::unexpected{ ok.error() };
        }
        each( i, c );
    }
    return {};
}

// The chain at an arc's origin: the identity on the state, the mass and the epoch.
[[nodiscard]] inline PieceChain origin_chain( const ArcSetup& s )
{
    PieceChain c{ .dx = ArcRows::Zero( 6, s.width ),
                  .dm = ArcRow::Zero( s.width ),
                  .dt = ArcRow::Zero( s.width ),
                  .db = ArcRow::Zero( s.width ) };
    c.dx.leftCols< 6 >().setIdentity();
    c.dm[arc_column::mass] = 1.0;
    c.dt[arc_column::epoch] = 1.0;
    return c;
}

[[nodiscard]] inline ArcEndRows chain_rows( const PieceChain& c )
{
    ArcEndRows out( 8, c.dx.cols() );
    out.topRows< 6 >() = c.dx;
    out.row( 6 ) = c.dm;
    out.row( 7 ) = c.dt;
    return out;
}

// Pass 2 of an arc's pieces on this thread (section 6.5), chained onto the arc's columns from its origin: the far end's
// rows ( x, mass, epoch ) by the arc's columns. D, DD: the law's direction in double and in pass 2's duals.
template< class D, class DD >
[[nodiscard]] std::expected< ArcEndRows, Error > arc_pass2(
    Base& base, std::vector< double >& p, const D& direction, const DD& dual_direction, const ArcSetup& s,
    const FlightSettings& settings, const FlightEnd& origin, std::vector< PieceRecord >& records )
{
    PieceChain c = origin_chain( s );
    ArcRow end_row = c.dt;
    end_row[arc_column::duration] = s.backward ? -1.0 : 1.0;
    if ( records.empty() )
    {
        if ( auto ok = no_length( base, p, direction, s, origin, end_row, c ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    if ( auto ok = pieces_pass2(
             base, p, direction, dual_direction, s, settings, records, [&]( std::size_t ) { return end_row; },
             []( std::size_t, const PieceChain& ) {}, c );
         !ok )
    {
        return std::unexpected{ ok.error() };
    }
    return chain_rows( c );
}

// Pass 2 of an arc's places (section 7.6) on this thread from their flight's pieces: each place's rows ( x, mass, epoch
// ) by the arc's columns, in the order flown, its epoch's row ( 1 - sigma ) times the origin's plus sigma times the far
// end's (`far`, from the arc's own pass 2), or zero for places at epochs (`fixed`: spec 0042 section 4.3, part 3); a
// place at the origin's epoch moved there at the origin's rate.
template< class D, class DD >
[[nodiscard]] std::expected< std::vector< ArcEndRows >, Error > place_pass2(
    Base& base, std::vector< double >& p, const D& direction, const DD& dual_direction, const ArcSetup& s,
    const FlightSettings& settings, const FlightEnd& origin, const std::vector< double >& sigma, bool fixed,
    const ArcRow& far, std::vector< PieceRecord >& records, std::size_t leading )
{
    PieceChain c = origin_chain( s );
    const ArcRow start = c.dt;
    const auto row_of = [&]( std::size_t place ) -> ArcRow
    {
        if ( fixed )
        {
            return ArcRow::Zero( s.width );
        }
        return ( 1.0 - sigma[place] ) * start + sigma[place] * far;
    };
    std::vector< ArcEndRows > out;
    for ( std::size_t i = 0; i < leading && i < sigma.size(); ++i )
    {
        PieceChain moved = c;
        if ( auto ok = no_length( base, p, direction, s, origin, row_of( i ), moved ); !ok )
        {
            return std::unexpected{ ok.error() };
        }
        out.push_back( chain_rows( moved ) );
    }
    // The epoch row of the place a piece's time end is.
    std::vector< ArcRow > ends( records.size(), start );
    std::size_t place = leading;
    for ( std::size_t i = 0; i < records.size(); ++i )
    {
        if ( place < sigma.size() )
        {
            ends[i] = row_of( place );
        }
        place += records[i].places;
    }
    if ( auto ok = pieces_pass2(
             base, p, direction, dual_direction, s, settings, records, [&]( std::size_t i ) { return ends[i]; },
             [&]( std::size_t i, const PieceChain& at )
             {
                 for ( std::size_t k = 0; k < records[i].places; ++k )
                 {
                     out.push_back( chain_rows( at ) );
                 }
             },
             c );
         !ok )
    {
        return std::unexpected{ ok.error() };
    }
    return out;
}

// A costates law's free nodes' columns (section 7.9): each node's five rows by its four unknowns on its sphere.
inline void add_nodes( PartialsSum& sum, const ArcSetup& s, const ArcEndRows& rows )
{
    const auto* law = s.law ? std::get_if< CostatesLaw >( &*s.law ) : nullptr;
    if ( law == nullptr )
    {
        return;
    }
    for ( std::size_t i = 0; i < law->nodes.size() && i < s.columns.nodes.size(); ++i )
    {
        if ( const auto first = s.columns.nodes[i] )
        {
            const CostateBasis map = variables_impl::sphere_map( law->nodes[i] );
            const ArcEndRows block = rows.middleCols( arc_column::count + static_cast< Eigen::Index >( 5 * i ), 5 );
            for ( std::size_t k = 0; k < 4; ++k )
            {
                sum.add( *first + k, EndRows{ block * map.col( static_cast< Eigen::Index >( k ) ) } );
            }
        }
    }
}

// An arc's far end by the trajectory's columns (section 6.5): its origin's rows, its own columns' variables.
[[nodiscard]] inline EndPartials arc_partials( const ArcSetup& s, const ArcEndRows& rows, const EndPartials& origin )
{
    PartialsSum sum;
    Eigen::Matrix< double, 8, 8 > lead{ rows.leftCols< 8 >() };
    const ArcColumns& c = s.columns;
    if ( s.end_epoch )
    {
        // Section 12.1: the duration is sign ( E - t_origin ), its column the end epoch's and less the origin's epoch.
        const double sign = s.backward ? -1.0 : 1.0;
        lead.col( arc_column::epoch ) -= sign * rows.col( arc_column::duration );
        sum.add( c.end_epoch, EndRows{ sign * rows.col( arc_column::duration ) } );
    }
    sum.add( lead, origin );
    if ( s.impulse )
    {
        sum.add( c.delta_v, rows.col( impulse_column::delta_v ) );
        sum.add( c.law[0], rows.col( arc_column::law ) );
        sum.add( c.law[1], rows.col( arc_column::law + 1 ) );
        sum.add( c.mass_drop, rows.col( impulse_column::drop ) );
        sum.add( c.specific_impulse, rows.col( impulse_column::specific_impulse ) );
        return sum.done();
    }
    sum.add( c.duration, rows.col( arc_column::duration ) );
    sum.add( c.law[0], rows.col( arc_column::law ) );
    sum.add( c.law[1], rows.col( arc_column::law + 1 ) );
    // flow = F / ( g0 Isp ).
    const double g0_isp = standard_gravity_km_s2 * s.specific_impulse;
    sum.add( c.thrust, EndRows{ rows.col( arc_column::thrust ) + rows.col( arc_column::flow ) / g0_isp } );
    sum.add( c.specific_impulse, EndRows{ rows.col( arc_column::flow ) * ( -s.flow / s.specific_impulse ) } );
    // threshold = cos^2( pi phi / 2 ).
    sum.add(
        c.fraction, EndRows{ rows.col( arc_column::threshold ) *
                             ( -0.5 * std::numbers::pi * std::sin( std::numbers::pi * s.fraction ) ) } );
    add_nodes( sum, s, rows );
    // Spec 0042 (7): the dynamics' parameters asked.
    for ( std::size_t k = 0; k < s.parameters.size(); ++k )
    {
        sum.add( s.parameter_columns[k], EndRows{ rows.col( s.parameters_at + static_cast< Eigen::Index >( k ) ) } );
    }
    return sum.done();
}

// The law's direction in double and in pass 2's duals (the parameters on `law_column` and the next: a piece's 6 and 7,
// an impulse's the arc's 9 and 10), handed to fly; a costates law's pieces over the arc flown from `origin` for both
// (section 7.9: each piece's duals made for it, dual_piece_direction).
template< class Fly >
[[nodiscard]] auto with_directions(
    const ArcSetup& s, const Tdb& origin, const Fly& fly, std::size_t law_column = LawColumns::law )
{
    if ( !s.law )
    {
        return fly( AlongTrackDirection{}, AlongTrackDirection{} );
    }
    return std::visit(
        [&]< class L >( const L& law )
        {
            if constexpr ( std::same_as< L, SphericalLaw > )
            {
                return fly(
                    SphericalDirection<>{
                        .frame = law.frame, .in_plane = law.in_plane.value, .out_of_plane = law.out_of_plane.value },
                    SphericalDirection< Dual >{ .frame = law.frame,
                                                .in_plane = Dual::variable( law.in_plane.value, law_column ),
                                                .out_of_plane =
                                                    Dual::variable( law.out_of_plane.value, law_column + 1 ) } );
            }
            else if constexpr ( std::same_as< L, StereographicLaw > )
            {
                return fly(
                    StereographicDirection<>{ .frame = law.frame, .u = law.u.value, .w = law.w.value },
                    StereographicDirection< Dual >{ .frame = law.frame,
                                                    .u = Dual::variable( law.u.value, law_column ),
                                                    .w = Dual::variable( law.w.value, law_column + 1 ) } );
            }
            else if constexpr ( std::same_as< L, CostatesLaw > )
            {
                const CostatePieces pieces = costate_pieces( s, law, origin );
                return fly( pieces, pieces );
            }
            else
            {
                return fly( AlongTrackDirection{}, AlongTrackDirection{} );
            }
        },
        *s.law );
}

// body( dynamics, p ): the model's dynamics over its own copy of the parameters, for one thread.
template< class Body >
[[nodiscard]] std::expected< void, Error > with_model( const FlownModel& fm, const Body& body )
{
    std::vector< double > p( fm.model.parameters().begin(), fm.model.parameters().end() );
    auto base = fm.model.dynamics( std::span< const double >{ p } );
    if ( !base )
    {
        return std::unexpected{ base.error() };
    }
    return body( *base, p );
}

// An impulse (section 7.3) on the state x and the mass: the velocity changed by dv along the law's direction in the
// state before, the mass by the rocket equation, m exp( -dv / ( g0 Isp ) ), with a thruster, else less the drop. S:
// double, or pass 2's dual.
template< class S, class D >
void impulse_after(
    Vec< S, 6 >& x, S& mass, const ArcSetup& s, const D& direction, const S& dv, const S& isp, const S& drop )
{
    if constexpr ( std::invocable< const D&, const Vec< S, 6 >& > ) // a costates law is refused (check_trajectory)
    {
        if ( s.law )
        {
            const Vec3< S > d = direction( x );
            for ( int k = 0; k < 3; ++k )
            {
                x[3 + k] += dv * d[k];
            }
        }
    }
    mass = s.rocket ? mass * exp( -dv / ( standard_gravity_km_s2 * isp ) ) : mass - drop;
}

// The mass before an impulse flown backward (section 12.5): m⁺ exp( dv / ( g0 Isp ) ) with a thruster, else plus the
// drop. S: double, or pass 2's dual.
template< class S >
[[nodiscard]] S mass_before( const ArcSetup& s, const S& mass, const S& dv, const S& isp, const S& drop )
{
    return s.rocket ? mass * exp( dv / ( standard_gravity_km_s2 * isp ) ) : mass + drop;
}

// Section 12.5 (6) at the velocity v before an impulse flown backward to the state `after`: G( v ) = v + dv d( r, v )
// − v⁺ and its Jacobian J = I + dv ∂d/∂v, by a dual of three columns.
template< class D >
[[nodiscard]] std::pair< Vec3d, Mat3d > impulse_residual(
    const Vec6d& after, const Vec3d& v, double dv, const D& direction )
{
    using D3 = math::Dual< double, math::Static< 3 > >;
    Vec< D3, 6 > y;
    for ( int k = 0; k < 3; ++k )
    {
        y[k] = D3{ after[k] };
        y[3 + k] = D3::variable( v[k], static_cast< std::size_t >( k ) );
    }
    const Vec3< D3 > d = direction( y );
    std::pair< Vec3d, Mat3d > out;
    for ( int i = 0; i < 3; ++i )
    {
        const D3 g = y[3 + i] + dv * d[i] - after[3 + i];
        out.first[i] = g.v;
        for ( int k = 0; k < 3; ++k )
        {
            out.second( i, k ) = g.d[static_cast< std::size_t >( k )];
        }
    }
    return out;
}

// The velocity before an impulse flown backward to the state `after` (section 12.5): (6) by Newton's method from the
// law's direction in the state after's axes, until a step is within 4 ulps of | v⁺ | + dv, at most 20 steps.
template< class D >
[[nodiscard]] std::expected< Vec3d, std::string > velocity_before( const Vec6d& after, double dv, const D& direction )
{
    constexpr int max_steps = 20;
    const Vec3d v_after = after.tail< 3 >();
    Vec3d v = v_after - dv * direction( after );
    const double tolerance = 4.0 * std::numeric_limits< double >::epsilon() * ( v_after.norm() + dv );
    for ( int k = 0; k < max_steps; ++k )
    {
        const auto [g, j] = impulse_residual( after, v, dv, direction );
        const Vec3d step = j.partialPivLu().solve( g );
        if ( !step.allFinite() )
        {
            break;
        }
        v -= step;
        if ( step.norm() <= tolerance )
        {
            return v;
        }
    }
    return std::unexpected{ std::format(
        "an impulse flown backward: no velocity before it gives the state after by its law (Newton's method did not "
        "converge in {} steps)",
        max_steps ) };
}

// An impulse flown from `from`: an instant, its end at its start's epoch. Flown backward (section 12.5), `from` is the
// state after it and the state before comes from (6), its law in that state's axes.
[[nodiscard]] inline std::expected< FlownArc, Error > fly_impulse( const ArcSetup& s, const FlightEnd& from )
{
    if ( !s.backward )
    {
        FlownArc out{ .direction = ArcDirection::Forward, .start = from };
        out.end = with_directions(
            s, from.epoch,
            [&]< class D, class DD >( const D& direction, const DD& /*dual*/ )
            {
                FlightEnd end = from;
                impulse_after( end.x, end.mass, s, direction, s.delta_v, s.specific_impulse, s.drop );
                return end;
            } );
        return out;
    }
    return with_directions(
        s, from.epoch,
        [&]< class D, class DD >( const D& direction, const DD& /*dual*/ ) -> std::expected< FlownArc, Error >
        {
            FlownArc out{ .direction = ArcDirection::Backward, .start = from, .end = from };
            if constexpr ( std::invocable< const D&, const Vec6d& > ) // a costates law is refused (check_trajectory)
            {
                if ( s.law )
                {
                    const auto v = velocity_before( from.x, s.delta_v, direction );
                    if ( !v )
                    {
                        return std::unexpected{ error( s.path, v.error() ) };
                    }
                    out.start.x.tail< 3 >() = *v;
                }
            }
            out.start.mass = mass_before( s, from.mass, s.delta_v, s.specific_impulse, s.drop );
            return out;
        } );
}

// One arc flown from `from` (its origin): the model's dynamics with the arc's mass, and with its law where it thrusts;
// with `records`, each piece's pass 1 kept there. An impulse at once.
[[nodiscard]] inline std::expected< FlownArc, Error > fly_arc(
    const ArcSetup& s, const FlightEnd& from, const FlightSettings& settings, std::vector< PieceRecord >* records )
{
    if ( s.impulse )
    {
        return fly_impulse( s, from );
    }
    FlownArc out{ .direction = s.backward ? ArcDirection::Backward : ArcDirection::Forward };
    FlightEnd far = from;
    const auto flown = with_model(
        *s.model,
        [&]( Base& base, std::vector< double >& p )
        {
            return with_directions(
                s, from.epoch, [&]< class D, class DD >( const D& direction, const DD& /*dual*/ )
                { return fly_pieces( base, p, direction, s, settings, far, out, records ); } );
        } );
    if ( !flown )
    {
        return std::unexpected{ flown.error() };
    }
    out.start = s.backward ? far : from;
    out.end = s.backward ? from : far;
    if ( s.backward )
    {
        std::ranges::reverse( out.solution );
    }
    return out;
}

// The state at boundary b (the plan's): its control point's (section 12.1).
[[nodiscard]] inline StateDescription state_at( const TrajectoryDescription& t, std::size_t b )
{
    const TimelineEntry* c = timeline_of( t ).control( b );
    return c != nullptr ? state_of( *c ) : StateDescription{};
}

// The address of the state at boundary b: its control point's.
[[nodiscard]] inline std::string state_path( const TrajectoryDescription& t, std::size_t b )
{
    const TimelineEntry* c = timeline_of( t ).control( b );
    return c != nullptr ? detail::trajectory_impl::entry_path( *c ) : std::string{ "timeline" };
}

// Named axes as a view (sections 7.1, 9.1 and 10.3): ICRF's, the Earth's equator or ITRF from the model's Earth
// orientation table, two bodies' from their chain in the model's ephemerides (`chains`, resolved with the model), or
// another body's from its orientation (spec 0034 section 2.3, resolved there too).
[[nodiscard]] inline std::expected< OrbitAxesView, Error > axes_view(
    const UniverseDescription& universe, const config::Ref< UniverseAxes >& ref, const Model& model,
    const RotatingChains& chains, const std::string& path )
{
    if ( ref.name == icrf_axes )
    {
        return OrbitAxesView{};
    }
    const UniverseAxes* a = detail::trajectory_impl::named( universe.axes, ref.name ); // checked before
    if ( a != nullptr && a->type == AxesType::Rotating )
    {
        auto v = chains.view( *a );
        if ( !v )
        {
            return std::unexpected{ error( path, std::move( v.error() ) ) };
        }
        return *v;
    }
    if ( a != nullptr && a->model && *a->model != AxesModel::Itrf )
    {
        auto v = chains.body_view( *a );
        if ( !v )
        {
            return std::unexpected{ error( path, std::move( v.error() ) ) };
        }
        return *v;
    }
    const time_frames::EarthOrientationTable table = model.earth_orientation();
    if ( a == nullptr || table.count == 0 )
    {
        return std::unexpected{ error(
            path, std::format(
                      "the Earth's axes ({}) need their dynamics' Earth orientation: the universe's "
                      "earth_orientation and the dynamics' span",
                      ref.name ) ) };
    }
    return OrbitAxesView{ .source = a->type == AxesType::BodyFixed ? PoleSource::Itrf : PoleSource::Earth,
                          .earth = table,
                          .fixed = a->epoch.has_value(),
                          .epoch = a->epoch.value_or( Tdb{} ) };
}

// What a function's setup reads of the dynamics it is flown in (section 10.5): the model, whose ephemerides give the
// chains (kept alive by `owner`, none where the model outlives them), and the universe's rotating axes resolved with
// it (section 10.3).
struct FunctionModel
{
    const Model* model{ nullptr };
    std::shared_ptr< const void > owner;
    const RotatingChains* chains{ nullptr };
};

// The function's body (section 10.4: its gm required by the elements alone) and, for the place, its ellipsoid.
[[nodiscard]] inline std::expected< void, Error > function_body(
    const UniverseDescription& universe, const std::string& body, const std::string& path, FunctionSetup& out )
{
    const auto gm = gm_of( universe, body, path );
    if ( !gm && needs_gm( out.function ) )
    {
        return std::unexpected{ gm.error() };
    }
    out.gm = gm.value_or( 0.0 );
    if ( traits( out.function ).fixed )
    {
        const UniverseBody* b = detail::trajectory_impl::named( universe.bodies, body );
        const ShapeDescription shape = b != nullptr ? b->shape.value_or( ShapeDescription{} ) : ShapeDescription{};
        out.ellipsoid = { .equatorial_radius = shape.equatorial_radius, .flattening = shape.flattening };
    }
    return {};
}

// A station's look (section 9.3): its body's gm (an arc's revolutions for the places over it, section 7.6), its
// body-fixed axes, its place, horizontal axes and mask.
[[nodiscard]] inline std::expected< void, Error > function_station(
    const UniverseDescription& universe, const UniverseStation& s, const FunctionModel& m, const std::string& path,
    FunctionSetup& out )
{
    const UniverseBody* b = detail::trajectory_impl::named( universe.bodies, s.body.name );
    if ( b == nullptr || !b->shape )
    {
        return std::unexpected{ error( path, std::format( "{}: the universe resolved checks it", s.name ) ) };
    }
    const auto gm = gm_of( universe, s.body.name, path );
    if ( !gm )
    {
        return std::unexpected{ gm.error() };
    }
    out.gm = *gm;
    const auto view = axes_view( universe, s.axes, *m.model, *m.chains, path );
    if ( !view )
    {
        return std::unexpected{ view.error() };
    }
    const time_frames::Geodetic< double > place{ .latitude = s.latitude, .longitude = s.longitude, .height = s.height };
    out.axes = *view;
    out.site = time_frames::station_position(
        place, time_frames::StationEllipsoid{ .equatorial_radius = b->shape->equatorial_radius,
                                              .flattening = b->shape->flattening } );
    out.horizontal = time_frames::topocentric_axes( place );
    out.mask = s.mask;
    out.horizon.clear();
    for ( const HorizonPointDescription& h : s.horizon )
    {
        out.horizon.push_back( time_frames::HorizonPoint{ .azimuth = h.azimuth, .elevation = h.elevation } );
    }
    return {};
}

// Section 9.4: the chain of the function's body about the centre of the dynamics, where they differ (section 11.3: on
// a three-body model's circles).
[[nodiscard]] inline std::expected< void, Error > function_chain(
    const UniverseDescription& universe, std::string_view center, const std::string& body, const FunctionModel& m,
    const std::string& path, FunctionSetup& out )
{
    const UniverseBody* b = detail::trajectory_impl::named( universe.bodies, body );
    const UniverseBody* c = detail::trajectory_impl::named( universe.bodies, center );
    if ( b == nullptr || c == nullptr )
    {
        return std::unexpected{ error(
            path, std::format( "{}'s and {}'s NAIF ids: the universe resolved gives them", body, center ) ) };
    }
    auto chain = model_chain( *m.model, m.owner, *b, *c );
    if ( !chain )
    {
        return std::unexpected{ error( path, chain.error() ) };
    }
    out.about = std::move( *chain );
    return {};
}

// Spec 0037 section 2: a body's radius as an occulter or the light, spec 0014's: its shape's equatorial radius, else
// its radius (a text kernel's BODYnnn_RADII).
[[nodiscard]] inline std::optional< double > shadow_radius( const UniverseBody& b )
{
    if ( b.shape )
    {
        return b.shape->equatorial_radius;
    }
    return b.radius;
}

// The error of a body without the radius `what` needs.
[[nodiscard]] inline std::string no_radius( std::string_view what, const UniverseBody& b )
{
    return std::format(
        "{} needs {}'s radius: give it a shape (equatorial_radius) or a text kernel with BODY{}_RADII among the "
        "universe's constants",
        what, b.name, b.naif_id.value_or( 0 ) );
}

// Spec 0037 sections 2 and 4: the Sun (the universe's body of NAIF id 10) of the shadow's functions and the beta
// angle, and for the shadow's the radii of the Sun and of the occulter, the function's body (the checks require it;
// the centre where there is none).
[[nodiscard]] inline std::expected< const UniverseBody*, Error > function_light(
    const UniverseDescription& universe, std::string_view center,
    const std::optional< config::Ref< UniverseBody > >& body, const std::string& path, FunctionSetup& out )
{
    const auto sun = std::ranges::find_if( universe.bodies, []( const UniverseBody& b ) { return b.naif_id == 10; } );
    if ( sun == universe.bodies.end() )
    {
        return std::unexpected{ error(
            path, std::format(
                      "{}: the shadow's light is the Sun: add it to the universe's bodies (NAIF id 10) with its "
                      "radius",
                      config::Scalar< PointFunction >::write( out.function ).scalar ) ) };
    }
    const std::string occulter = body ? body->name : std::string{ center };
    const std::string at = body ? path + ".body" : path;
    if ( occulter == sun->name )
    {
        return std::unexpected{ error(
            at, std::format(
                    "{}: name the orbit's body (Moon.{} or Earth.{})",
                    casts_shadow( out.function ) ? "the Sun casts no shadow of its own"
                                                 : "the Sun's own beta angle is not defined",
                    config::Scalar< PointFunction >::write( out.function ).scalar,
                    config::Scalar< PointFunction >::write( out.function ).scalar ) ) };
    }
    const UniverseBody* o = detail::trajectory_impl::named( universe.bodies, occulter );
    if ( o == nullptr )
    {
        return std::unexpected{ error( at, std::format( "{}: the universe resolved checks it", occulter ) ) };
    }
    if ( !casts_shadow( out.function ) )
    {
        return &*sun;
    }
    const std::optional< double > sun_radius = shadow_radius( *sun );
    const std::optional< double > occulter_radius = shadow_radius( *o );
    if ( !sun_radius || !occulter_radius )
    {
        const UniverseBody& b = sun_radius ? *o : *sun;
        return std::unexpected{ error( sun_radius ? at : path, no_radius( "the shadow", b ) ) };
    }
    out.sun_radius = *sun_radius;
    out.occulter_radius = *occulter_radius;
    return &*sun;
}

// Spec 0037 (9): the radius of the body a station looks past, where the function is of the line past one.
[[nodiscard]] inline std::expected< void, Error > function_past_body(
    const UniverseBody& b, const std::string& path, FunctionSetup& out )
{
    if ( !traits( out.function ).past_body )
    {
        return {};
    }
    const std::optional< double > radius = shadow_radius( b );
    if ( !radius )
    {
        return std::unexpected{ error( path, no_radius( "the line past it", b ) ) };
    }
    out.occulter_radius = *radius;
    return {};
}

// Spec 0037: the chain about the centre of the body the function looks toward (the Sun, a station's body), in the
// dynamics' model.
[[nodiscard]] inline std::expected< void, Error > function_toward(
    const UniverseDescription& universe, std::string_view center, const UniverseBody& toward, const FunctionModel& m,
    const std::string& path, FunctionSetup& out )
{
    const UniverseBody* c = detail::trajectory_impl::named( universe.bodies, center );
    if ( c == nullptr )
    {
        return std::unexpected{ error( path, std::format( "{}: the universe resolved gives it", center ) ) };
    }
    auto chain = model_chain( *m.model, m.owner, toward, *c );
    if ( !chain )
    {
        return std::unexpected{ error( path, chain.error() ) };
    }
    out.toward = std::move( *chain );
    return {};
}

// Section 11.4: the Jacobi constant's axes where they turn with two bodies (else none: the checks refuse them).
[[nodiscard]] inline const UniverseAxes* jacobi_axes(
    const UniverseDescription& universe, PointFunction f, const std::optional< config::Ref< UniverseAxes > >& axes )
{
    if ( f != PointFunction::Jacobi || !axes )
    {
        return nullptr;
    }
    const UniverseAxes* a = detail::trajectory_impl::named( universe.axes, axes->name );
    return a != nullptr && a->secondary ? a : nullptr;
}

// The Jacobi constant's two gm, the axes' bodies'.
[[nodiscard]] inline std::expected< void, Error > jacobi_gm(
    const UniverseDescription& universe, const UniverseAxes& a, const std::string& path, FunctionSetup& out )
{
    const auto first = gm_of( universe, a.body.name, path + ".axes" );
    if ( !first )
    {
        return std::unexpected{ first.error() };
    }
    if ( !a.secondary )
    {
        return std::unexpected{ error( path + ".axes", std::format( "{}: the axes turn with one body", a.name ) ) };
    }
    const auto second = gm_of( universe, a.secondary->name, path + ".axes" );
    if ( !second )
    {
        return std::unexpected{ second.error() };
    }
    out.gm = *first;
    out.mu_secondary = *second;
    return {};
}

// The body whose chain about the centre a function needs (none: the centre's own), and its errors' place: the
// function's body, its station's, or the Jacobi constant's axes' first body (the state about it).
struct ChainBody
{
    const std::string* name{ nullptr };
    std::string_view at;
};

[[nodiscard]] inline ChainBody chain_body(
    std::string_view center, const std::optional< config::Ref< UniverseBody > >& body, const UniverseStation* s,
    const UniverseAxes* jacobi )
{
    if ( body && body->name != center )
    {
        return { .name = &body->name, .at = ".body" };
    }
    if ( s != nullptr && s->body.name != center )
    {
        return { .name = &s->body.name, .at = ".station" };
    }
    if ( jacobi != nullptr && jacobi->body.name != center )
    {
        return { .name = &jacobi->body.name, .at = ".axes" };
    }
    return {};
}

// What a function's setup takes from the dynamics' model: a station's axes and place, a body's chain about the centre,
// the chain of the body it looks toward (spec 0037), named axes' view.
[[nodiscard]] inline std::expected< void, Error > function_model_parts(
    const UniverseDescription& universe, std::string_view center, const UniverseStation* s, const ChainBody& other,
    const UniverseBody* toward, const std::optional< config::Ref< UniverseAxes > >& axes, const FunctionModel& m,
    const std::string& path, FunctionSetup& out )
{
    if ( s != nullptr )
    {
        if ( auto placed = function_station( universe, *s, m, path + ".station", out ); !placed )
        {
            return placed;
        }
    }
    if ( other.name != nullptr )
    {
        if ( auto chained = function_chain( universe, center, *other.name, m, path + std::string{ other.at }, out );
             !chained )
        {
            return chained;
        }
    }
    if ( toward != nullptr )
    {
        if ( auto chained = function_toward( universe, center, *toward, m, path, out ); !chained )
        {
            return chained;
        }
    }
    if ( axes && axes->name != icrf_axes )
    {
        const auto view = axes_view( universe, *axes, *m.model, *m.chains, path + ".axes" );
        if ( !view )
        {
            return std::unexpected{ view.error() };
        }
        out.axes = *view;
    }
    return {};
}

} // namespace detail::flight_impl

// A point function's setup (section 10.5) at a point of an arc flown in a dynamics about `center`: its body, its
// station, its axes and its chain about the centre; `model_of()` gives the dynamics' model where the setup needs it (a
// station's axes, named axes, a chain), an std::expected< FunctionModel, Error >. Errors at `path` (`.body`,
// `.station`, `.axes`).
template< class ModelOf >
[[nodiscard]] std::expected< FunctionSetup, Error > function_setup(
    const UniverseDescription& universe, std::string_view center, PointFunction f,
    const std::optional< config::Ref< UniverseBody > >& body,
    const std::optional< config::Ref< UniverseStation > >& station,
    const std::optional< config::Ref< UniverseAxes > >& axes, const std::string& path, const ModelOf& model_of )
{
    namespace fl = detail::flight_impl;
    FunctionSetup out{ .function = f };
    // Spec 0037 (8), (9): a station's body is the one it looks at, or past.
    const bool looks_at_body = traits( f ).station && body.has_value();
    out.of_body = looks_at_body;
    if ( body && !looks_at_body )
    {
        if ( auto set = fl::function_body( universe, body->name, path + ".body", out ); !set )
        {
            return std::unexpected{ set.error() };
        }
    }
    const UniverseStation* s =
        station ? detail::trajectory_impl::named( universe.stations, station->name ) : nullptr; // checked
    if ( station && s == nullptr )
    {
        return std::unexpected{ fl::error(
            path + ".station", std::format( "{}: the universe resolved checks it", station->name ) ) };
    }
    // Section 11.4: the Jacobi constant about its axes' two bodies: both gm, the state about the first.
    const UniverseAxes* jacobi = fl::jacobi_axes( universe, f, axes );
    if ( jacobi != nullptr )
    {
        if ( auto set = fl::jacobi_gm( universe, *jacobi, path, out ); !set )
        {
            return std::unexpected{ set.error() };
        }
    }
    // Spec 0037: the Sun of the shadow's and the beta angle (with the shadow's radii), or the body a station looks at;
    // its chain about the centre where it is another body.
    const auto lit = needs_sun( f ) ? fl::function_light( universe, center, body, path, out )
                                    : std::expected< const UniverseBody*, Error >{ nullptr };
    if ( !lit )
    {
        return std::unexpected{ lit.error() };
    }
    const UniverseBody* toward = *lit;
    std::optional< config::Ref< UniverseBody > > own = body; // the function's body: none where a station looks at it
    if ( looks_at_body && body )
    {
        toward = detail::trajectory_impl::named( universe.bodies, body->name ); // checked
        own.reset();
        if ( auto set = fl::function_past_body( *toward, path + ".body", out ); !set )
        {
            return std::unexpected{ set.error() };
        }
    }
    const bool toward_chain = toward != nullptr && toward->name != center;
    const fl::ChainBody other = fl::chain_body( center, own, s, jacobi );
    const bool named_axes = axes && axes->name != icrf_axes;
    if ( s == nullptr && other.name == nullptr && !named_axes && !toward_chain )
    {
        return out;
    }
    const auto m = model_of();
    if ( !m )
    {
        return std::unexpected{ m.error() };
    }
    if ( auto parts = fl::function_model_parts(
             universe, center, s, other, toward_chain ? toward : nullptr, axes, *m, path, out );
         !parts )
    {
        return std::unexpected{ parts.error() };
    }
    return out;
}

namespace detail::flight_impl
{

// Section 10.6: an arc's event of a function, set up in the arc's dynamics (its model and chains) about its centre.
[[nodiscard]] inline std::expected< std::shared_ptr< const FunctionEvent >, Error > function_event(
    const UniverseDescription& universe, const ArcEvent& until, const ArcSetup& s )
{
    const UniverseDynamics* d = detail::trajectory_impl::named( universe.dynamics, s.model->name ); // checked
    const std::string center = d != nullptr ? d->center.name : std::string{};
    const auto model_of = [&]() -> std::expected< FunctionModel, Error >
    { return FunctionModel{ .model = &s.model->model, .owner = {}, .chains = &s.model->chains }; };
    auto set = function_setup(
        universe, center, until.function, until.body, until.station, until.axes, s.path + ".end", model_of );
    if ( !set )
    {
        return std::unexpected{ set.error() };
    }
    return std::make_shared< const FunctionEvent >(
        FunctionEvent{ .setup = std::move( *set ), .value = until.value, .wraps = traits( until.function ).wraps } );
}

// A state in ICRF's axes as a flight's end (its epoch, its orbit's Cartesian form turned from its axes and taken about
// its dynamics' centre, its mass), and its rows with partials.
// NOLINTBEGIN(readability-redundant-member-init)
struct BoundaryState
{
    FlightEnd end{};
    EndPartials rows{};
};
// NOLINTEND(readability-redundant-member-init)

// Section 9.4: a state's centre about its dynamics' centre at its epoch, the state's in the model's ephemerides (the
// chain resolved for this state), and the rate of that [km/s, km/s^2] by a dual offset; none where the centres are one.
struct CentreMotion
{
    double gm{ 0.0 }; // the state's centre's
    Vec6d state{ Vec6d::Zero() };
    Vec6d rate{ Vec6d::Zero() };
};

[[nodiscard]] inline std::expected< CentreMotion, Error > centre_motion(
    const UniverseDescription& universe, const StateDescription& s, const FlownModel& m, const std::string& path )
{
    using detail::trajectory_impl::named;
    const auto& center = orbit_center( s.orbit );
    const UniverseDynamics* d = named( universe.dynamics, m.name ); // checked
    if ( d == nullptr || center.name == d->center.name )
    {
        return CentreMotion{ .gm = m.gm };
    }
    const UniverseBody* c = named( universe.bodies, center.name );
    const UniverseBody* o = named( universe.bodies, d->center.name );
    if ( c == nullptr || o == nullptr || !c->naif_id || !o->naif_id )
    {
        return std::unexpected{ error(
            path,
            std::format( "{}'s NAIF id and {}'s: the universe resolved gives them", center.name, d->center.name ) ) };
    }
    // Section 10.4: the centre's gm for elements and an asymptote alone (a barycentre's where a kernel gives it).
    if ( !c->gm && !std::holds_alternative< CartesianOrbit >( s.orbit ) )
    {
        return std::unexpected{ error(
            path, std::format(
                      "{} about {} needs its gm: give gm on the body or add a kernel that has BODY{}_GM",
                      std::holds_alternative< AsymptoteOrbit >( s.orbit ) ? "An asymptote" : "A Keplerian orbit",
                      center.name, *c->naif_id ) ) };
    }
    const auto chain = model_chain( m.model, {}, *c, *o );
    if ( !chain )
    {
        return std::unexpected{ error( path, chain.error() ) };
    }
    using D = math::Dual< double, math::Static< 1 > >;
    const auto x = chain->state( s.epoch.value, D::variable( 0.0, 0 ) );
    if ( !x )
    {
        return std::unexpected{ error( path, x.error() ) };
    }
    CentreMotion out{ .gm = c->gm.value_or( 0.0 ) };
    for ( int i = 0; i < 6; ++i )
    {
        out.state[i] = ( *x )[i].v;
        out.rate[i] = ( *x )[i].d[0];
    }
    return out;
}

// A state's axes at its epoch t (section 10.1): the rows, their rate and, for a relative velocity in axes of date, the
// rate's rate, by a dual offset of the epoch nested in another.
[[nodiscard]] inline std::expected< StateAxes, Error > state_axes(
    const OrbitAxesView& view, const Tdb& t, bool relative, const std::string& path )
{
    using D = math::Dual< double, math::Static< 1 > >;
    using DD = math::Dual< D, math::Static< 1 > >;
    const auto failed = [&]( time_frames::TimeError e )
    { return std::unexpected{ error( path, std::format( "the axes at {}: {}", t, describe( e ) ) ) }; };
    const auto rows = axes_rows( view, t, 0.0 );
    if ( !rows )
    {
        return failed( rows.error() );
    }
    const auto rated = axes_rows( view, t, D::variable( 0.0, 0 ) );
    if ( !rated )
    {
        return failed( rated.error() );
    }
    StateAxes a{ .rows = *rows, .rate = Mat3d::Zero() };
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            a.rate( i, j ) = ( *rated )( i, j ).d[0];
        }
    }
    if ( !relative || view.fixed )
    {
        return a;
    }
    const auto second = axes_rows( view, t, DD::variable( D::variable( 0.0, 0 ), 0 ) );
    if ( !second )
    {
        return failed( second.error() );
    }
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            a.acceleration( i, j ) = ( *second )( i, j ).d[0].d[0];
        }
    }
    return a;
}

[[nodiscard]] inline std::expected< BoundaryState, Error > boundary_state(
    const UniverseDescription& universe, const TrajectoryDescription& t, std::size_t b, const FlownModel& m,
    const TrajectoryColumns& columns, bool partials )
{
    const StateDescription s = state_at( t, b );
    const std::string path = state_path( t, b ) + ".orbit.frame";
    const auto view = axes_view( universe, orbit_frame( s.orbit ), m.model, m.chains, path );
    if ( !view )
    {
        return std::unexpected{ view.error() };
    }
    const auto centre = centre_motion( universe, s, m, state_path( t, b ) + ".orbit.center" );
    if ( !centre )
    {
        return std::unexpected{ centre.error() };
    }
    const Vec6d local = orbit_state( s.orbit, centre->gm );
    BoundaryState out{ .end = FlightEnd{ .epoch = s.epoch.value, .x = local, .mass = s.mass.value } };
    std::optional< StateAxes > axes;
    if ( !view->icrf() )
    {
        const bool relative = relative_velocity( s.orbit );
        const auto a = state_axes( *view, s.epoch.value, relative, path );
        if ( !a )
        {
            return std::unexpected{ a.error() };
        }
        out.end.x.head< 3 >() = a->rows.transpose() * Vec3d{ local.head< 3 >() };
        out.end.x.tail< 3 >() = a->rows.transpose() * Vec3d{ local.tail< 3 >() };
        if ( relative )
        {
            out.end.x.tail< 3 >() += a->rate.transpose() * Vec3d{ local.head< 3 >() }; // section 10.1 (1)
        }
        axes = *a;
    }
    out.end.x += centre->state;
    if ( partials )
    {
        out.rows = state_partials( s, centre->gm, columns.states[b].value_or( StateColumns{} ), axes, centre->rate );
    }
    return out;
}

// The model of the state at boundary b: its dynamics' (flight_dynamics: the arc in flight at b or after it, else the
// last one before).
[[nodiscard]] inline const FlownModel& state_model(
    const TrajectoryDescription& t, std::size_t b, const std::vector< FlownModel >& models )
{
    const Timeline timeline = timeline_of( t );
    const auto* by =
        detail::trajectory_impl::flight_dynamics( timeline, std::min( b, timeline.size() - 1 ) ); // checked
    return *std::ranges::find( models, by->name, &FlownModel::name );
}

// Every state of the plan in ICRF's axes (section 7.1), each from its arc's model (an impulse's: flight_dynamics');
// indexed by boundary.
[[nodiscard]] inline std::expected< std::vector< std::optional< BoundaryState > >, std::vector< Error > >
boundary_states(
    const UniverseDescription& universe, const TrajectoryDescription& t, const ArcPlan& plan,
    const std::vector< FlownModel >& models, const TrajectoryColumns& columns, bool partials )
{
    std::vector< std::optional< BoundaryState > > out( plan.arcs.size() + 1 );
    std::vector< Error > errors;
    for ( const std::size_t b : plan.states )
    {
        auto state = boundary_state( universe, t, b, state_model( t, b, models ), columns, partials );
        if ( !state )
        {
            errors.push_back( std::move( state.error() ) );
            continue;
        }
        out[b] = std::move( *state );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

using BoundaryStates = std::vector< std::optional< BoundaryState > >;

// Spec 0036 section 5: a dynamics' centre in the universe.
[[nodiscard]] inline const UniverseBody* centre_of( const UniverseDescription& universe, const FlownModel& m )
{
    using detail::trajectory_impl::named;
    const UniverseDynamics* d = named( universe.dynamics, m.name ); // checked
    return d != nullptr ? named( universe.bodies, d->center.name ) : nullptr;
}

// Spec 0036 (4): the chain of the centre left about the centre entered, in the entered dynamics' model (its
// ephemerides, or a three-body dynamics' circles); none where the centres are one.
[[nodiscard]] inline std::expected< std::optional< BodyChain >, Error > centre_chain(
    const UniverseDescription& universe, const FlownModel& left, const FlownModel& entered, const std::string& path )
{
    const UniverseBody* from = centre_of( universe, left );
    const UniverseBody* to = centre_of( universe, entered );
    if ( from == nullptr || to == nullptr || from->name == to->name )
    {
        return std::nullopt;
    }
    auto chain = model_chain( entered.model, {}, *from, *to );
    if ( !chain )
    {
        return std::unexpected{ error(
            path, std::format( "its dynamics' centre {} entered from {}: {}", to->name, from->name, chain.error() ) ) };
    }
    return std::optional< BodyChain >{ std::move( *chain ) };
}

// The changes of centre (spec 0036 section 5): each chain's, an entry per arc in its order (into the arc's centre
// from the centre before it in the chain, the chain's state's for the first), and each meeting's (from the forward
// side's centre into the backward side's, an arc's or a state's).
// NOLINTBEGIN(readability-redundant-member-init)
struct CentreChanges
{
    std::vector< std::vector< std::optional< BodyChain > > > chains{};
    std::vector< std::optional< BodyChain > > meetings{};
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline std::expected< CentreChanges, std::vector< Error > > centre_changes(
    const UniverseDescription& universe, const TrajectoryDescription& t, const ArcPlan& plan,
    const std::vector< FlownModel >& models, const std::vector< ArcSetup >& setups )
{
    CentreChanges out;
    std::vector< Error > errors;
    const auto add = [&]( const FlownModel& left, const FlownModel& entered, const std::string& path,
                          std::optional< BodyChain >& into )
    {
        auto c = centre_chain( universe, left, entered, path );
        if ( c )
        {
            into = std::move( *c );
        }
        else
        {
            errors.push_back( std::move( c.error() ) );
        }
    };
    out.chains.reserve( plan.chains.size() );
    for ( const ArcChain& chain : plan.chains )
    {
        std::vector< std::optional< BodyChain > > changes( chain.arcs.size() );
        const FlownModel* left = &state_model( t, chain.state, models );
        for ( std::size_t i = 0; i < chain.arcs.size(); ++i )
        {
            const ArcSetup& s = setups[chain.arcs[i]];
            add( *left, *s.model, s.path, changes[i] );
            left = s.model;
        }
        out.chains.push_back( std::move( changes ) );
    }
    out.meetings.resize( plan.meetings.size() );
    for ( std::size_t i = 0; i < plan.meetings.size(); ++i )
    {
        const Meeting& m = plan.meetings[i];
        const std::size_t later = std::min( m.boundary, plan.arcs.size() - 1 );
        const FlownModel& entered =
            m.backward_arc ? *setups[m.backward_arc.value_or( 0 )].model : state_model( t, m.boundary, models );
        add( *setups[m.forward_arc].model, entered, setups[later].path, out.meetings[i] );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

// Spec 0036 (4) at an epoch t: x_c( t ), the centre left about the centre entered, which an end's state gains, and the
// map of its rows, the identity with ẋ_c( t ) on the epoch's column (the body's velocity and acceleration).
// NOLINTBEGIN(readability-redundant-member-init)
struct CentreShift
{
    Vec6d state{ Vec6d::Zero() };
    Eigen::Matrix< double, 8, 8 > map{ Eigen::Matrix< double, 8, 8 >::Identity() };
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline std::expected< CentreShift, Error > centre_shift(
    const BodyChain& chain, const Tdb& t, const std::string& path )
{
    using D = math::Dual< double, math::Static< 1 > >;
    const auto c = chain.state( t, D::variable( 0.0, 0 ) );
    if ( !c )
    {
        return std::unexpected{ error( path, std::format( "the change of centre at {}: {}", t, c.error() ) ) };
    }
    CentreShift out;
    for ( int i = 0; i < 6; ++i )
    {
        out.state[i] = ( *c )[i].v;
        out.map( i, 7 ) = ( *c )[i].d[0];
    }
    return out;
}

// Rows mapped by a shift's map.
[[nodiscard]] inline EndPartials shifted( const CentreShift& s, const EndPartials& rows )
{
    PartialsSum sum;
    sum.add( s.map, rows );
    return sum.done();
}

// An impulse's setup (section 7.3): its delta_v along its law, its thruster's specific impulse or its drop; flown
// either way (section 12.5).
inline void impulse_setup( const TimelineEntry& a, const UniverseSpacecraft* craft, ArcSetup& s )
{
    s.impulse = true;
    s.law = a.law;
    s.delta_v = a.delta_v.value_or( config::Adjustable<>{} ).value;
    s.drop = a.mass_drop.value_or( config::Adjustable<>{} ).value;
    if ( const auto& thruster = a.thruster; thruster && craft != nullptr )
    {
        if ( const UniverseThruster* t = detail::trajectory_impl::named( craft->thrusters, thruster->name ) )
        {
            s.rocket = true;
            s.specific_impulse = t->specific_impulse.value;
        }
    }
}

// A costates law's axes' rows in ICRF at their epoch (section 7.9).
[[nodiscard]] inline std::optional< Error > costate_rows(
    const UniverseDescription& universe, const CostatesLaw& law, ArcSetup& s )
{
    const std::string path = s.path + ".thrust.law.axes";
    const auto v = axes_view( universe, law.axes, s.model->model, s.model->chains, path );
    if ( !v )
    {
        return v.error();
    }
    const auto rows = axes_rows( *v, v->epoch, 0.0 );
    if ( !rows )
    {
        return error( path, std::format( "the axes at their epoch: {}", describe( rows.error() ) ) );
    }
    s.law_rows = *rows;
    return std::nullopt;
}

// A thrust arc's law and thruster: its thrust, specific impulse and flow F / ( g0 Isp ), a costates law's axes' rows.
[[nodiscard]] inline std::optional< Error > thruster_setup(
    const UniverseDescription& universe, const UniverseThruster& thruster, const ArcThrust& thrust, ArcSetup& s )
{
    s.law = thrust.law;
    s.thrust = thruster.thrust.value;
    s.specific_impulse = thruster.specific_impulse.value;
    s.flow = thruster.thrust.value / ( standard_gravity_km_s2 * thruster.specific_impulse.value );
    const auto* costates = std::get_if< CostatesLaw >( &thrust.law );
    if ( costates == nullptr )
    {
        return std::nullopt;
    }
    s.width = arc_column::count + 5 * static_cast< Eigen::Index >( costates->nodes.size() );
    return costate_rows( universe, *costates, s );
}

// An arc's thrust: its thruster's thrust and flow, and a fraction's switch about the nodes of its axes (spec 0030 (4)).
inline void thrust_part(
    const UniverseDescription& universe, const UniverseSpacecraft& craft, const ArcThrust& thrust, ArcSetup& s,
    std::vector< Error >& errors )
{
    const UniverseThruster* thruster = detail::trajectory_impl::named( craft.thrusters, thrust.thruster.name );
    if ( auto refused = thruster != nullptr ? thruster_setup( universe, *thruster, thrust, s ) : std::nullopt )
    {
        errors.push_back( std::move( *refused ) );
    }
    if ( thrust.fraction && thrust.fraction->value < 1.0 )
    {
        s.fraction = thrust.fraction->value;
        const double half = std::numbers::pi * s.fraction / 2.0; // spec 0030 (4)
        s.threshold = std::cos( half ) * std::cos( half );
        auto v = axes_view(
            universe, thrust.axes.value_or( config::Ref< UniverseAxes >{} ), s.model->model, s.model->chains,
            s.path + ".thrust.axes" );
        if ( v )
        {
            s.fraction_axes = *v;
        }
        else
        {
            errors.push_back( std::move( v.error() ) );
        }
    }
    // Spec 0041 2.6: the engine off in the shadow, which the dynamics must have.
    if ( thrust.eclipses.value_or( ArcEclipses::Thrust ) == ArcEclipses::Coast )
    {
        s.eclipses = true;
        s.light = thrust.light_threshold.value_or( 0.5 );
        if ( !s.model->model.dynamics().has_contacts() )
        {
            errors.push_back( error(
                s.path + ".thrust.eclipses",
                std::format(
                    "the engine off in the shadow needs the dynamics' shadow: '{}' has no radiation pressure term with "
                    "occulters",
                    s.model->name ) ) );
        }
    }
}

// Spec 0042 section 4.3 (part 3): a dynamics' parameter asked as a column, its index in the dynamics' model and its
// column of the trajectory's.
struct AskedParameter
{
    const FlownModel* model{ nullptr };
    std::size_t index{ 0 };
    std::size_t column{ 0 };
};

// The columns of a flight's partials: every one's name in order (TrajectoryFlight::columns), and the parameters asked.
// NOLINTBEGIN(readability-redundant-member-init)
struct AskedColumns
{
    std::vector< std::string > names{};
    std::vector< AskedParameter > parameters{};
};
// NOLINTEND(readability-redundant-member-init)

// The control points' states asked as wholes (FlightColumns::states): six columns each after `out`'s, on the state's
// own rows (StateColumns::whole).
inline void asked_states(
    const TrajectoryDescription& t, const FlightColumns& asked, TrajectoryColumns& columns, AskedColumns& out,
    std::vector< Error >& errors )
{
    const Timeline timeline = timeline_of( t );
    std::vector< std::string > points;
    for ( std::size_t b = 0; b < timeline.boundaries.size(); ++b )
    {
        if ( const TimelineEntry* c = timeline.control( b ); c != nullptr && columns.states[b] )
        {
            points.push_back( c->name );
        }
    }
    for ( std::size_t i = 0; i < asked.states.size(); ++i )
    {
        const std::string& name = asked.states[i];
        const std::string path = std::format( "columns.states[{}]", i );
        StateColumns* state = nullptr;
        for ( std::size_t b = 0; b < timeline.boundaries.size() && state == nullptr; ++b )
        {
            auto& held = columns.states[b];
            if ( const TimelineEntry* c = timeline.control( b ); c != nullptr && c->name == name && held )
            {
                state = &*held;
            }
        }
        if ( state == nullptr )
        {
            errors.push_back( error(
                path, std::format( "no control point named '{}'{}", name, config::did_you_mean( name, points ) ) ) );
            continue;
        }
        if ( state->whole )
        {
            errors.push_back( error( path, std::format( "{}'s state is asked twice", name ) ) );
            continue;
        }
        state->whole = out.names.size();
        for ( const std::string_view part : { "x", "y", "z", "vx", "vy", "vz" } )
        {
            out.names.push_back( std::format( "{}.{}", name, part ) );
        }
    }
}

// The dynamics' parameters asked (FlightColumns::parameters): a column each after `out`'s. The parameter `mass` is
// the flight's own (flown_model), a control point's.
inline void asked_parameters(
    const std::vector< FlownModel >& models, const FlightColumns& asked, AskedColumns& out,
    std::vector< Error >& errors )
{
    for ( std::size_t i = 0; i < asked.parameters.size(); ++i )
    {
        const ParameterColumn& p = asked.parameters[i];
        const std::string path = std::format( "columns.parameters[{}]", i );
        const auto model = std::ranges::find( models, p.dynamics, &FlownModel::name );
        if ( model == models.end() )
        {
            std::vector< std::string > flown;
            flown.reserve( models.size() );
            for ( const FlownModel& m : models )
            {
                flown.push_back( m.name );
            }
            errors.push_back( error(
                path, std::format(
                          "no arc flies in a dynamics named '{}'{}", p.dynamics,
                          config::did_you_mean( p.dynamics, flown ) ) ) );
            continue;
        }
        const auto index = model->model.parameter_index( p.name );
        if ( !index || ( model->mass && *index == *model->mass ) )
        {
            std::vector< std::string > names;
            for ( const ParameterDescription& d : model->model.description().parameters )
            {
                if ( d.name != "mass" || !model->mass )
                {
                    names.push_back( d.name );
                }
            }
            errors.push_back( error(
                path, index ? std::string{ "the parameter 'mass' is the flight's own: a control point's mass" }
                            : std::format(
                                  "the dynamics '{}' has no parameter named '{}'{}", p.dynamics, p.name,
                                  config::did_you_mean( p.name, names ) ) ) );
            continue;
        }
        const auto same = [&]( const AskedParameter& a ) { return a.model == &*model && a.index == *index; };
        if ( std::ranges::any_of( out.parameters, same ) )
        {
            errors.push_back( error( path, std::format( "{}.{} is asked twice", p.dynamics, p.name ) ) );
            continue;
        }
        out.parameters.push_back( AskedParameter{ .model = &*model, .index = *index, .column = out.names.size() } );
        out.names.push_back( std::format( "{}.{}", p.dynamics, p.name ) );
    }
}

// Spec 0042 section 4.3 (part 3): the partials' columns named, the variables' first, then those asked beyond them
// (`asked`: each control point's state as a whole, set on `columns`; each dynamics' parameter).
[[nodiscard]] inline std::expected< AskedColumns, std::vector< Error > > asked_columns(
    const TrajectoryDescription& t, const std::vector< FlownModel >& models, const FlightColumns& asked,
    TrajectoryColumns& columns )
{
    AskedColumns out;
    std::vector< Error > errors;
    for ( const TrajectoryVariable& v : columns.variables )
    {
        out.names.push_back( v.path );
    }
    asked_states( t, asked, columns, out, errors );
    asked_parameters( models, asked, out, errors );
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

// An arc's dynamics' parameters asked as columns (FlightColumns::parameters), after the arc's own.
inline void parameter_part( std::span< const AskedParameter > parameters, ArcSetup& s )
{
    s.parameters_at = s.width;
    for ( const AskedParameter& asked : parameters )
    {
        if ( asked.model == s.model )
        {
            s.parameters.push_back( asked.index );
            s.parameter_columns.push_back( asked.column );
            ++s.width;
        }
    }
}

// Each arc's setup: its model (an impulse's: flight_dynamics', for its states), direction, end and thrust (the
// thruster's thrust and flow, F / ( g0 Isp )), an impulse's, its columns; `parameters` its dynamics' asked as columns.
[[nodiscard]] inline std::expected< std::vector< ArcSetup >, std::vector< Error > > arc_setups(
    const UniverseDescription& universe, const TrajectoryDescription& t, const ArcPlan& plan,
    const std::vector< FlownModel >& models, const TrajectoryColumns& columns,
    std::span< const AskedParameter > parameters )
{
    using detail::trajectory_impl::named;
    const UniverseSpacecraft* craft = named( universe.spacecraft, t.spacecraft.name );
    std::vector< ArcSetup > out;
    std::vector< Error > errors;
    const auto view = [&]( const config::Ref< UniverseAxes >& ref, const ArcSetup& s, std::string_view key )
    {
        auto v = axes_view( universe, ref, s.model->model, s.model->chains, s.path + std::string{ key } );
        if ( !v )
        {
            errors.push_back( std::move( v.error() ) );
            return OrbitAxesView{};
        }
        return *v;
    };
    const Timeline timeline = timeline_of( t );
    for ( std::size_t k = 0; k < timeline.size(); ++k )
    {
        const TimelineEntry& a = timeline[k];
        const auto* by = detail::trajectory_impl::flight_dynamics( timeline, k ); // checked: an arc in flight
        const EndCondition end = a.end.value_or( EndCondition{} );
        ArcSetup s{ .model = &*std::ranges::find( models, by->name, &FlownModel::name ),
                    .backward = plan.arcs[k].direction == ArcDirection::Backward,
                    .until = end.event,
                    .columns = columns.arcs[k],
                    .path = detail::trajectory_impl::entry_path( a ) };
        if ( a.impulse() )
        {
            impulse_setup( a, craft, s );
            out.push_back( std::move( s ) );
            continue;
        }
        if ( const auto& duration = end.duration )
        {
            s.duration = duration->value;
        }
        else if ( const auto& epoch = end.epoch )
        {
            s.end_epoch = epoch->value;
        }
        if ( const auto& thrust = a.thrust; thrust && craft != nullptr )
        {
            thrust_part( universe, *craft, *thrust, s, errors );
        }
        if ( const auto& until = end.event; until && until->reached() )
        {
            auto event = function_event( universe, *until, s );
            if ( event )
            {
                s.function_event = std::move( *event );
            }
            else
            {
                errors.push_back( std::move( event.error() ) );
            }
        }
        else if ( until && until->axes )
        {
            s.event_axes = view( *until->axes, s, ".end" );
        }
        parameter_part( parameters, s );
        out.push_back( std::move( s ) );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

// An arc's failure said at the arc (spec 0042 section 4.9 (6)): its dynamics, their span and where the arc starts where
// it leaves that span; another failure (the integrator's, a file's coverage) as it is, at the arc's address. An arc
// that starts and ends inside the span left it by a step that is no number: a state or a force that is none.
[[nodiscard]] inline Error arc_failure(
    const ArcSetup& s, const FlightSettings& settings, const FlightEnd& from, Error e )
{
    const auto span = s.model != nullptr ? s.model->model.span() : std::nullopt;
    if ( span && e.message.contains( describe( ModelError{ .kind = ModelErrorKind::OutOfSpan } ) ) )
    {
        const auto covers = [&span]( const Tdb& t ) { return span->start <= t && t <= span->end; };
        const auto limits = arc_limits( s, settings, from.epoch );
        if ( covers( from.epoch ) && limits && limits->end && covers( *limits->end ) )
        {
            return error(
                s.path, std::format(
                            "the arc from {} cannot be flown: its state, or a force on it, is not a finite number",
                            from.epoch ) );
        }
        return error(
            s.path, std::format(
                        "the arc starts at {}{} the span of its dynamics '{}', {} to {}", from.epoch,
                        covers( from.epoch ) ? " and leaves" : ", outside", s.model->name, span->start, span->end ) );
    }
    if ( e.path.empty() )
    {
        e.path = s.path;
    }
    return e;
}

// The arcs of one chain flown in turn, each from the end of the one before, the first from the chain's state, taken
// into each arc's centre where it changes (`changes`, an entry per arc: spec 0036 (4)); with `records`, each arc's
// pieces' pass 1 kept there.
inline void fly_chain(
    const BoundaryStates& states, const ArcChain& chain, const std::vector< std::optional< BodyChain > >& changes,
    const std::vector< ArcSetup >& setups, const FlightSettings& settings,
    std::vector< std::optional< FlownArc > >& flights, std::vector< std::vector< PieceRecord > >& records,
    std::optional< Error >& failed )
{
    FlightEnd from = states[chain.state].value_or( BoundaryState{} ).end;
    for ( std::size_t i = 0; i < chain.arcs.size(); ++i )
    {
        const std::size_t k = chain.arcs[i];
        if ( const auto& change = changes[i] )
        {
            const auto shift = centre_shift( *change, from.epoch, setups[k].path );
            if ( !shift )
            {
                failed = shift.error();
                return;
            }
            from.x += shift->state;
        }
        auto arc = fly_arc( setups[k], from, settings, settings.partials ? &records[k] : nullptr );
        if ( !arc )
        {
            failed = arc_failure( setups[k], settings, from, std::move( arc.error() ) );
            return;
        }
        from = chain.direction == ArcDirection::Forward ? arc->end : arc->start;
        flights[k] = std::move( *arc );
    }
}

// body( i ) for i in [ 0, count ) on `threads` threads (0: the hardware's), each index once.
template< class Body >
void for_each_task( std::size_t count, std::size_t threads, const Body& body )
{
    const std::size_t hardware = std::max( std::thread::hardware_concurrency(), 1U );
    const std::size_t n = std::min( threads == 0 ? hardware : threads, count );
    if ( n <= 1 )
    {
        for ( std::size_t i = 0; i < count; ++i )
        {
            body( i );
        }
        return;
    }
    std::atomic< std::size_t > next{ 0 };
    std::vector< std::jthread > workers;
    workers.reserve( n );
    for ( std::size_t w = 0; w < n; ++w )
    {
        workers.emplace_back(
            [&]
            {
                for ( std::size_t i = next++; i < count; i = next++ )
                {
                    body( i );
                }
            } );
    }
}

// An impulse's delta_v, specific impulse and drop in pass 2's duals.
struct ImpulseDuals
{
    Dual dv;
    Dual isp;
    Dual drop;
};

// Section 12.5: the state and the mass before an impulse flown backward in pass 2's duals, from the state after (`x`,
// `mass`; its values `after`) and the velocity before it `v` (the flight's): one Newton step of (6) from v held fixed,
// v − J⁻¹ G, whose partials are the implicit function theorem's −J⁻¹ ∂G.
template< class D, class DD >
[[nodiscard]] std::pair< Vec< Dual, 6 >, Dual > impulse_before(
    const ArcSetup& s, const Vec6d& after, const std::pair< Vec< Dual, 6 >, Dual >& state, const ImpulseDuals& p,
    const Vec3d& v, const D& direction, const DD& dual )
{
    std::pair< Vec< Dual, 6 >, Dual > out{ state.first, mass_before( s, state.second, p.dv, p.isp, p.drop ) };
    if constexpr ( std::invocable< const D&, const Vec6d& > ) // a costates law is refused (check_trajectory)
    {
        if ( s.law )
        {
            const Mat3d inverse = impulse_residual( after, v, s.delta_v, direction ).second.inverse();
            Vec< Dual, 6 > z = state.first;
            for ( int k = 0; k < 3; ++k )
            {
                z[3 + k] = Dual{ v[k] };
            }
            const Vec3< Dual > d = dual( z );
            std::array< Dual, 3 > g;
            for ( int i = 0; i < 3; ++i )
            {
                g[static_cast< std::size_t >( i )] = z[3 + i] + p.dv * d[i] - state.first[3 + i];
            }
            for ( int i = 0; i < 3; ++i )
            {
                out.first[3 + i] =
                    z[3 + i] - ( inverse( i, 0 ) * g[0] + inverse( i, 1 ) * g[1] + inverse( i, 2 ) * g[2] );
            }
        }
    }
    return out;
}

// An impulse's far end's rows ( x, mass, epoch ) by its arc's columns (section 7.3): flown forward the state and the
// mass after it by those before, delta_v, the law's parameters, the drop and the specific impulse, in pass 2's duals;
// flown backward (section 12.5) the state and the mass before it by those after and the rest; the epoch its origin's.
[[nodiscard]] inline ArcEndRows impulse_rows( const ArcSetup& s, const FlownArc& arc )
{
    const FlightEnd& from = s.backward ? arc.end : arc.start;
    const auto at = []( Eigen::Index c ) { return static_cast< std::size_t >( c ); };
    Vec< Dual, 6 > x;
    for ( std::size_t i = 0; i < 6; ++i )
    {
        x[static_cast< Eigen::Index >( i )] = Dual::variable( from.x[static_cast< Eigen::Index >( i )], i );
    }
    const Dual mass = Dual::variable( from.mass, at( arc_column::mass ) );
    const ImpulseDuals p{ .dv = Dual::variable( s.delta_v, at( impulse_column::delta_v ) ),
                          .isp = Dual::variable( s.specific_impulse, at( impulse_column::specific_impulse ) ),
                          .drop = Dual::variable( s.drop, at( impulse_column::drop ) ) };
    const auto [y, m] = with_directions(
        s, from.epoch,
        [&]< class D, class DD >( const D& direction, const DD& dual )
        {
            if ( s.backward )
            {
                const Vec3d v = arc.start.x.tail< 3 >();
                return impulse_before( s, from.x, { x, mass }, p, v, direction, dual );
            }
            std::pair< Vec< Dual, 6 >, Dual > after{ x, mass };
            impulse_after( after.first, after.second, s, dual, p.dv, p.isp, p.drop );
            return after;
        },
        at( arc_column::law ) );
    ArcEndRows rows = ArcEndRows::Zero( 8, arc_column::count );
    for ( Eigen::Index j = 0; j < arc_column::count; ++j )
    {
        for ( Eigen::Index i = 0; i < 6; ++i )
        {
            rows( i, j ) = y[i].d[static_cast< std::size_t >( j )];
        }
        rows( arc_column::mass, j ) = m.d[static_cast< std::size_t >( j )];
    }
    rows( arc_column::epoch, arc_column::epoch ) = 1.0;
    return rows;
}

// Pass 2 of an arc on this thread from its pieces' pass 1 (section 6.5): its far end's rows by its own columns. An
// impulse's at once.
[[nodiscard]] inline std::expected< ArcEndRows, Error > arc_rows(
    const ArcSetup& s, const FlownArc& arc, const FlightSettings& settings, std::vector< PieceRecord >& records )
{
    if ( s.impulse )
    {
        return impulse_rows( s, arc );
    }
    ArcEndRows rows;
    const auto done = with_model(
        *s.model,
        [&]( Base& base, std::vector< double >& p )
        {
            const FlightEnd& origin = s.backward ? arc.end : arc.start;
            return with_directions(
                s, origin.epoch,
                [&]< class D, class DD >( const D& direction, const DD& dual ) -> std::expected< void, Error >
                {
                    auto r = arc_pass2( base, p, direction, dual, s, settings, origin, records );
                    if ( !r )
                    {
                        return std::unexpected{ r.error() };
                    }
                    rows = *r;
                    return {};
                } );
        } );
    if ( !done )
    {
        return std::unexpected{ done.error() };
    }
    return rows;
}

// Each chain's partials (section 6.5): from its state's rows, each arc's far end by its rows and its near end's, the
// near end's taken into the arc's centre where it changes (spec 0036 (4)).
[[nodiscard]] inline std::optional< Error > chain_partials(
    const BoundaryStates& states, const ArcChain& chain, const std::vector< std::optional< BodyChain > >& changes,
    const std::vector< ArcSetup >& setups, const std::vector< ArcEndRows >& rows, std::vector< FlownArc >& arcs )
{
    EndPartials from = states[chain.state].value_or( BoundaryState{} ).rows;
    for ( std::size_t i = 0; i < chain.arcs.size(); ++i )
    {
        const std::size_t k = chain.arcs[i];
        if ( const auto& change = changes[i] )
        {
            const FlightEnd& near = setups[k].backward ? arcs[k].end : arcs[k].start;
            const auto shift = centre_shift( *change, near.epoch, setups[k].path );
            if ( !shift )
            {
                return shift.error();
            }
            from = shifted( *shift, from );
        }
        EndPartials far = arc_partials( setups[k], rows[k], from );
        FlownArc& a = arcs[k];
        ( setups[k].backward ? a.end_partials : a.start_partials ) = std::move( from );
        ( setups[k].backward ? a.start_partials : a.end_partials ) = std::move( far );
        from = setups[k].backward ? a.start_partials : a.end_partials;
    }
    return std::nullopt;
}

// The partials of every arc's ends (section 6.5): each arc's pass 2 a task of its own, then the chains' partials in
// turn; the errors, if any.
// With a batch (increment 3.7 (b)): each dynamics' nodes over the whole trajectory in one call at the reference mass,
// kept in each piece's record for its pass 2.
[[nodiscard]] inline std::optional< Error > batch_jacobians(
    const std::vector< FlownModel >& models, const std::vector< ArcSetup >& setups, const FlightSettings& settings,
    std::vector< std::vector< PieceRecord > >& records )
{
    const auto tableau = lobatto_tableau( settings.nodes );
    if ( !tableau )
    {
        return tableau.error();
    }
    for ( const FlownModel& fm : models )
    {
        std::vector< StateJacobianBatch::Node > nodes;
        std::vector< PieceRecord* > pieces;
        for ( std::size_t k = 0; k < setups.size(); ++k )
        {
            for ( PieceRecord& r : records[k] )
            {
                if ( setups[k].model == &fm )
                {
                    r.nodes = event_nodes( *tableau, r.pass1 );
                    nodes.insert( nodes.end(), r.nodes.nodes.begin(), r.nodes.nodes.end() );
                    pieces.push_back( &r );
                }
            }
        }
        if ( nodes.empty() )
        {
            continue;
        }
        auto batch = settings.batch( fm.model, fm.model.parameters() );
        if ( !batch )
        {
            return batch.error();
        }
        std::vector< StateJacobian > out( nodes.size() );
        if ( auto ok = ( *batch )->evaluate( nodes, out ); !ok )
        {
            return ok.error();
        }
        auto next = out.begin();
        for ( PieceRecord* r : pieces )
        {
            const auto n = static_cast< std::ptrdiff_t >( r->nodes.nodes.size() );
            r->base.assign( next, next + n );
            next += n;
        }
    }
    return std::nullopt;
}

[[nodiscard]] inline std::vector< Error > flight_partials(
    const ArcPlan& plan, const BoundaryStates& states, const CentreChanges& changes,
    const std::vector< FlownModel >& models, const std::vector< ArcSetup >& setups, const FlightSettings& settings,
    std::vector< std::vector< PieceRecord > >& records, std::vector< FlownArc >& arcs, std::vector< ArcEndRows >& rows )
{
    if ( settings.batch )
    {
        if ( auto failed = batch_jacobians( models, setups, settings, records ) )
        {
            return { std::move( *failed ) };
        }
    }
    rows.assign( setups.size(), ArcEndRows{} );
    std::vector< std::optional< Error > > failed( setups.size() );
    for_each_task(
        setups.size(), settings.threads,
        [&]( std::size_t k )
        {
            auto r = arc_rows( setups[k], arcs[k], settings, records[k] );
            if ( r )
            {
                rows[k] = *r;
            }
            else
            {
                failed[k] = r.error();
            }
        } );
    std::vector< Error > errors;
    for ( const auto& e : failed )
    {
        if ( e )
        {
            errors.push_back( *e );
        }
    }
    if ( errors.empty() )
    {
        for ( std::size_t c = 0; c < plan.chains.size(); ++c )
        {
            if ( auto e = chain_partials( states, plan.chains[c], changes.chains[c], setups, rows, arcs ) )
            {
                errors.push_back( std::move( *e ) );
            }
        }
    }
    return errors;
}

// NOLINTBEGIN(readability-redundant-member-init)
// An arc's places asked (section 7.6): their shares as asked; the interior ones (0 < share < 1) by their sigma, the
// share along the flight from the origin, with their epochs, their states and their flight's pass 1; the places at the
// origin's own epoch. Places at epochs (`fixed`, `count` of them: spec 0042 section 4.3, part 3) are all flown to,
// the arc's ends' epochs too: an end's own rows are of an epoch that moves.
struct PlaceFlight
{
    bool asked{ false };
    bool fixed{ false };
    std::size_t count{ 0 };
    std::vector< double > shares{};
    std::vector< std::size_t > order{}; // the flown places' indices into those asked, by sigma
    std::vector< double > sigma{};
    std::vector< Tdb > times{};
    std::vector< FlightEnd > ends{};
    std::vector< PieceRecord > records{};
    std::size_t leading{ 0 };
};
// NOLINTEND(readability-redundant-member-init)

// An arc's places at epochs (spec 0042 section 4.3, part 3): each within the arc as flown, ordered along its flight
// from the origin.
inline void epoch_places(
    const ArcSetup& s, const ArcPlaces& asked, const std::string& path, const FlownArc& arc, PlaceFlight& f,
    std::vector< Error >& errors )
{
    f.fixed = true;
    f.count = asked.epochs.size();
    const FlightEnd& origin = s.backward ? arc.end : arc.start;
    const FlightEnd& far = s.backward ? arc.start : arc.end;
    std::vector< double > from_origin;
    for ( std::size_t i = 0; i < asked.epochs.size(); ++i )
    {
        const Tdb& e = asked.epochs[i];
        if ( e < arc.start.epoch || arc.end.epoch < e )
        {
            errors.push_back( error(
                std::format( "{}.epochs[{}]", path, i ),
                std::format(
                    "{} is outside {}'s flight, from {} to {}", e, asked.arc, arc.start.epoch, arc.end.epoch ) ) );
            return;
        }
        from_origin.push_back( std::abs( ( e - origin.epoch ).to_seconds() ) );
        f.order.push_back( i );
    }
    std::ranges::stable_sort( f.order, {}, [&]( std::size_t i ) { return from_origin[i]; } );
    const double span = std::abs( ( far.epoch - origin.epoch ).to_seconds() );
    for ( const std::size_t i : f.order )
    {
        f.sigma.push_back( span > 0.0 ? from_origin[i] / span : 0.0 );
        f.times.push_back( asked.epochs[i] );
    }
}

// One arc's places asked of the flight (section 7.6, entry `a` of FlightSettings::places) checked, its interior ones
// ordered and timed from its flight.
inline void place_times_of(
    const TrajectoryDescription& t, const std::vector< ArcSetup >& setups, const ArcPlaces& asked, std::size_t a,
    const std::vector< FlownArc >& arcs, std::vector< PlaceFlight >& flights, std::vector< Error >& errors )
{
    const std::string path = std::format( "places[{}]", a );
    const Timeline timeline = timeline_of( t );
    const auto at =
        std::ranges::find_if( timeline.arcs, [&]( const TimelineEntry* e ) { return e->name == asked.arc; } );
    if ( at == timeline.arcs.end() )
    {
        errors.push_back( error( path + ".arc", std::format( "no arc named '{}'", asked.arc ) ) );
        return;
    }
    const auto k = static_cast< std::size_t >( at - timeline.arcs.begin() );
    const ArcSetup& s = setups[k];
    PlaceFlight& f = flights[k];
    if ( s.impulse || f.asked )
    {
        errors.push_back( error(
            path + ".arc", s.impulse ? "an impulse is an instant: it has no places"
                                     : std::format( "{}'s places are asked twice", asked.arc ) ) );
        return;
    }
    f.asked = true;
    if ( !asked.epochs.empty() )
    {
        if ( !asked.shares.empty() )
        {
            errors.push_back( error( path, "an arc's places are shares of its time or epochs, one of the two" ) );
            return;
        }
        epoch_places( s, asked, path, arcs[k], f, errors );
        return;
    }
    f.shares = asked.shares;
    for ( std::size_t i = 0; i < f.shares.size(); ++i )
    {
        const double share = f.shares[i];
        if ( !std::isfinite( share ) || share < 0.0 || share > 1.0 )
        {
            errors.push_back(
                error( std::format( "{}.shares[{}]", path, i ), "a share of the arc's time is in [ 0, 1 ]" ) );
        }
        else if ( share > 0.0 && share < 1.0 )
        {
            f.order.push_back( i );
        }
    }
    const auto sigma_of = [&]( std::size_t i ) { return s.backward ? 1.0 - f.shares[i] : f.shares[i]; };
    std::ranges::stable_sort( f.order, {}, sigma_of );
    const FlownArc& arc = arcs[k];
    const FlightEnd& origin = s.backward ? arc.end : arc.start;
    const FlightEnd& far = s.backward ? arc.start : arc.end;
    const double span = ( far.epoch - origin.epoch ).to_seconds();
    for ( const std::size_t i : f.order )
    {
        f.sigma.push_back( sigma_of( i ) );
        const auto d = time_frames::Duration::nearest( f.sigma.back() * span );
        if ( !d )
        {
            errors.push_back( error( path, "a place's epoch is out of range" ) );
            return;
        }
        f.times.push_back( origin.epoch + *d );
    }
}

// The places asked of the flight (section 7.6) checked, each arc's interior ones ordered and timed from its flight.
[[nodiscard]] inline std::vector< Error > place_times(
    const TrajectoryDescription& t, const std::vector< ArcSetup >& setups, const FlightSettings& settings,
    const std::vector< FlownArc >& arcs, std::vector< PlaceFlight >& flights )
{
    std::vector< Error > errors;
    for ( std::size_t a = 0; a < settings.places.size(); ++a )
    {
        place_times_of( t, setups, settings.places[a], a, arcs, flights, errors );
    }
    return errors;
}

// Each arc's interior places flown (section 7.6), the arcs a task each: from its origin with its thrust, law and
// fraction, without its event, stopped at each place; with partials each piece's pass 1 kept.
[[nodiscard]] inline std::vector< Error > fly_places(
    const std::vector< ArcSetup >& setups, const FlightSettings& settings, const std::vector< FlownArc >& arcs,
    std::vector< PlaceFlight >& flights )
{
    FlightSettings plain = settings;
    plain.keep_solutions = false;
    std::vector< std::optional< Error > > failed( flights.size() );
    for_each_task(
        flights.size(), settings.threads,
        [&]( std::size_t k )
        {
            PlaceFlight& f = flights[k];
            if ( f.times.empty() )
            {
                return;
            }
            ArcSetup s = setups[k];
            s.until = std::nullopt;
            const FlightEnd& origin = s.backward ? arcs[k].end : arcs[k].start;
            const auto flown = with_model(
                *s.model,
                [&]( Base& base, std::vector< double >& p )
                {
                    return with_directions(
                        s, origin.epoch,
                        [&]< class D, class DD >(
                            const D& direction, const DD& /*dual*/ ) -> std::expected< void, Error >
                        {
                            auto ends = fly_place_pieces(
                                base, p, direction, s, plain, origin, f.times, settings.partials ? &f.records : nullptr,
                                f.leading );
                            if ( !ends )
                            {
                                return std::unexpected{ ends.error() };
                            }
                            f.ends = std::move( *ends );
                            return {};
                        } );
                } );
            if ( !flown )
            {
                failed[k] = flown.error();
            }
        } );
    std::vector< Error > errors;
    for ( auto& e : failed )
    {
        if ( e )
        {
            errors.push_back( std::move( *e ) );
        }
    }
    return errors;
}

// Each arc's places' rows by the trajectory's columns (section 7.6): their pass 2 (a task each arc) from the arc's own
// far end's epoch row, then onto the trajectory's columns from the origin's partials as the far end is.
[[nodiscard]] inline std::vector< Error > place_partials(
    const std::vector< ArcSetup >& setups, const FlightSettings& settings, const std::vector< ArcEndRows >& rows,
    const std::vector< FlownArc >& arcs, std::vector< PlaceFlight >& flights,
    std::vector< std::vector< EndPartials > >& out )
{
    std::vector< std::optional< Error > > failed( flights.size() );
    for_each_task(
        flights.size(), settings.threads,
        [&]( std::size_t k )
        {
            PlaceFlight& f = flights[k];
            if ( f.times.empty() )
            {
                return;
            }
            ArcSetup s = setups[k];
            s.until = std::nullopt;
            const FlightEnd& origin = s.backward ? arcs[k].end : arcs[k].start;
            const EndPartials& from = s.backward ? arcs[k].end_partials : arcs[k].start_partials;
            const ArcRow far = rows[k].row( 7 );
            const auto done = with_model(
                *s.model,
                [&]( Base& base, std::vector< double >& p )
                {
                    return with_directions(
                        s, origin.epoch,
                        [&]< class D, class DD >( const D& direction, const DD& dual ) -> std::expected< void, Error >
                        {
                            auto r = place_pass2(
                                base, p, direction, dual, s, settings, origin, f.sigma, f.fixed, far, f.records,
                                f.leading );
                            if ( !r )
                            {
                                return std::unexpected{ r.error() };
                            }
                            for ( const auto& place : *r )
                            {
                                out[k].push_back( arc_partials( s, place, from ) );
                            }
                            return {};
                        } );
                } );
            if ( !done )
            {
                failed[k] = done.error();
            }
        } );
    std::vector< Error > errors;
    for ( auto& e : failed )
    {
        if ( e )
        {
            errors.push_back( std::move( *e ) );
        }
    }
    return errors;
}

// An arc's place from its places' flight, the flight's state `at`; with partials (`rows`) its rows.
inline void add_flown_place( const PlaceFlight& f, const std::vector< EndPartials >* rows, std::size_t at, FlownArc& a )
{
    a.places.push_back( f.ends[at] );
    if ( rows != nullptr )
    {
        a.place_partials.push_back( ( *rows )[at] );
    }
}

// An arc's place at one of its own ends; with partials its rows.
inline void add_end_place( bool at_start, bool partials, FlownArc& a )
{
    a.places.push_back( at_start ? a.start : a.end );
    if ( partials )
    {
        a.place_partials.push_back( at_start ? a.start_partials : a.end_partials );
    }
}

// Each arc's places in the order of their shares (section 7.6): its ends for 0 and 1, the places' flight's states for
// the others; with partials their rows.
inline void place_results(
    const FlightSettings& settings, const std::vector< PlaceFlight >& flights,
    const std::vector< std::vector< EndPartials > >& partials, std::vector< FlownArc >& arcs )
{
    for ( std::size_t k = 0; k < flights.size(); ++k )
    {
        const PlaceFlight& f = flights[k];
        FlownArc& a = arcs[k];
        const std::vector< EndPartials >* rows = settings.partials ? &partials[k] : nullptr;
        std::vector< std::size_t > position( std::max( f.shares.size(), f.count ), 0 );
        for ( std::size_t j = 0; j < f.order.size(); ++j )
        {
            position[f.order[j]] = j;
        }
        for ( std::size_t i = 0; i < f.count; ++i )
        {
            add_flown_place( f, rows, position[i], a );
        }
        for ( std::size_t i = 0; i < f.shares.size(); ++i )
        {
            const double share = f.shares[i];
            if ( share == 0.0 || share == 1.0 )
            {
                add_end_place( share == 0.0, settings.partials, a );
                continue;
            }
            add_flown_place( f, rows, position[i], a );
        }
    }
}

} // namespace detail::flight_impl

namespace detail::flight_impl
{

// The places asked of the flight (section 7.6): checked, timed and flown.
[[nodiscard]] inline std::vector< Error > flown_places(
    const TrajectoryDescription& t, const std::vector< ArcSetup >& setups, const FlightSettings& settings,
    std::vector< FlownArc >& arcs, std::vector< PlaceFlight >& places )
{
    if ( settings.places.empty() )
    {
        return {};
    }
    std::vector< Error > errors = place_times( t, setups, settings, arcs, places );
    if ( errors.empty() )
    {
        errors = fly_places( setups, settings, arcs, places );
    }
    return errors;
}

// Each meeting's gaps (section 2.2 rule 4), the forward side taken into the backward side's centre where it changes
// (spec 0036 (4), `changes`: an entry per meeting); with `partials` their rows by the variables.
[[nodiscard]] inline std::expected< std::vector< MeetingGap >, std::vector< Error > > meeting_gaps(
    const TrajectoryDescription& t, const ArcPlan& plan, const std::vector< std::optional< BoundaryState > >& states,
    const std::vector< std::optional< BodyChain > >& changes, bool partials, const std::vector< FlownArc >& arcs )
{
    std::vector< MeetingGap > out;
    std::vector< Error > errors;
    const Timeline timeline = timeline_of( t );
    out.reserve( plan.meetings.size() );
    for ( std::size_t i = 0; i < plan.meetings.size(); ++i )
    {
        const Meeting& m = plan.meetings[i];
        const FlownArc& forward_arc = arcs[m.forward_arc];
        FlightEnd forward = forward_arc.end;
        EndPartials forward_partials = partials ? forward_arc.end_partials : EndPartials{};
        if ( const auto& change = changes[i] )
        {
            const TimelineEntry* at = timeline.boundaries[m.boundary];
            const auto shift = centre_shift(
                *change, forward.epoch,
                at != nullptr ? detail::trajectory_impl::entry_path( *at ) : std::string{ "timeline" } );
            if ( !shift )
            {
                errors.push_back( shift.error() );
                continue;
            }
            forward.x += shift->state;
            if ( partials )
            {
                forward_partials = shifted( *shift, forward_partials );
            }
        }
        const BoundaryState state = states[m.boundary].value_or( BoundaryState{} );
        const FlightEnd backward = m.backward_arc ? arcs[m.backward_arc.value_or( 0 )].start : state.end;
        const EndPartials backward_partials =
            m.backward_arc ? arcs[m.backward_arc.value_or( 0 )].start_partials : state.rows;
        out.push_back(
            MeetingGap{ .boundary = m.boundary,
                        .epoch = ( backward.epoch - forward.epoch ).to_seconds(),
                        .position = backward.x.head< 3 >() - forward.x.head< 3 >(),
                        .velocity = backward.x.tail< 3 >() - forward.x.tail< 3 >(),
                        .mass = backward.mass - forward.mass,
                        .partials = partials ? difference( backward_partials, forward_partials ) : EndPartials{},
                        .earlier = forward,
                        .earlier_partials = std::move( forward_partials ),
                        .later = backward,
                        .later_partials = backward_partials } );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

} // namespace detail::flight_impl

// A trajectory flown (spec 0032 section 6.4): checked against its universe, planned (section 6.2), each dynamics'
// model built once, each chain of arcs flown in turn (the chains on `settings.threads` threads; the same bits for any
// number), each arc in its direction from its origin (a state's Cartesian form and its mass, or its neighbour's end),
// with its law's thrust over the mass where it thrusts, for its duration or until its event; and each meeting's gaps.
// With `settings.partials`, each end's and each meeting's partials by the trajectory's variables (section 6.5).
[[nodiscard]] std::expected< TrajectoryFlight, std::vector< Error > > fly_trajectory(
    const UniverseDescription& universe, const TrajectoryDescription& t, const FlightSettings& settings = {} );

// Spec 0036 section 9.2: named axes' transforms from ICRF at TDB epochs, each the 6 x 6 [ R 0 ; R_dot R ] that takes an
// ICRF state into the axes (SPICE's sxform; R_dot zero for axes fixed at an epoch), through one of a resolved
// universe's dynamics (its ephemerides and Earth orientation; its terms with a mass left out, as the axes need no
// force). `icrf` is the identity, without a dynamics. With `models`, the dynamics' model kept there. The errors at
// `axes`, `dynamics` or the epoch's index.
[[nodiscard]] std::expected< std::vector< Mat6d >, Error > axes_transforms(
    const UniverseDescription& universe, std::string_view axes, std::string_view dynamics,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models = nullptr );

// Spec 0034 section 3.1: `body`'s states about `center` at TDB epochs, along the named `axes` of a resolved universe
// ([km, km/s], one a row): body_states' in ICRF times axes_transforms' matrices, so that in axes that turn the velocity
// is the one relative to them, as a Cartesian state's (spec 0032 section 10.1). `dynamics` as axes_transforms'; with
// `models`, the ephemerides and the dynamics' model kept there. The errors as body_states' and axes_transforms'.
[[nodiscard]] std::expected< std::vector< Vec6d >, Error > body_states(
    const UniverseDescription& universe, std::string_view body, std::string_view center, std::string_view axes,
    std::string_view dynamics, std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models = nullptr );

// Spec 0042 section 4.2 (3): the transforms between two of a resolved universe's axes at TDB epochs, each the 6 x 6
// [ R 0 ; R_dot R ] that takes a state along `source` into `target`, the velocity relative to each: T_target times the
// inverse of T_source, axes_transforms' matrices (axes_transforms' own, to the bit, where `source` is icrf; the
// identity where the two are the same). `dynamics` and `models` as there. The errors at `source`, `target`, `dynamics`
// or the epoch's index.
[[nodiscard]] std::expected< std::vector< Mat6d >, Error > axes_between(
    const UniverseDescription& universe, std::string_view source, std::string_view target, std::string_view dynamics,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models = nullptr );

// Spec 0042 section 4.2 (1), (2): `point`'s states about `center` at TDB epochs along the named `axes` ([km, km/s], one
// a row), each of the two a body or a station of a resolved universe: a station stands at its place (spec 0022 (1)) in
// its body's body-fixed axes, so that in those axes it does not move. Two bodies are body_states', to the bit.
// Geometric: no light time. `dynamics` and `models` as axes_transforms'. The errors at `point`, `center`, `axes`,
// `dynamics`, `ephemerides[i]` or the epoch's index.
[[nodiscard]] std::expected< std::vector< Vec6d >, Error > point_states(
    const UniverseDescription& universe, std::string_view point, std::string_view center, std::string_view axes,
    std::string_view dynamics, std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models = nullptr );

// Spec 0042 section 4.4 (9): the states an orbit of a document is at TDB epochs, about `center` (the orbit's own
// where empty) along the named `axes` of a resolved universe ([km, km/s], one a row). The orbit's own six numbers
// (orbit_state, with its centre's gm) go from its frame at each epoch into ICRF's axes as a control point's do
// (Keplerian elements and an asymptote in axes fixed at the epoch, a Cartesian orbit's velocity relative to its
// axes); the centre's state about `center` is added (body_states'); the sum is taken into `axes` as point_states'
// is (the velocity relative to them). For the orbit's own centre and icrf, to the bit the state a flight from a
// control point of the orbit starts at where its dynamics are about that centre. `dynamics` and `models` as
// axes_transforms'. The errors at `orbit` (its form), `orbit.center`, `orbit.frame`, `center`, `axes`, `dynamics`
// or the epoch's index.
[[nodiscard]] std::expected< std::vector< Vec6d >, Error > orbit_states(
    const UniverseDescription& universe, const OrbitDescription& orbit, std::string_view center, std::string_view axes,
    std::string_view dynamics, std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::shared_ptr< FlightModels >& models = nullptr );

// The model of `dynamics`, one of the trajectory's, that a flight of it with `models` flies in (its first state's mass
// the reference): what a problem's rows read their axes and bodies from.
[[nodiscard]] std::expected< std::shared_ptr< const detail::flight_impl::FlownModel >, Error > kept_model(
    const UniverseDescription& universe, const TrajectoryDescription& t, std::string_view dynamics,
    double reference_mass, const std::shared_ptr< FlightModels >& models );

// Spec 0042 section 4.5 (part 3): the model a flight of `spacecraft` flies in `dynamics` from `mass` [kg] (flown_model:
// the dynamics' model with the universe's ephemerides and Earth orientation, the spacecraft its spacecraft, and a
// parameter `mass` at that mass where a term has one), from `models` where they keep it, as a flight's: what the
// estimation and the prediction of a universe run on. The errors at `dynamics` and `spacecraft`.
[[nodiscard]] std::expected< std::shared_ptr< const Model >, Error > dynamics_model(
    const UniverseDescription& universe, std::string_view dynamics, std::string_view spacecraft, double mass,
    const std::shared_ptr< FlightModels >& models = nullptr );

// Spec 0042 section 4.5 (part 4): the model a universe's named axes are read in through `dynamics` (axes_transforms':
// the dynamics' model without the terms that need a mass), from `models` where they keep it. Its earth_orientation()
// is the universe's table, which the products' orbit takes. The error at `dynamics`.
[[nodiscard]] std::expected< std::shared_ptr< const Model >, Error > axes_model(
    const UniverseDescription& universe, std::string_view dynamics,
    const std::shared_ptr< FlightModels >& models = nullptr );

// The universe's ephemerides from `models`, read there once, for body_states.
[[nodiscard]] std::expected< std::shared_ptr< const time_frames::SpkKernels >, Error > kept_ephemerides(
    const UniverseDescription& universe, FlightModels& models );

} // namespace lunorbit::dynamics
