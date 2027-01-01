// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A problem's rows (spec 0032 sections 7.2, 7.4 to 7.6; increments 4.3 part (b), 4.4 and 4.5), tier H: each
// constraint's function at its point of a flown trajectory, or at its places along an arc, and its partials by the
// trajectory's variables, the objective's, and the rows that hold each meeting's two sides together. The functions are
// evaluated in dual numbers on the point's state, mass and epoch, then chained with the point's partials (spec 0032
// section 6.5); a mean in the point's dynamics alone, its partials by central differences; what the rows need is
// prepared once (`rows_setup`), so that a solve's iterations flow and evaluate. Between an arc's places the flight's
// stored steps are sampled (`place_excursions`) and places added where a constraint leaves its range
// (`refine_places`).
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <functional>
#include <iterator>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/drag.hpp"
#include "lunorbit/dynamics/elements.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/host/arc_plan.hpp"
#include "lunorbit/dynamics/host/body_chain.hpp"
#include "lunorbit/dynamics/host/equinoctial_means.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory_description.hpp"
#include "lunorbit/dynamics/host/trajectory_flight.hpp"
#include "lunorbit/dynamics/host/trajectory_variables.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/dynamics/point_function.hpp"
#include "lunorbit/dynamics/steered_flight.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/derivative_storage.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/scenario_problem.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/station.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init)

// A row: its value in its unit (an angle's taken across the wrap from its reference), its bounds (equal: both the
// value it equals), its tolerance, and its partials by the trajectory's variables, sparse.
struct ProblemRow
{
    std::string name{}; // constraints.NAME, or a meeting's ARC.start.COMPONENT
    double value{ 0.0 };
    double lower{ -std::numeric_limits< double >::infinity() };
    double upper{ std::numeric_limits< double >::infinity() };
    double tolerance{ 1.0 };
    std::vector< std::size_t > columns{}; // sorted; empty for a flight without partials
    std::vector< double > partials{};
};

// The objective's function at its point, and its partials.
struct ObjectiveRow
{
    Goal goal{ Goal::Minimise };
    double value{ 0.0 };
    std::optional< double > scale{}; // none: the solver's objective_scale
    std::vector< std::size_t > columns{};
    std::vector< double > partials{};
};

struct ProblemRows
{
    std::optional< ObjectiveRow > objective{};
    std::vector< ProblemRow >
        rows{}; // the constraints' in their order (over an arc constraints.NAME[k]), each meeting's
};

// A constraint over an arc between its places (section 7.6): a sample of the flight's stored steps, the function there
// and how far it is beyond the constraint's range, in its tolerances (negative inside it).
struct PlaceExcursion
{
    std::size_t constraint{ 0 }; // its index in RowsSetup::constraints
    std::string name{};          // constraints.NAME
    double share{ 0.0 };         // of the arc's time from its earlier boundary
    double value{ 0.0 };         // in the function's unit
    double excess{ 0.0 };
};

struct PlaceExcursions
{
    std::vector< PlaceExcursion > proposed{};  // each interval's worst sample, where it is beyond by more than 1
    std::optional< PlaceExcursion > largest{}; // the largest excess sampled (none: no constraint over an arc)
};

namespace detail::rows_impl
{

// A function at a point (section 10.5: the dynamics' setup of the function) and the point's own: its address for
// errors, the arc and its end; for a mean (section 7.4), the point's dynamics' model and its mass parameter (none: no
// term with a mass). NOLINTBEGIN(readability-redundant-member-init)
struct PointSetup : dynamics::FunctionSetup
{
    std::string path{};
    std::size_t arc{ 0 };
    ArcEnd end{ ArcEnd::End };
    std::optional< std::size_t > meeting{}; // a control point no arc starts at (12.6): its state, the meeting's later
    bool mean{ false };
    std::shared_ptr< const dynamics::Model > model{};
    std::optional< std::size_t > mass{};
};
// NOLINTEND(readability-redundant-member-init)

// A constraint at a point, or over an arc (section 7.6: `over` its name, at the shares of its time from its earlier
// boundary, ascending).
struct ConstraintSetup
{
    std::string name{};
    PointSetup point{};
    double lower{ -std::numeric_limits< double >::infinity() };
    double upper{ std::numeric_limits< double >::infinity() };
    double tolerance{ 1.0 };
    std::optional< double > reference{}; // an angle's: its value taken across the wrap from here
    std::optional< PointSetup > since{}; // a change's earlier point (section 12.7)
    std::string over{};                  // none: at its point
    std::vector< double > shares{};
};

// A meeting: its boundary, its name (the later arc's start), its matching, the centre's gm (equinoctial elements').
struct MeetingSetup
{
    std::size_t boundary{ 0 };
    std::string name{};
    MatchingDescription matching{};
    double gm{ 0.0 };
};

} // namespace detail::rows_impl

// What a problem's rows need, prepared once by rows_setup: each function's point, body and axes, each meeting's
// matching; the models whose Earth orientation tables the named axes read.
struct RowsSetup
{
    std::optional< detail::rows_impl::PointSetup > objective{};
    std::vector< std::size_t > impulses{}; // an objective without a point: the arcs whose Δv it sums (spec 0036)
    Goal goal{ Goal::Minimise };
    std::optional< double > scale{};
    std::vector< detail::rows_impl::ConstraintSetup > constraints{};
    std::vector< detail::rows_impl::MeetingSetup > meetings{};
    std::vector< std::shared_ptr< const dynamics::Model > > models{}; // the axes' tables' and the means' models
    std::vector< dynamics::detail::flight_impl::RotatingChains >
        chains{};          // the chains two bodies' axes read (section 10.3), a model each
    unsigned threads{ 0 }; // the means' central differences (0: the machine's)
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::rows_impl
{

inline constexpr std::string_view component = "problem.rows";

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = std::string{ component }, .message = std::move( message ), .path = std::move( path ) };
}

using D8 = math::Dual< double, math::Static< 8 > >;
using D16 = math::Dual< double, math::Static< 16 > >;

// A row's partials: gradient blocks of eight ( x, mass, epoch ), each times its point's partials, summed by column.
class Chained
{
public:
    void add( std::span< const double > g, const dynamics::EndPartials& p )
    {
        for ( std::size_t j = 0; j < p.columns.size(); ++j )
        {
            double s = 0.0;
            for ( std::size_t i = 0; i < 8; ++i )
            {
                s += g[i] * p.rows( static_cast< Eigen::Index >( i ), static_cast< Eigen::Index >( j ) );
            }
            terms_.emplace_back( p.columns[j], s );
        }
    }

    void into( std::vector< std::size_t >& columns, std::vector< double >& partials )
    {
        std::ranges::sort( terms_, {}, &std::pair< std::size_t, double >::first );
        columns.clear();
        partials.clear();
        for ( const auto& [c, v] : terms_ )
        {
            if ( !columns.empty() && columns.back() == c )
            {
                partials.back() += v;
                continue;
            }
            columns.push_back( c );
            partials.push_back( v );
        }
    }

private:
    std::vector< std::pair< std::size_t, double > > terms_;
};

// Spec 0036 section 4: an impulse's |Δv|, | v⁺ − v⁻ | of its two states (the same instant, the same centre), its
// partials through theirs added to `chained`: u = Δv / |Δv| on v⁺, −u on v⁻ (none at Δv = 0).
[[nodiscard]] inline double add_delta_v( const dynamics::FlownArc& a, Chained& chained )
{
    const Vec3d dv = a.end.x.tail< 3 >() - a.start.x.tail< 3 >();
    const double n = dv.norm();
    if ( n > 0.0 )
    {
        std::array< double, 8 > after{};
        std::array< double, 8 > before{};
        for ( std::size_t k = 0; k < 3; ++k )
        {
            after[3 + k] = dv[static_cast< Eigen::Index >( k )] / n;
            before[3 + k] = -after[3 + k];
        }
        chained.add( after, a.end_partials );
        chained.add( before, a.start_partials );
    }
    return n;
}

// Section 9.4: a state x about the centre of the point's dynamics at t + dt taken about the function's body, where that
// is another (the dynamics' `about_body`), its error at the point's address.
template< class T >
[[nodiscard]] std::expected< void, Error > about_body(
    const PointSetup& s, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const T& dt, Vec6< T >& x )
{
    if ( auto moved = dynamics::about_body( s, t, dt, x ); !moved )
    {
        return std::unexpected{ error( s.path, moved.error() ) };
    }
    return {};
}

// Spec 0036 section 3: an asymptote's function where the orbit is bound (its value not finite) is an error.
[[nodiscard]] inline std::expected< void, Error > hyperbola_at(
    const std::string& path, dynamics::PointFunction f, const time_frames::Epoch< time_frames::TimeScale::TDB >& t,
    double value )
{
    if ( dynamics::needs_hyperbola( f ) && !std::isfinite( value ) )
    {
        return std::unexpected{ error(
            path, std::format(
                      "{} at {}: the orbit is bound about its body (C3 <= 0), it has no asymptote",
                      config::Scalar< dynamics::PointFunction >::write( f ).scalar, t ) ) };
    }
    return {};
}

// The function at a flight's end and its gradient by ( x, mass, epoch ).
[[nodiscard]] inline std::expected< D8, Error > point_dual( const PointSetup& s, const dynamics::FlightEnd& e )
{
    Vec6< D8 > x;
    for ( int r = 0; r < 6; ++r )
    {
        x[r] = D8::variable( e.x[r], static_cast< std::size_t >( r ) );
    }
    const D8 mass = D8::variable( e.mass, 6 );
    const D8 dt = D8::variable( 0.0, 7 );
    if ( auto moved = about_body( s, e.epoch, dt, x ); !moved )
    {
        return std::unexpected{ moved.error() };
    }
    const auto turn = dynamics::point_axes( s, e.epoch, dt );
    if ( !turn )
    {
        return std::unexpected{ error(
            s.path, std::format( "the axes at {}: {}", e.epoch, time_frames::describe( turn.error() ) ) ) };
    }
    const D8 v = dynamics::point_value(
        dynamics::point_data( s ), x, mass, e.epoch.offset().to_seconds() + dt, turn->rows, turn->rate, turn->pair );
    if ( auto bound = hyperbola_at( s.path, s.function, e.epoch, v.v ); !bound )
    {
        return std::unexpected{ bound.error() };
    }
    return v;
}

[[nodiscard]] inline std::array< double, 8 > gradient( const D8& v )
{
    std::array< double, 8 > g{};
    for ( std::size_t i = 0; i < 8; ++i )
    {
        g[i] = v.d[i];
    }
    return g;
}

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
    for ( std::size_t w = 0; w < workers; ++w )
    {
        pool.emplace_back(
            [&task, w, workers, count]
            {
                for ( std::size_t k = w; k < count; k += workers )
                {
                    task( k );
                }
            } );
    }
}

// Section 7.4's mean (increment 4.4): ( p, f, g, h, k ) and the mean longitude.
using MeanElements = Vec< double, 6 >;

inline constexpr double mean_steps = 256.0;     // the mean's fixed steps a revolution (spec 0030's)
inline constexpr double mean_state_step = 1e-6; // of the position's or the velocity's size (spec 0030 (12))
inline constexpr double mean_mass_step = 1e-4;  // of the mass
inline constexpr double mean_epoch_step = 60.0; // s (spec 0030 (12))

// A function of the mean ( p, f, g, h, k, lambda ) (section 7.4): a, e, the radii, i, the node, the argument of
// perigee, and the mean argument of latitude lambda - Omega ( omega + M, as spec 0021's mean elements carry it).
template< class T >
[[nodiscard]] T mean_value( PointFunction f, const Vec< T, 6 >& m )
{
    const T e2 = m[1] * m[1] + m[2] * m[2];
    const T a = m[0] / ( 1.0 - e2 );
    switch ( f )
    {
    case PointFunction::SemiMajorAxis:
        return a;
    case PointFunction::Eccentricity:
        return sqrt( e2 );
    case PointFunction::PerigeeRadius:
        return a * ( 1.0 - sqrt( e2 ) );
    case PointFunction::ApogeeRadius:
        return a * ( 1.0 + sqrt( e2 ) );
    case PointFunction::Inclination:
        return 2.0 * atan( sqrt( m[3] * m[3] + m[4] * m[4] ) );
    case PointFunction::Node:
        return atan2( m[4], m[3] );
    case PointFunction::ArgumentOfPerigee:
        return atan2( m[2], m[1] ) - atan2( m[4], m[3] );
    case PointFunction::ArgumentOfLatitude:
        return m[5] - atan2( m[4], m[3] );
    default:
        return a; // the others have no mean (check_problem)
    }
}

// The coasting mean (spec 0028 (27)) at the epoch t of the state x [km, km/s, ICRF, about the body] with the mass: the
// point's dynamics' model alone, without thrust, its mass parameter the mass, in the function's axes fixed at t
// (ICRF's for a function without axes), on a fixed step of a 256th of the osculating period, so that the mean is a
// smooth function of its inputs for the central differences (spec 0030 (12)).
[[nodiscard]] inline std::expected< MeanElements, Error > mean_at(
    const PointSetup& s, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const Vec6d& x, double mass )
{
    const std::string path = s.path + ".mean";
    std::vector< double > p( s.model->parameters().begin(), s.model->parameters().end() );
    if ( s.mass )
    {
        p[*s.mass] = mass;
    }
    const auto base = s.model->dynamics( std::span< const double >{ p } );
    if ( !base )
    {
        return std::unexpected{ error( path, base.error().message ) };
    }
    const auto rows = dynamics::axes_rows( s.axes, t, 0.0 );
    if ( !rows )
    {
        return std::unexpected{ error(
            path, std::format( "the axes at {}: {}", t, time_frames::describe( rows.error() ) ) ) };
    }
    const dynamics::Rotated< dynamics::ModelDynamics< double > > f{ .f = &*base, .q = *rows };
    Vec6d y;
    y.head< 3 >() = *rows * x.head< 3 >();
    y.tail< 3 >() = *rows * x.tail< 3 >();
    const double period = dynamics::keplerian_period( y, s.gm );
    if ( !std::isfinite( period ) )
    {
        return std::unexpected{ error( path, "the point's orbit is not bound: it has no mean" ) };
    }
    const double step = period / mean_steps;
    const dynamics::EquinoctialMeanOptions options{
        .integration =
            dynamics::Options{ .rtol = 1.0, .atol = 1.0, .h_max = step, .h_initial = step, .max_steps = 10'000'000 }
    };
    const auto m = dynamics::coasting_mean( f, t, y, s.gm, options );
    if ( !m )
    {
        return std::unexpected{ error( path, std::format( "the mean: {}", m.error().message ) ) };
    }
    MeanElements out;
    out << m->elements, m->longitude;
    return out;
}

// The step of the mean's central differences in column c of ( x, mass, epoch ) (spec 0030 (12)): the state's
// components by 1e-6 of the position's or the velocity's size, the mass by 1e-4 of it, the epoch by a minute.
[[nodiscard]] inline double mean_step( const dynamics::FlightEnd& e, std::size_t c )
{
    if ( c < 3 )
    {
        return mean_state_step * e.x.head< 3 >().norm();
    }
    if ( c < 6 )
    {
        return mean_state_step * e.x.tail< 3 >().norm();
    }
    return c == 6 ? mean_mass_step * e.mass : mean_epoch_step;
}

// The mean of task k of the central differences: 0 the point's own, 2 c + 1 and 2 c + 2 column c moved up and down;
// none for the mass where no term has one (its column is zero).
[[nodiscard]] inline std::expected< std::optional< MeanElements >, Error > moved_mean(
    const PointSetup& s, const dynamics::FlightEnd& e, std::size_t task )
{
    Vec6d x = e.x;
    double mass = e.mass;
    auto t = e.epoch;
    if ( task > 0 )
    {
        const std::size_t c = ( task - 1 ) / 2;
        const double h = ( ( task - 1 ) % 2 == 0 ? 1.0 : -1.0 ) * mean_step( e, c );
        if ( c < 6 )
        {
            x[static_cast< Eigen::Index >( c )] += h;
        }
        else if ( c == 6 )
        {
            if ( !s.mass )
            {
                return std::nullopt;
            }
            mass += h;
        }
        else
        {
            const auto d = time_frames::Duration::nearest( h );
            if ( !d )
            {
                return std::unexpected{ error( s.path + ".mean", "the epoch's step is out of range" ) };
            }
            t = t + *d;
        }
    }
    auto m = mean_at( s, t, x, mass );
    if ( !m )
    {
        return std::unexpected{ std::move( m.error() ) };
    }
    return *m;
}

// The function of the mean at a flight's end and its gradient by ( x, mass, epoch ): the mean's partials by central
// differences (mean_step), the means over the threads; `partials` false: the value alone.
[[nodiscard]] inline std::expected< D8, Error > mean_dual(
    const PointSetup& s, const dynamics::FlightEnd& e, bool partials, unsigned threads )
{
    const std::size_t columns = partials ? 8 : 0;
    std::vector< std::expected< std::optional< MeanElements >, Error > > means( 1 + 2 * columns );
    over_threads( means.size(), threads, [&]( std::size_t task ) { means[task] = moved_mean( s, e, task ); } );
    for ( const auto& m : means )
    {
        if ( !m )
        {
            return std::unexpected{ m.error() };
        }
    }
    const auto value = [&]( std::size_t task ) { return means[task]->value_or( MeanElements::Zero() ); };
    Vec< D8, 6 > m;
    for ( int r = 0; r < 6; ++r )
    {
        m[r] = D8{ value( 0 )[r] };
        for ( std::size_t c = 0; c < columns; ++c )
        {
            m[r].d[c] = ( value( 1 + 2 * c )[r] - value( 2 + 2 * c )[r] ) / ( 2.0 * mean_step( e, c ) );
        }
    }
    return mean_value( s.function, m );
}

// An angle in dual numbers taken across the wrap: the value nearest the reference, whole turns apart.
template< class D >
[[nodiscard]] D across_wrap( const D& v, double reference )
{
    const double turns = std::round( ( v.v - reference ) / ( 2.0 * std::numbers::pi ) );
    return v - 2.0 * std::numbers::pi * turns;
}

// Each component of a meeting's rows: its name, its value in duals of the two sides ( 0 to 7 the arc's before, 8 to 15
// the arc's after), its tolerance.
struct MeetingValue
{
    std::string_view component;
    D16 value;
    double tolerance{ 1.0 };
};

// Spec 0032 section 7.2: the later side less the earlier, in Cartesian or equinoctial elements, then the mass and the
// epoch.
[[nodiscard]] inline std::vector< MeetingValue > meeting_values(
    const MeetingSetup& s, const dynamics::FlightEnd& a, const dynamics::FlightEnd& b )
{
    Vec6< D16 > xa;
    Vec6< D16 > xb;
    for ( int r = 0; r < 6; ++r )
    {
        xa[r] = D16::variable( a.x[r], static_cast< std::size_t >( r ) );
        xb[r] = D16::variable( b.x[r], 8 + static_cast< std::size_t >( r ) );
    }
    const MatchingDescription& m = s.matching;
    std::vector< MeetingValue > out;
    if ( m.elements == MatchElements::Cartesian )
    {
        constexpr std::array< std::string_view, 6 > names{ "x", "y", "z", "vx", "vy", "vz" };
        for ( int r = 0; r < 6; ++r )
        {
            out.push_back(
                MeetingValue{ .component = names[static_cast< std::size_t >( r )],
                              .value = xb[r] - xa[r],
                              .tolerance = r < 3 ? m.position.value_or( 1.0 ) : m.velocity.value_or( 1.0 ) } );
        }
    }
    else
    {
        const auto ea = dynamics::equinoctial( xa, s.gm );
        const auto eb = dynamics::equinoctial( xb, s.gm );
        const double tol = m.tolerance.value_or( 1.0 );
        // p relative to the larger of the two: its partials continuous where they are equal.
        const D16 larger = eb.p.v >= ea.p.v ? eb.p : ea.p;
        out.push_back( MeetingValue{ .component = "p", .value = ( eb.p - ea.p ) / larger, .tolerance = tol } );
        out.push_back( MeetingValue{ .component = "f", .value = eb.f - ea.f, .tolerance = tol } );
        out.push_back( MeetingValue{ .component = "g", .value = eb.g - ea.g, .tolerance = tol } );
        out.push_back( MeetingValue{ .component = "h", .value = eb.h - ea.h, .tolerance = tol } );
        out.push_back( MeetingValue{ .component = "k", .value = eb.k - ea.k, .tolerance = tol } );
        out.push_back( MeetingValue{ .component = "L", .value = across_wrap( eb.L - ea.L, 0.0 ), .tolerance = tol } );
    }
    out.push_back(
        MeetingValue{ .component = "mass",
                      .value = D16::variable( b.mass, 14 ) - D16::variable( a.mass, 6 ),
                      .tolerance = m.mass } );
    out.push_back(
        MeetingValue{ .component = "epoch",
                      .value = ( b.epoch - a.epoch ).to_seconds() + D16::variable( 0.0, 15 ) - D16::variable( 0.0, 7 ),
                      .tolerance = m.epoch } );
    return out;
}

[[nodiscard]] inline std::vector< ProblemRow > meeting_rows(
    const MeetingSetup& s, const dynamics::FlightEnd& a, const dynamics::EndPartials& pa, const dynamics::FlightEnd& b,
    const dynamics::EndPartials& pb )
{
    std::vector< ProblemRow > out;
    for ( const MeetingValue& v : meeting_values( s, a, b ) )
    {
        ProblemRow row{ .name = std::format( "{}.{}", s.name, v.component ),
                        .value = v.value.v,
                        .lower = 0.0,
                        .upper = 0.0,
                        .tolerance = v.tolerance };
        std::array< double, 16 > g{};
        for ( std::size_t i = 0; i < 16; ++i )
        {
            g[i] = v.value.d[i];
        }
        Chained chained;
        chained.add( std::span{ g }.first< 8 >(), pa );
        chained.add( std::span{ g }.last< 8 >(), pb );
        chained.into( row.columns, row.partials );
        out.push_back( std::move( row ) );
    }
    return out;
}

// A dynamics' model built for named axes or a mean, and the chains of its universe's two bodies' axes (section 10.3,
// resolved with it).
struct GatheredModel
{
    std::string dynamics;
    std::shared_ptr< const dynamics::Model > model;
    dynamics::detail::flight_impl::RotatingChains chains;
};

// What the setup gathers: the problem's trajectory and universe, the models for named axes, and where the solve's
// flights keep theirs (none: the setup builds its own).
struct Gather
{
    const dynamics::TrajectoryDescription* t{ nullptr };
    const dynamics::UniverseDescription* universe{ nullptr };
    std::vector< GatheredModel >* models{ nullptr };
    std::shared_ptr< dynamics::FlightModels > kept;
};

// The model of the dynamics the arc k's points take (flight_model's, built once per dynamics, or the flights' own),
// with its chains.
[[nodiscard]] inline std::expected< GatheredModel, Error > model_of( Gather& g, std::size_t k )
{
    namespace fl = dynamics::detail::flight_impl;
    const std::string& by = dynamics::detail::trajectory_impl::flight_dynamics( *g.t, k )->name; // checked
    auto found = std::ranges::find( *g.models, by, &GatheredModel::dynamics );
    if ( found == g.models->end() )
    {
        const auto plan = dynamics::arc_plan( *g.t );
        const double mass = plan ? fl::state_at( *g.t, plan->states.front() ).mass.value : 1.0;
        if ( g.kept )
        {
            auto own = dynamics::kept_model( *g.universe, *g.t, by, mass, g.kept );
            if ( !own )
            {
                return std::unexpected{ own.error() };
            }
            g.models->push_back(
                GatheredModel{ .dynamics = by,
                               .model = std::shared_ptr< const dynamics::Model >( *own, &( *own )->model ),
                               .chains = ( *own )->chains } );
            return g.models->back();
        }
        auto m = fl::flown_model( *g.universe, *g.t, by, mass, false );
        if ( !m )
        {
            return std::unexpected{ m.error() };
        }
        g.models->push_back(
            GatheredModel{ .dynamics = by,
                           .model = std::make_shared< const dynamics::Model >( std::move( m->model ) ),
                           .chains = std::move( m->chains ) } );
        found = std::prev( g.models->end() );
    }
    return *found;
}

// A function's point: its arc and end, the function's setup in the point's dynamics (section 10.5: its body's gm, its
// axes, a station's look, its body's chain about the centre), and for a mean the dynamics' model and its mass
// parameter.
[[nodiscard]] inline std::expected< PointSetup, Error > point_setup(
    Gather& g, PointFunction f, const std::optional< config::Ref< dynamics::UniverseBody > >& body,
    const std::optional< config::Ref< dynamics::UniverseStation > >& station,
    const std::optional< config::Ref< dynamics::UniverseAxes > >& axes, bool mean, const ArcPoint& at,
    const std::string& path )
{
    namespace tr = dynamics::detail::trajectory_impl;
    const auto control = at.end == ArcEnd::State ? problem_impl::control_place( *g.t, at.arc.name ) : std::nullopt;
    const std::size_t k =
        control ? control->arc : problem_impl::arc_index( *g.t, at.arc.name ).value_or( 0 ); // checked
    const dynamics::UniverseDynamics* d = tr::named( g.universe->dynamics, tr::flight_dynamics( *g.t, k )->name );
    const std::string center = d != nullptr ? d->center.name : std::string{};
    std::optional< GatheredModel > gathered;
    const auto model_for = [&]() -> std::expected< dynamics::detail::flight_impl::FunctionModel, Error >
    {
        if ( !gathered )
        {
            auto m = model_of( g, k );
            if ( !m )
            {
                return std::unexpected{ m.error() };
            }
            gathered = std::move( *m );
        }
        return dynamics::detail::flight_impl::FunctionModel{ .model = gathered->model.get(),
                                                             .owner = gathered->model,
                                                             .chains = &gathered->chains };
    };
    auto set = dynamics::function_setup( *g.universe, center, f, body, station, axes, path, model_for );
    if ( !set )
    {
        return std::unexpected{ set.error() };
    }
    PointSetup out{};
    static_cast< dynamics::FunctionSetup& >( out ) = std::move( *set );
    out.path = path;
    out.arc = k;
    out.end = control ? ArcEnd::Start : at.end;
    out.meeting = control ? control->meeting : std::nullopt;
    out.mean = mean;
    if ( mean )
    {
        auto m = model_for();
        if ( !m )
        {
            return std::unexpected{ m.error() };
        }
        out.mass = m->model->parameter_index( "mass" );
        out.model = std::static_pointer_cast< const dynamics::Model >( m->owner );
    }
    return out;
}

// What waits for a use: a mean over an arc (section 7.6: the mean's flight at every place and every sample).
inline void refusals( const ProblemDescription& p, std::vector< Error >& out )
{
    for ( const ConstraintDescription& c : p.constraints )
    {
        if ( c.over && c.mean )
        {
            out.push_back( error(
                std::format( "constraints.{}.mean", c.name ),
                "a mean over an arc comes with a use: state it at the arc's ends (spec 0032 section 7.6)" ) );
        }
    }
}

[[nodiscard]] inline std::expected< ConstraintSetup, Error > constraint_setup(
    Gather& g, const ConstraintDescription& c )
{
    const std::string path = std::format( "constraints.{}", c.name );
    const ArcPoint at =
        c.over ? ArcPoint{ .arc = { c.over->name }, .end = ArcEnd::Start } : c.at.value_or( ArcPoint{} );
    auto point = point_setup( g, c.function, c.body, c.station, c.axes, c.mean, at, path );
    if ( !point )
    {
        return std::unexpected{ point.error() };
    }
    const FunctionTraits ft = traits( c.function );
    ConstraintSetup out{ .name = path,
                         .point = std::move( *point ),
                         .lower = c.equal ? *c.equal : c.min.value_or( -std::numeric_limits< double >::infinity() ),
                         .upper = c.equal ? *c.equal : c.max.value_or( std::numeric_limits< double >::infinity() ),
                         .tolerance = c.tolerance.value_or( ft.tolerance ),
                         .over = c.over ? c.over->name : std::string{} };
    if ( const auto& since = c.since )
    {
        auto earlier = point_setup( g, c.function, c.body, c.station, c.axes, c.mean, *since, path );
        if ( !earlier )
        {
            return std::unexpected{ earlier.error() };
        }
        out.since = std::move( *earlier );
    }
    if ( ft.wraps )
    {
        // Across the wrap from the value it equals, from its range's middle, or from its one bound.
        if ( c.equal )
        {
            out.reference = c.equal;
        }
        else if ( c.min && c.max )
        {
            out.reference = 0.5 * ( *c.min + *c.max );
        }
        else
        {
            out.reference = c.min.value_or( c.max.value_or( 0.0 ) );
        }
    }
    return out;
}

// Each meeting of the plan with its matching: a `matches` entry at its boundary, else `matching`.
[[nodiscard]] inline std::expected< std::vector< MeetingSetup >, std::vector< Error > > meeting_setups(
    const ProblemDescription& p, const dynamics::TrajectoryDescription& t,
    const dynamics::UniverseDescription& universe )
{
    const auto plan = dynamics::arc_plan( t );
    if ( !plan )
    {
        return std::unexpected{ plan.error() };
    }
    std::vector< MeetingSetup > out;
    std::vector< Error > errors;
    const dynamics::Timeline timeline = dynamics::timeline_of( t );
    for ( const dynamics::Meeting& meeting : plan->meetings )
    {
        const std::size_t b = meeting.boundary;
        const dynamics::TimelineEntry* at = timeline.boundaries[b]; // a meeting's boundary has its entry
        MeetingSetup s{ .boundary = b,
                        .name = at != nullptr ? at->name : std::string{},
                        .matching = p.matching.value_or( MatchingDescription{} ) };
        for ( const MatchingDescription& m : p.matches )
        {
            if ( m.at && at != nullptr && m.at->name == at->name )
            {
                s.matching = m;
            }
        }
        // The centre's gm for the elements alone: a barycentre, the three-body models' centre, has none.
        if ( s.matching.elements == MatchElements::Equinoctial )
        {
            const auto* d = dynamics::detail::trajectory_impl::named(
                universe.dynamics, dynamics::detail::trajectory_impl::flight_dynamics( t, b )->name ); // checked
            const auto gm = dynamics::gm_of( universe, d->center.name, "matching" );
            if ( !gm )
            {
                errors.push_back( gm.error() );
                continue;
            }
            s.gm = *gm;
        }
        out.push_back( std::move( s ) );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return out;
}

inline constexpr double default_places = 8.0; // per revolution (section 7.6)
inline constexpr int sample_count = 16;       // the samples between two places: their sixteenths

// The revolutions of a state x about a body of gm in a time: the time over the Keplerian period (none on an open
// orbit, nor about a body without a gm).
[[nodiscard]] inline double revolutions( const Vec6d& x, double gm, double time )
{
    if ( gm <= 0.0 )
    {
        return 0.0;
    }
    const double r = x.head< 3 >().norm();
    const double v2 = x.tail< 3 >().squaredNorm();
    const double a = 1.0 / ( 2.0 / r - v2 / gm );
    return a > 0.0 && std::isfinite( a ) ? time / ( 2.0 * std::numbers::pi * std::sqrt( a * a * a / gm ) ) : 0.0;
}

// Section 7.6: an arc's places, n = max( 2, ceil( places x revolutions ) + 1 ) at the shares k / ( n - 1 ), the
// revolutions at its earlier boundary about its dynamics' centre (`centre_gm`) or about the function's body, whichever
// are more (section 9.4: an orbit about the Moon flown about the Earth, an Earth orbit's functions about the Moon).
[[nodiscard]] inline std::expected< std::vector< double >, Error > place_shares(
    const dynamics::FlownArc& arc, const PointSetup& p, double centre_gm, double per_revolution )
{
    const double time = std::abs( ( arc.end.epoch - arc.start.epoch ).to_seconds() );
    double turns = revolutions( arc.start.x, centre_gm, time );
    if ( p.about )
    {
        Vec6d x = arc.start.x;
        if ( auto moved = about_body( p, arc.start.epoch, 0.0, x ); !moved )
        {
            return std::unexpected{ moved.error() };
        }
        turns = std::max( turns, revolutions( x, p.gm, time ) );
    }
    const auto n = static_cast< std::size_t >( std::max( 2.0, std::ceil( per_revolution * turns ) + 1.0 ) );
    std::vector< double > out( n );
    for ( std::size_t k = 0; k < n; ++k )
    {
        out[k] = static_cast< double >( k ) / static_cast< double >( n - 1 );
    }
    return out;
}

// Each constraint over an arc counted its places from a flight of the trajectory as written (its values alone).
[[nodiscard]] inline std::vector< Error > count_places(
    const ProblemDescription& p, const dynamics::TrajectoryDescription& t,
    const dynamics::UniverseDescription& universe, const std::shared_ptr< dynamics::FlightModels >& models,
    RowsSetup& s )
{
    if ( std::ranges::none_of( s.constraints, []( const ConstraintSetup& c ) { return !c.over.empty(); } ) )
    {
        return {};
    }
    const auto flight = dynamics::fly_trajectory( universe, t, { .threads = s.threads, .models = models } );
    if ( !flight )
    {
        std::vector< Error > out = flight.error();
        for ( Error& e : out )
        {
            e.message = "the places' count, a flight of the trajectory as written: " + e.message;
        }
        return out;
    }
    namespace tr = dynamics::detail::trajectory_impl;
    std::vector< Error > out;
    for ( std::size_t i = 0; i < s.constraints.size(); ++i )
    {
        ConstraintSetup& c = s.constraints[i];
        if ( c.over.empty() )
        {
            continue;
        }
        const dynamics::UniverseDynamics* d =
            tr::named( universe.dynamics, tr::flight_dynamics( t, c.point.arc )->name );
        const auto centre_gm =
            dynamics::gm_of( universe, d != nullptr ? d->center.name : std::string{}, c.name + ".over" );
        if ( !centre_gm )
        {
            out.push_back( centre_gm.error() );
            continue;
        }
        auto shares = place_shares(
            flight->arcs[c.point.arc], c.point, *centre_gm, p.constraints[i].places.value_or( default_places ) );
        if ( shares )
        {
            c.shares = std::move( *shares );
        }
        else
        {
            out.push_back( std::move( shares.error() ) );
        }
    }
    return out;
}

// A wrapping function's value taken across the wrap from its reference.
[[nodiscard]] inline double wrapped( double v, std::optional< double > reference )
{
    if ( !reference )
    {
        return v;
    }
    return v - 2.0 * std::numbers::pi * std::round( ( v - *reference ) / ( 2.0 * std::numbers::pi ) );
}

// The mass at an epoch of a flown arc for a function that reads it [kg]: the arc's on a coast, linear between its ends
// under an engine on throughout. Where the engine goes on and off inside the arc the flight keeps the ends' alone: an
// error.
[[nodiscard]] inline std::expected< double, Error > mass_at(
    const ConstraintSetup& c, const dynamics::FlownArc& arc,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t )
{
    if ( c.point.function != PointFunction::Mass )
    {
        return 0.0;
    }
    const double used = arc.start.mass - arc.end.mass;
    if ( used == 0.0 )
    {
        return arc.start.mass;
    }
    const double span = ( arc.end.epoch - arc.start.epoch ).to_seconds();
    if ( arc.switches > 0 || std::abs( arc.on_time - span ) > 1e-6 * span )
    {
        return std::unexpected{ error(
            c.name, std::format(
                        "the mass at {}: its arc's engine goes on and off, and the flight keeps the mass at the "
                        "arc's ends alone",
                        t ) ) };
    }
    return arc.start.mass - used * ( t - arc.start.epoch ).to_seconds() / span;
}

// The function of a constraint at an epoch of an arc, on the flight's stored steps (spec 0037 section 3 too).
[[nodiscard]] inline std::expected< double, Error > sampled_at(
    const ConstraintSetup& c, const dynamics::FlownArc& arc,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t )
{
    for ( const auto& piece : arc.solution )
    {
        const bool forward = piece.forward();
        const auto& lo = forward ? piece.start : piece.end.t;
        const auto& hi = forward ? piece.end.t : piece.start;
        if ( t < lo || hi < t )
        {
            continue;
        }
        auto x = piece.state( t );
        if ( !x )
        {
            return std::unexpected{ error( c.name, std::format( "a sample at {}: {}", t, x.error().message ) ) };
        }
        if ( auto moved = about_body( c.point, t, 0.0, *x ); !moved )
        {
            return std::unexpected{ moved.error() };
        }
        const auto turn = dynamics::point_axes( c.point, t, 0.0 );
        if ( !turn )
        {
            return std::unexpected{ error(
                c.name, std::format( "the axes at {}: {}", t, time_frames::describe( turn.error() ) ) ) };
        }
        const auto mass = mass_at( c, arc, t );
        if ( !mass )
        {
            return std::unexpected{ mass.error() };
        }
        const double seconds = t.offset().to_seconds();
        const double v = dynamics::point_value(
            dynamics::point_data( c.point ), *x, *mass, seconds, turn->rows, turn->rate, turn->pair );
        if ( auto bound = hyperbola_at( c.name, c.point.function, t, v ); !bound )
        {
            return std::unexpected{ bound.error() };
        }
        return wrapped( v, c.reference );
    }
    return std::unexpected{ error( c.name, std::format( "no stored step holds {}", t ) ) };
}

// The function of a constraint over an arc at a share of the arc's time, on the flight's stored steps.
[[nodiscard]] inline std::expected< double, Error > sampled(
    const ConstraintSetup& c, const dynamics::FlownArc& arc, double share )
{
    const auto d = time_frames::Duration::nearest( share * ( arc.end.epoch - arc.start.epoch ).to_seconds() );
    if ( !d )
    {
        return std::unexpected{ error( c.name, "a sample's epoch is out of range" ) };
    }
    return sampled_at( c, arc, arc.start.epoch + *d );
}

// How far a value is beyond a constraint's range, in its tolerances (negative inside it).
[[nodiscard]] inline double excess_of( const ConstraintSetup& c, double v )
{
    return std::max( c.lower - v, v - c.upper ) / c.tolerance;
}

inline constexpr double refined_to = 1e-3; // s: the worst sample's share refined to this much of the arc's time

// The excess's largest between two shares that bracket it (the worst sample's neighbours), by golden-section search on
// the stored steps to `refined_to` of the arc's time; `at` the worst sample, kept where the search finds no more.
[[nodiscard]] inline std::expected< void, Error > refine_worst(
    const ConstraintSetup& c, const dynamics::FlownArc& arc, double lo, double hi, PlaceExcursion& at )
{
    const double span = std::abs( ( arc.end.epoch - arc.start.epoch ).to_seconds() );
    const double ratio = 0.5 * ( std::sqrt( 5.0 ) - 1.0 );
    const auto excess_at = [&]( double share ) -> std::expected< std::pair< double, double >, Error >
    {
        const auto v = sampled( c, arc, share );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        return std::pair{ *v, excess_of( c, *v ) };
    };
    double a = hi - ratio * ( hi - lo );
    double b = lo + ratio * ( hi - lo );
    auto fa = excess_at( a );
    auto fb = excess_at( b );
    while ( fa && fb && ( hi - lo ) * span > refined_to )
    {
        if ( fa->second >= fb->second )
        {
            hi = b;
            b = a;
            fb = fa;
            a = hi - ratio * ( hi - lo );
            fa = excess_at( a );
        }
        else
        {
            lo = a;
            a = b;
            fa = fb;
            b = lo + ratio * ( hi - lo );
            fb = excess_at( b );
        }
    }
    if ( !fa || !fb )
    {
        return std::unexpected{ fa ? fb.error() : fa.error() };
    }
    const bool left = fa->second >= fb->second;
    const auto& [value, excess] = left ? *fa : *fb;
    if ( excess > at.excess )
    {
        at.share = left ? a : b;
        at.value = value;
        at.excess = excess;
    }
    return {};
}

// The worst of a constraint (index i) over an arc between two of its places: the worst of their sixteenths, refined to
// the excess's largest between its neighbours (refine_worst), so that a place added there holds the dip itself.
[[nodiscard]] inline std::expected< PlaceExcursion, Error > worst_between(
    const ConstraintSetup& c, std::size_t i, const dynamics::FlownArc& arc, double from, double to )
{
    PlaceExcursion worst{ .constraint = i, .name = c.name, .excess = -std::numeric_limits< double >::infinity() };
    const auto share_of = [&]( int q )
    { return from + ( to - from ) * static_cast< double >( q ) / static_cast< double >( sample_count ); };
    int at = 0;
    for ( int q = 1; q < sample_count; ++q )
    {
        const double share = share_of( q );
        const auto v = sampled( c, arc, share );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        if ( const double excess = excess_of( c, *v ); excess > worst.excess )
        {
            worst.share = share;
            worst.value = *v;
            worst.excess = excess;
            at = q;
        }
    }
    if ( auto r = refine_worst( c, arc, share_of( at - 1 ), share_of( at + 1 ), worst ); !r )
    {
        return std::unexpected{ r.error() };
    }
    return worst;
}

} // namespace detail::rows_impl

// Section 7.6: the places a flight of the problem's trajectory is asked for (FlightSettings::places), each arc's shares
// from every constraint over it, ascending, once each.
[[nodiscard]] std::vector< dynamics::ArcPlaces > flight_places( const RowsSetup& s );

// What a problem's rows need (spec 0032 section 7.5), prepared once: the problem checked against its trajectory and
// universe (check_problem), what waits for a use refused (a mean over an arc), each function's point, its body's gm,
// its axes and for a mean its dynamics' model, each meeting's matching, each constraint over an arc its places
// (section 7.6: counted from a flight of the trajectory as written). With `models`, the models its flights keep there
// in place of its own. Every error by its address.
[[nodiscard]] std::expected< RowsSetup, std::vector< Error > > rows_setup(
    const ProblemDescription& p, const dynamics::TrajectoryDescription& t,
    const dynamics::UniverseDescription& universe, const std::shared_ptr< dynamics::FlightModels >& models = nullptr );

namespace detail::rows_impl
{

// A function's value at a flight's end and its gradient by ( x, mass, epoch ) (a mean's where partials are asked).
[[nodiscard]] inline std::expected< D8, Error > end_dual(
    const PointSetup& p, const dynamics::FlightEnd& end, const dynamics::EndPartials& rows, unsigned threads )
{
    return p.mean ? mean_dual( p, end, !rows.columns.empty(), threads ) : point_dual( p, end );
}

// A side of a change (section 12.7): a function's setup at its point, the flight's end there and its partials.
struct ChangeSide
{
    const PointSetup* point{ nullptr };
    const dynamics::FlightEnd* end{ nullptr };
    const dynamics::EndPartials* partials{ nullptr };
};

// Section 12.7: the function at `at` less the function at `since`, its partials the two sides' each through its own
// point's; an epoch's from the epochs' difference (their seconds from 2000 are 1e-7 s apart in a double), an angle's
// across the wrap from the reference.
[[nodiscard]] inline std::expected< void, Error > evaluate_change(
    const ChangeSide& at, const ChangeSide& since, std::optional< double > reference, unsigned threads,
    ProblemRow& row )
{
    const auto a = end_dual( *at.point, *at.end, *at.partials, threads );
    const auto b = end_dual( *since.point, *since.end, *since.partials, threads );
    if ( !a || !b )
    {
        return std::unexpected{ a ? b.error() : a.error() };
    }
    const double change =
        at.point->function == PointFunction::Epoch ? ( at.end->epoch - since.end->epoch ).to_seconds() : a->v - b->v;
    row.value = reference ? across_wrap( D8{ change }, *reference ).v : change;
    std::array< double, 8 > less = gradient( *b );
    std::ranges::transform( less, less.begin(), std::negate{} );
    Chained chained;
    chained.add( gradient( *a ), *at.partials );
    chained.add( less, *since.partials );
    chained.into( row.columns, row.partials );
    return {};
}

// A function's value and partials at a flight's end and its rows by the variables (none: a flight without partials).
[[nodiscard]] inline std::expected< void, Error > evaluate(
    const PointSetup& p, const dynamics::FlightEnd& end, const dynamics::EndPartials& rows,
    std::optional< double > reference, unsigned threads, double& value, std::vector< std::size_t >& columns,
    std::vector< double >& partials )
{
    auto v = end_dual( p, end, rows, threads );
    if ( !v )
    {
        return std::unexpected{ v.error() };
    }
    const D8 w = reference ? across_wrap( *v, *reference ) : *v;
    value = w.v;
    Chained chained;
    chained.add( gradient( w ), rows );
    chained.into( columns, partials );
    return {};
}

// A constraint over an arc's rows (section 7.6), constraints.NAME[k] at its k-th place from the arc's start: each the
// function at the flight's place of its share, from the places asked of it (`asked`, flight_places').
[[nodiscard]] inline std::expected< void, Error > place_rows(
    const ConstraintSetup& c, const dynamics::FlownArc& arc, const std::vector< dynamics::ArcPlaces >& asked,
    unsigned threads, std::vector< ProblemRow >& out )
{
    static const dynamics::EndPartials none{};
    const auto places = std::ranges::find( asked, c.over, &dynamics::ArcPlaces::arc );
    if ( places == asked.end() || arc.places.size() != places->shares.size() )
    {
        return std::unexpected{ error(
            c.name, std::format(
                        "the flight has {} places on {}, the setup {}: fly it with flight_places( setup )",
                        arc.places.size(), c.over, places == asked.end() ? 0 : places->shares.size() ) ) };
    }
    for ( std::size_t k = 0; k < c.shares.size(); ++k )
    {
        const auto at = std::ranges::lower_bound( places->shares, c.shares[k] );
        const auto i = static_cast< std::size_t >( at - places->shares.begin() ); // flight_places holds every share
        ProblemRow row{
            .name = std::format( "{}[{}]", c.name, k ), .lower = c.lower, .upper = c.upper, .tolerance = c.tolerance
        };
        const dynamics::EndPartials& partials = arc.place_partials.empty() ? none : arc.place_partials[i];
        if ( auto r = evaluate(
                 c.point, arc.places[i], partials, c.reference, threads, row.value, row.columns, row.partials );
             !r )
        {
            return std::unexpected{ r.error() };
        }
        out.push_back( std::move( row ) );
    }
    return {};
}

} // namespace detail::rows_impl

// The rows at a flight of the problem's trajectory (fly_trajectory with flight_places( setup ); with its partials, each
// row's by the variables): the objective's function at its point, each constraint's at its point or at its places
// along its arc (spec 0032 sections 7.4, 7.6: osculating, an angle across the wrap from its reference), each meeting's
// rows (section 7.2: the arc after's start less the arc before's end, each with its tolerance).
[[nodiscard]] std::expected< ProblemRows, Error > problem_rows(
    const RowsSetup& s, const dynamics::TrajectoryFlight& flight );

// Section 7.6: each constraint over an arc between its places, on the flight's stored steps (FlightSettings::
// keep_solutions): every interval sampled at its sixteenths, the worst sample proposed where it is beyond the range by
// more than the tolerance; the largest excess sampled in any case.
[[nodiscard]] std::expected< PlaceExcursions, Error > place_excursions(
    const RowsSetup& s, const dynamics::TrajectoryFlight& flight );

// Section 7.6: the setup with a place added at each proposed excursion's share; a new problem, its rows more.
[[nodiscard]] RowsSetup refine_places( RowsSetup s, const PlaceExcursions& e );

} // namespace lunorbit::problem
