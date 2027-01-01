// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Parameters at the propagator boundary (spec 0007 increment 3; ADR-0006 items 1 and 3), tier H.
//
// An arc on a model carries local columns for its own inputs only: x0 (6), the model's parameters p (K) and, with
// epoch partials, the initial-epoch offset (1), in Static storage of the smallest fitting capacity. Its local
// derivative is eq. (5),
//
//   L( t ) = d x( t ) / d( x0, p, t0 ) = [ Phi | Psi | chi ],
//
// and a state with the inputs' global columns is eq. (6): x( t ).d = L( t ) [ x0.d ; p.d ; t0.d ]. Global
// columns never enter the integrator.
//
//   lunorbit::ad::Variables vars;
//   const auto x0 = vars.add( "x0", x0_value );
//   vars.add( "moon_scale", 1.0 );                                  // a model parameter, by name
//   const auto p = dyn::parameter_values( model, vars ).value();
//   const auto arc = dyn::propagate_boundary( model, t0, x0, p, t1 ).value();
//   const Vec6d dx_dmoon = vars.at( arc.state( t1 ).value(), "moon_scale" ).value();
//
// The integrator is DOP853 with Options, or Stormer-Cowell with StormerCowellSettings (spec 0013 increment 2b):
//
//   const auto arc = dyn::propagate_boundary( model, t0, x0, p, t1, dyn::StormerCowellSettings{ .step = 20.0 } );
//
// With a seven-component x0 the mass is the state's seventh component (spec 0026 (2)): the terms with a mass act on
// it, it flows at `flow` [kg/s] (a constant test flow until track B's thrust terms), and the arc carries 7 + K local
// columns. Such an arc is DOP853's; Stormer-Cowell integrates r'' = a and refuses it.
//
//   const auto x0 = vars.add( "x0", x0_value );                     // Vec< Dual, 7 >: position, velocity, mass
//   const auto arc = dyn::propagate_boundary( model, t0, x0, p, t1, {}, -1e-4 ).value();
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/events.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/stormer_cowell.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/derivative_storage.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/math/jacobian.hpp"
#include "lunorbit/math/vector_dual.hpp"
#include "lunorbit/time_frames/epoch.hpp"

namespace lunorbit::dynamics
{

// Largest number of model parameters an arc carries as local columns.
inline constexpr std::size_t max_arc_parameters = 16;

// The local derivatives of an arc of S state components at a fixed epoch, eq. (5): S = 6, or 7 with the mass
// (spec 0026 (2)).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
template< int S >
struct StateDerivatives
{
    Vec< double, S > x{ Vec< double, S >::Zero() };
    Mat< double, S, S > phi{ Mat< double, S, S >::Zero() }; // d x / d x0
    Eigen::Matrix< double, S, Eigen::Dynamic > psi{};       // d x / d p, one column per parameter
    Vec< double, S > chi{ Vec< double, S >::Zero() };       // d x / d t0 (zero without epoch partials)
    Eigen::Matrix< double, S, Eigen::Dynamic > all{};       // [ phi | psi | chi ] (chi only with epoch partials)
};
// NOLINTEND(readability-redundant-member-init)

using LocalDerivatives = StateDerivatives< 6 >;

// The local columns of an arc in Static storage of capacity C >= S + K (+ 1); unused columns stay zero. Static
// arithmetic is about 3 times faster than Bounded for the same columns (spec 0007, results of increment 3). The
// trajectory is DOP853's, or Stormer-Cowell's with Multistep (spec 0013), which has six components only.
template< std::size_t C, bool Epoch, bool Multistep = false, int S = 6 >
struct LocalRun
{
    static_assert( S == 6 || ( S == 7 && !Multistep ) );
    using Local = math::Dual< double, math::Static< C > >;
    using Offset = std::conditional_t< Epoch, Local, double >;
    using Path = std::conditional_t<
        Multistep, StormerCowellTrajectory< Local, 6, time_frames::TimeScale::TDB, Offset >,
        Trajectory< Local, S, time_frames::TimeScale::TDB, Offset > >;
    static constexpr bool multistep = Multistep;

    std::vector< Local > p; // parameter values with local columns S .. S + K - 1
    Path trajectory;
};

namespace detail::model_boundary_impl
{

// What the arc needs from either trajectory: steps, evaluations and the initial-epoch offset.
template< class T, int N, class Dt >
[[nodiscard]] std::int64_t path_steps( const Trajectory< T, N, time_frames::TimeScale::TDB, Dt >& t ) noexcept
{
    return t.end.accepted;
}

template< class T, class Dt >
[[nodiscard]] std::int64_t path_steps(
    const StormerCowellTrajectory< T, 6, time_frames::TimeScale::TDB, Dt >& t ) noexcept
{
    return t.total_steps();
}

template< class T, int N, class Dt >
[[nodiscard]] std::int64_t path_evaluations( const Trajectory< T, N, time_frames::TimeScale::TDB, Dt >& t ) noexcept
{
    return t.end.evaluations;
}

template< class T, class Dt >
[[nodiscard]] std::int64_t path_evaluations(
    const StormerCowellTrajectory< T, 6, time_frames::TimeScale::TDB, Dt >& t ) noexcept
{
    return t.evaluations;
}

template< class T, int N, class Dt >
[[nodiscard]] const Dt& path_delta0( const Trajectory< T, N, time_frames::TimeScale::TDB, Dt >& t ) noexcept
{
    return t.end.delta0;
}

template< class T, class Dt >
[[nodiscard]] const Dt& path_delta0(
    const StormerCowellTrajectory< T, 6, time_frames::TimeScale::TDB, Dt >& t ) noexcept
{
    return t.delta0;
}

} // namespace detail::model_boundary_impl

// The capacities an arc chooses from: the smallest that holds S + K (+ 1) columns.
inline constexpr std::array< std::size_t, 4 > local_capacities{ 8, 12, 16, 24 };
static_assert( local_capacities.back() >= 7 + max_arc_parameters + 1 );

namespace detail::model_boundary_impl
{

// The runs of an arc: DOP853 or Stormer-Cowell in each capacity for six components, DOP853 for seven.
template< bool Epoch, int S >
struct Runs
{
    using type = std::variant<
        LocalRun< local_capacities[0], Epoch >, LocalRun< local_capacities[1], Epoch >,
        LocalRun< local_capacities[2], Epoch >, LocalRun< local_capacities[3], Epoch >,
        LocalRun< local_capacities[0], Epoch, true >, LocalRun< local_capacities[1], Epoch, true >,
        LocalRun< local_capacities[2], Epoch, true >, LocalRun< local_capacities[3], Epoch, true > >;
};

template< bool Epoch >
struct Runs< Epoch, 7 >
{
    using type = std::variant<
        LocalRun< local_capacities[0], Epoch, false, 7 >, LocalRun< local_capacities[1], Epoch, false, 7 >,
        LocalRun< local_capacities[2], Epoch, false, 7 >, LocalRun< local_capacities[3], Epoch, false, 7 > >;
};

// The model's dynamics for S state components: x = ( r, v ), or x = ( r, v, m ) with the mass flowing at `flow`
// (spec 0026 (2)); `offset` an epoch run's initial-epoch offset.
template< int S, class Tp >
[[nodiscard]] auto arc_dynamics(
    const Model& model, std::span< const Tp > p, double flow,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& start, const Tp& offset = Tp{} )
{
    static_assert( S == 6 || S == 7 );
    if constexpr ( S == 6 )
    {
        // Spec 0027 (3): with a thrust term the mass is a line in time from the arc's start, which moves with the
        // start's epoch offset (revision 4).
        auto f = model.dynamics( p );
        if ( f )
        {
            f->mass_start = start;
            f->mass_offset = offset;
            f->mass_in_time = true;
        }
        return f;
    }
    else
    {
        auto f = model.mass_dynamics( p );
        if ( f )
        {
            f->flow = flow;
        }
        return f;
    }
}

} // namespace detail::model_boundary_impl

// An arc on a model with local columns for x0 (S = 6 components, or 7 with the mass, spec 0026 (2)), the model's
// parameters and, with Epoch, the initial epoch.
template< math::DerivativePolicy G, bool Epoch, int S = 6 >
struct ModelArc
{
    static_assert( S == 6 || S == 7 );
    using Global = math::Dual< double, G >;
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;
    using Run = detail::model_boundary_impl::Runs< Epoch, S >::type;
    static constexpr int components = S;

    const Model* model{ nullptr }; // must outlive the arc
    std::vector< double > p_value; // the parameter values
    Run run;
    Eigen::MatrixXd inputs; // rows: x0 (S), p (K), t0 (with Epoch); columns: the inputs' global columns
    double flow{ 0.0 };     // spec 0026 (2): the mass's rate [kg/s] for S = 7
    // The arc's start (spec 0027 (3): the mass under thrust is a line in time from it).
    Tdb start{}; // NOLINT(readability-redundant-member-init): designated initialisers omit it

    [[nodiscard]] std::size_t local_columns() const noexcept
    {
        return static_cast< std::size_t >( S ) + p_value.size() + ( Epoch ? 1 : 0 );
    }

    // Accepted steps of the propagation; for Stormer-Cowell, its steps and the DOP853 steps of the start and the
    // end piece.
    [[nodiscard]] std::int64_t accepted() const
    {
        return std::visit(
            []( const auto& r ) { return detail::model_boundary_impl::path_steps( r.trajectory ); }, run );
    }

    // Evaluations of the dynamics.
    [[nodiscard]] std::int64_t evaluations() const
    {
        return std::visit(
            []( const auto& r ) { return detail::model_boundary_impl::path_evaluations( r.trajectory ); }, run );
    }

    // True for a Stormer-Cowell arc.
    [[nodiscard]] bool stormer_cowell() const
    {
        return std::visit( []< class R >( const R& /*r*/ ) { return R::multistep; }, run );
    }

    // x, Phi, Psi and chi at the fixed epoch t (t0 <= t <= the arc end).
    [[nodiscard]] std::expected< StateDerivatives< S >, Error > local( const Tdb& t ) const
    {
        return std::visit( [&]( const auto& r ) { return local( r, t ); }, run );
    }

    // The state at the fixed epoch t with the inputs' global columns, eq. (6).
    [[nodiscard]] std::expected< Vec< Global, S >, Error > state( const Tdb& t ) const
    {
        const auto l = local( t );
        if ( !l )
        {
            return std::unexpected{ l.error() };
        }
        using Vector = math::VectorDual< double, S, G >;
        typename Vector::Jacobian d = l->all * inputs;
        return math::to_elements( Vector{ l->x, std::move( d ) } );
    }

private:
    template< std::size_t C, bool M >
    [[nodiscard]] std::expected< StateDerivatives< S >, Error > local(
        const LocalRun< C, Epoch, M, S >& r, const Tdb& t ) const
    {
        auto x = r.trajectory.state( t ); // at t + delta0
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        if constexpr ( Epoch )
        {
            const auto g = detail::model_boundary_impl::arc_dynamics< S >(
                *model, std::span< const double >{ p_value }, flow, start ); // on value parts
            if ( !g )
            {
                return std::unexpected{ g.error() };
            }
            const auto& delta0 = detail::model_boundary_impl::path_delta0( r.trajectory );
            const auto fixed = at_exact_epoch( *g, t, delta0, *x ); // spec 0004 (8b)
            if ( !fixed )
            {
                return std::unexpected{ Error{ .component = "dynamics.boundary",
                                               .message = std::string{ describe( fixed.error() ) } } };
            }
            x = *fixed;
        }
        const auto n = static_cast< Eigen::Index >( local_columns() );
        const auto k = static_cast< Eigen::Index >( p_value.size() );
        StateDerivatives< S > out{ .x = math::values( *x ) };
        out.all = math::jacobian( *x ).leftCols( n );
        out.phi = out.all.template leftCols< S >();
        out.psi = out.all.middleCols( S, k );
        if constexpr ( Epoch )
        {
            out.chi = out.all.col( S + k );
        }
        return out;
    }
};

// The step of the rule for Stormer-Cowell of order 8, 10 or 12 on this model from x0 (spec 0013, "The step rule"):
//   h = min( A_k / n_p, 2 pi / ( S_k n_p n_max ) ),
// with n_p = sqrt( mu / r_p^3 ) from the osculating orbit about the centre and n_max the degree of the centre's field,
// rounded down to a divisor of 3600 s. In the study's LEO orbits (near-circular and 350 x 1500 km, 7 days) it keeps
// the error within a few millimetres, for J2 and for a 70 x 70 field.
[[nodiscard]] inline std::expected< double, Error > stormer_cowell_step(
    const Model& model, const Vec6d& x0, int order = 10 );

namespace detail::model_boundary_impl
{

template< math::DerivativePolicy G >
void put_row( Eigen::MatrixXd& m, Eigen::Index row, const math::Dual< double, G >& u )
{
    for ( std::size_t c = 0; c < u.columns(); ++c )
    {
        m( row, static_cast< Eigen::Index >( c ) ) = u.d[c];
    }
}

// The constants of the step rule for an order (spec 0013, "The step rule"): the largest h n_p without a high-degree
// field, and the steps per period of the field's highest degree at perigee.
struct StepRule
{
    double h_n{ 0.0 };
    double steps_per_field_period{ 0.0 };
};

[[nodiscard]] constexpr std::optional< StepRule > step_rule( int order ) noexcept
{
    switch ( order )
    {
    case 8:
        return StepRule{ .h_n = 0.04, .steps_per_field_period = 8.0 };
    case 10:
        return StepRule{ .h_n = 0.055, .steps_per_field_period = 6.5 };
    case 12:
        return StepRule{ .h_n = 0.054, .steps_per_field_period = 8.0 };
    default:
        return std::nullopt;
    }
}

// The highest degree of the centre's field: the spherical harmonics' degree, 2 for J2, 1 for a point mass.
inline int field_degree( const ModelDescription& d )
{
    int degree = 1;
    for ( const auto& force : d.dynamics.forces )
    {
        if ( const auto* sh = std::get_if< SphericalHarmonics >( &force ) )
        {
            degree = std::max( degree, static_cast< int >( sh->degree ) );
        }
        else if ( std::holds_alternative< ZonalJ2 >( force ) )
        {
            degree = std::max( degree, 2 );
        }
    }
    return degree;
}

// The largest divisor of 3600 s not above h (h >= 1 s), so that the grid meets every whole hour; h below 1 s as is.
[[nodiscard]] inline double round_step( double h ) noexcept
{
    if ( h < 1.0 )
    {
        return h;
    }
    double best = 1.0;
    for ( int d = 1; d <= 3600; ++d )
    {
        if ( 3600 % d == 0 && static_cast< double >( d ) <= h )
        {
            best = static_cast< double >( d );
        }
    }
    return best;
}

// The integrator of an arc: DOP853 (Options) or Stormer-Cowell (StormerCowellSettings).
template< class I >
concept ArcIntegrator = std::same_as< I, Options > || std::same_as< I, StormerCowellSettings >;

// The settings with the step of the rule when a Stormer-Cowell step is 0.
template< class I >
std::expected< I, Error > with_step( const Model& model, const Vec6d& x0, const I& integrator )
{
    I settings = integrator;
    if constexpr ( std::same_as< I, StormerCowellSettings > )
    {
        if ( settings.step == 0.0 )
        {
            const auto h = stormer_cowell_step( model, x0, settings.order );
            if ( !h )
            {
                return std::unexpected{ h.error() };
            }
            settings.step = *h;
        }
    }
    return settings;
}

template< class F, class T, int N, class Dt >
auto integrate_path(
    const F& f, const Options& o, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0, const Vec< T, N >& x0,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const Dt& offset )
{
    const Dop853Settings settings{
        .rtol = o.rtol, .atol = o.atol, .h_max = o.h_max, .h_initial = o.h_initial, .max_steps = o.max_steps
    };
    return dynamics::propagate( f, settings, t0, x0, t1, offset, o.reserve );
}

template< class F, class T, class Dt >
auto integrate_path(
    const F& f, const StormerCowellSettings& settings, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const Vec< T, 6 >& x0, const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const Dt& offset )
{
    return propagate_stormer_cowell( f, settings, t0, x0, t1, offset );
}

template< bool Epoch, math::DerivativePolicy G, ArcIntegrator I, int S >
    requires( S == 6 || std::same_as< I, Options > )
std::expected< ModelArc< G, Epoch, S >, Error > propagate_arc(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const math::Dual< double, G >& t0_offset, const Vec< math::Dual< double, G >, S >& x0,
    std::span< const math::Dual< double, G > > p, const time_frames::Epoch< time_frames::TimeScale::TDB >& t1,
    const I& integrator, double flow )
{
    using Arc = ModelArc< G, Epoch, S >;
    const std::size_t k = p.size();
    if ( k != model.parameters().size() )
    {
        return std::unexpected{ Error{
            .component = "dynamics.boundary",
            .message = std::format( "{} parameter values for {} parameters", k, model.parameters().size() ) } };
    }
    if ( k > max_arc_parameters )
    {
        return std::unexpected{ Error{
            .component = "dynamics.boundary",
            .message = std::format( "{} parameters, more than the {} an arc carries", k, max_arc_parameters ) } };
    }
    Arc arc{ .model = &model, .p_value = {}, .run = {}, .inputs = {}, .flow = flow, .start = t0 };
    for ( std::size_t j = 0; j < k; ++j )
    {
        arc.p_value.push_back( p[j].v );
    }
    const std::size_t n = arc.local_columns();
    const Vec6d x0_value = math::values( x0 ).template head< 6 >();
    const auto resolved = with_step( model, x0_value, integrator );
    if ( !resolved )
    {
        return std::unexpected{ resolved.error() };
    }
    const I& settings = *resolved;
    // Propagates with Static< C > local columns into arc.run.
    const auto run = [&]< std::size_t C >() -> std::expected< void, Error >
    {
        using Run = LocalRun< C, Epoch, std::same_as< I, StormerCowellSettings >, S >;
        using Local = Run::Local;
        constexpr auto s = static_cast< std::size_t >( S );
        Run r{};
        for ( std::size_t j = 0; j < k; ++j )
        {
            r.p.push_back( Local::variable( p[j].v, s + j ) );
        }
        const auto offset = [&]() -> Run::Offset
        {
            if constexpr ( Epoch )
            {
                return Local::variable( 0.0, s + k );
            }
            else
            {
                return 0.0;
            }
        }();
        const auto f = arc_dynamics< S >( model, std::span< const Local >{ r.p }, flow, t0, Local{ offset } );
        if ( !f )
        {
            return std::unexpected{ f.error() };
        }
        auto trajectory = integrate_path( *f, settings, t0, math::seed< Local >( math::values( x0 ) ), t1, offset );
        if ( !trajectory )
        {
            return std::unexpected{ trajectory.error() };
        }
        r.trajectory = std::move( *trajectory );
        arc.run = std::move( r );
        return {};
    };
    std::expected< void, Error > done{};
    if ( n <= local_capacities[0] )
    {
        done = run.template operator()< local_capacities[0] >();
    }
    else if ( n <= local_capacities[1] )
    {
        done = run.template operator()< local_capacities[1] >();
    }
    else if ( n <= local_capacities[2] )
    {
        done = run.template operator()< local_capacities[2] >();
    }
    else
    {
        done = run.template operator()< local_capacities[3] >();
    }
    if ( !done )
    {
        return std::unexpected{ done.error() };
    }

    // The global derivative rows of the inputs; missing columns are zero.
    std::size_t width = Epoch ? t0_offset.columns() : 0;
    for ( int i = 0; i < S; ++i )
    {
        width = std::max( width, x0[i].columns() );
    }
    for ( const auto& v : p )
    {
        width = std::max( width, v.columns() );
    }
    arc.inputs = Eigen::MatrixXd::Zero( static_cast< Eigen::Index >( n ), static_cast< Eigen::Index >( width ) );
    for ( int i = 0; i < S; ++i )
    {
        put_row( arc.inputs, i, x0[i] );
    }
    for ( std::size_t j = 0; j < k; ++j )
    {
        put_row( arc.inputs, static_cast< Eigen::Index >( S ) + static_cast< Eigen::Index >( j ), p[j] );
    }
    if constexpr ( Epoch )
    {
        put_row( arc.inputs, static_cast< Eigen::Index >( S ) + static_cast< Eigen::Index >( k ), t0_offset );
    }
    return arc;
}

// Spec 0026 (2): Stormer-Cowell integrates r'' = a; a seven-component arc (the mass as state) is DOP853's.
[[nodiscard]] inline Error mass_state_on_stormer_cowell()
{
    return Error{ .component = "dynamics.boundary",
                  .message = "Stormer-Cowell integrates the position and the velocity (r'' = a): an arc with the mass "
                             "as the state's seventh component needs DOP853" };
}

// propagate_arc, or the error of a seven-component arc on Stormer-Cowell.
template< bool Epoch, math::DerivativePolicy G, ArcIntegrator I, int S >
std::expected< ModelArc< G, Epoch, S >, Error > propagate(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const math::Dual< double, G >& t0_offset, const Vec< math::Dual< double, G >, S >& x0,
    std::span< const math::Dual< double, G > > p, const time_frames::Epoch< time_frames::TimeScale::TDB >& t1,
    const I& integrator, double flow = 0.0 )
{
    if constexpr ( S == 7 && std::same_as< I, StormerCowellSettings > )
    {
        return std::unexpected{ mass_state_on_stormer_cowell() };
    }
    else
    {
        return propagate_arc< Epoch >( model, t0, t0_offset, x0, p, t1, integrator, flow );
    }
}

} // namespace detail::model_boundary_impl

// Values of all model parameters in index order for propagate_boundary: the scalar variables of `vars` with a
// parameter's name, the nominal values (constants) for the others. A variable with a parameter's name that is
// not a scalar is an error.
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< std::vector< math::Dual< double, G > >, Error > parameter_values(
    const Model& model, const ad::Variables< G >& vars )
{
    std::vector< math::Dual< double, G > > out;
    const auto& parameters = model.description().parameters;
    for ( std::size_t k = 0; k < parameters.size(); ++k )
    {
        if ( !vars.contains( parameters[k].name ) )
        {
            out.emplace_back( model.parameters()[k] );
            continue;
        }
        auto v = vars.scalar( parameters[k].name );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        out.push_back( std::move( *v ) );
    }
    return out;
}

// Propagates x0 from t0 to t1 on the model with parameter values p (one per parameter, index order), carrying
// the local columns of x0 and p.
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< ModelArc< G, false >, Error > propagate_boundary(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const Vec< math::Dual< double, G >, 6 >& x0, std::type_identity_t< std::span< const math::Dual< double, G > > > p,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const Options& options = {} )
{
    return detail::model_boundary_impl::propagate< false >(
        model, t0, math::Dual< double, G >{ 0.0 }, x0, p, t1, options );
}

// Same, with Stormer-Cowell at a fixed step (spec 0013).
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< ModelArc< G, false >, Error > propagate_boundary(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const Vec< math::Dual< double, G >, 6 >& x0, std::type_identity_t< std::span< const math::Dual< double, G > > > p,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const StormerCowellSettings& settings )
{
    return detail::model_boundary_impl::propagate< false >(
        model, t0, math::Dual< double, G >{ 0.0 }, x0, p, t1, settings );
}

// Same, from t0 + t0_offset (value 0; its derivative carries the global columns of the initial epoch), with the
// local column of the epoch too (spec 0004 (8b)).
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< ModelArc< G, true >, Error > propagate_boundary(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const math::Dual< double, G >& t0_offset, const Vec< math::Dual< double, G >, 6 >& x0,
    std::type_identity_t< std::span< const math::Dual< double, G > > > p,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const Options& options = {} )
{
    return detail::model_boundary_impl::propagate< true >( model, t0, t0_offset, x0, p, t1, options );
}

// Same, with Stormer-Cowell at a fixed step (spec 0013).
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< ModelArc< G, true >, Error > propagate_boundary(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const math::Dual< double, G >& t0_offset, const Vec< math::Dual< double, G >, 6 >& x0,
    std::type_identity_t< std::span< const math::Dual< double, G > > > p,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const StormerCowellSettings& settings )
{
    return detail::model_boundary_impl::propagate< true >( model, t0, t0_offset, x0, p, t1, settings );
}

// Spec 0026 (2): x0 = ( r, v, m ), the mass as the state's seventh component, flowing at `flow` [kg/s] (a constant
// test flow until track B's thrust terms; 0: none); the arc carries 7 + K local columns. DOP853 only.
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< ModelArc< G, false, 7 >, Error > propagate_boundary(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const Vec< math::Dual< double, G >, 7 >& x0, std::type_identity_t< std::span< const math::Dual< double, G > > > p,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const Options& options = {}, double flow = 0.0 )
{
    return detail::model_boundary_impl::propagate< false >(
        model, t0, math::Dual< double, G >{ 0.0 }, x0, p, t1, options, flow );
}

// Same, from t0 + t0_offset with the local column of the epoch (spec 0004 (8b)).
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< ModelArc< G, true, 7 >, Error > propagate_boundary(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const math::Dual< double, G >& t0_offset, const Vec< math::Dual< double, G >, 7 >& x0,
    std::type_identity_t< std::span< const math::Dual< double, G > > > p,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const Options& options = {}, double flow = 0.0 )
{
    return detail::model_boundary_impl::propagate< true >( model, t0, t0_offset, x0, p, t1, options, flow );
}

// Stormer-Cowell integrates r'' = a: a seven-component arc on it is an error.
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< ModelArc< G, false, 7 >, Error > propagate_boundary(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const Vec< math::Dual< double, G >, 7 >& x0, std::type_identity_t< std::span< const math::Dual< double, G > > > p,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const StormerCowellSettings& settings )
{
    return detail::model_boundary_impl::propagate< false >(
        model, t0, math::Dual< double, G >{ 0.0 }, x0, p, t1, settings );
}

inline std::expected< double, Error > stormer_cowell_step( const Model& model, const Vec6d& x0, int order )
{
    const auto fail = [&]( std::string message ) -> std::expected< double, Error >
    { return std::unexpected{ Error{ .component = "dynamics.stormer_cowell", .message = std::move( message ) } }; };
    const auto rule = detail::model_boundary_impl::step_rule( order );
    if ( !rule )
    {
        return fail( std::format( "the step rule is for orders 8, 10 and 12, not {}", order ) );
    }
    const ModelDescription& d = model.description();
    const auto center = std::ranges::find( d.bodies, d.dynamics.center, &BodyDescription::name );
    if ( center == d.bodies.end() || !( center->gm > 0.0 ) )
    {
        return fail( "the step rule needs the centre's gravitational parameter" );
    }
    const double mu = center->gm;
    const Vec3d r = x0.head< 3 >();
    const Vec3d v = x0.tail< 3 >();
    const double inverse_a = 2.0 / r.norm() - v.squaredNorm() / mu;
    if ( !( inverse_a > 0.0 ) )
    {
        return fail( "the step rule needs an elliptic orbit about the centre" );
    }
    const double e = ( ( v.squaredNorm() - mu / r.norm() ) * r - r.dot( v ) * v ).norm() / mu;
    const double rp = ( 1.0 - e ) / inverse_a;
    const double n_p = std::sqrt( mu / ( rp * rp * rp ) );
    const auto n_max = static_cast< double >( detail::model_boundary_impl::field_degree( d ) );
    const double h =
        std::min( rule->h_n / n_p, 2.0 * std::numbers::pi / ( rule->steps_per_field_period * n_p * n_max ) );
    return detail::model_boundary_impl::round_step( h );
}

} // namespace lunorbit::dynamics
