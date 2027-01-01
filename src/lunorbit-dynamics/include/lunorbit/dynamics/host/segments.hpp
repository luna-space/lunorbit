// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Segmented arcs (spec 0014, increment 3, "Segments"), tier H: an arc split at boundary epochs, with a value of the
// model's parameters per segment (the empirical accelerations, or any other parameter). Each piece is an arc of the
// propagator boundary (model_boundary.hpp) with 6 + K local columns, started from the previous piece's state with its
// global columns, eq. (14):
//
//   x( t ).d = L_i( t ) [ x( b_i ).d ; p_i.d ],      b_i <= t <= b_{i+1},
//
// so the partials with respect to earlier segments' parameters and to x0 are chained on the host, whatever the
// number of segments.
//
//   lunorbit::ad::Variables vars;
//   const auto x0 = vars.add( "x0", x0_value );
//   vars.add( "aT", std::vector< double >( boundaries.size() + 1, 0.0 ) ); // a value per segment
//   vars.add( "Cd", 2.2 );                                                  // one value for the arc
//   const auto p = dyn::segment_parameter_values( model, vars, boundaries.size() + 1 ).value();
//   const auto arc = dyn::propagate_segments( model, t0, x0, p, boundaries, t1 ).value();
//   const Eigen::MatrixXd d_aT = vars.at( arc.state( t ).value(), "aT" ).value(); // 6 x segments
//
// An impulsive manoeuvre (spec 0019 (1)) is a jump of the velocity at a boundary, in the RTN axes of the state
// before it or in ICRF, its components global dual columns like any parameter:
//
//   const auto dv = vars.add( "dv", Vec3d{ 0.0, 2e-5, 0.0 } );              // 2 cm/s along-track
//   const std::vector< dyn::Impulse< lunorbit::math::Dynamic > > impulses{ { .boundary = 1, .delta_v = dv } };
//   const auto arc = dyn::propagate_segments( model, t0, x0, p, boundaries, t1, {}, impulses ).value();
//
// A burn may change the mass (spec 0019 (3) to (5)): `.mass_ratio = 0.98` on the impulse, m+ / m-. The pieces after
// it run with the scale parameters of the drag and radiation pressure terms multiplied by m0 / m, or with the model's
// mass parameter times m / m0 (spec 0026 increment 1). With a seven-component x0 (spec 0026 (2)) the mass is the
// state's: a burn multiplies it by the ratio, and every piece starts with the mass the one before ended with.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <optional>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/model_boundary.hpp"
#include "lunorbit/dynamics/host/stormer_cowell.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/derivative_storage.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit::dynamics
{

// Spec 0019 (1): an impulsive velocity change at boundary `boundary` (0-based, among the boundaries of
// propagate_segments), x+ = x- + [ 0 ; Q dv ], Q the RTN axes of x- (rtn) or the identity (ICRF). With mass_ratio,
// the mass after the burn over the mass before it (spec 0019 (3), (4); positive), the terms with a mass act on the
// lighter spacecraft from there on, eq. (5); none: the mass stays.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
template< math::DerivativePolicy G >
struct Impulse
{
    std::size_t boundary{ 0 };
    Vec3< math::Dual< double, G > > delta_v{ Vec3< math::Dual< double, G > >::Zero() }; // km/s
    bool rtn{ true };
    std::optional< math::Dual< double, G > > mass_ratio{};
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0019 (5): the mass the model's drag and radiation pressure terms are described with [kg], and the parameters
// that scale those terms (indices among the model's parameters).
struct MassScales
{
    double mass{ 0.0 };
    std::vector< std::size_t > parameters;
    // Spec 0026: the model's mass parameter, which a mass change sets in place of dividing `parameters` (then
    // empty); -1: none. `mass` is then its nominal value, the mass at the start.
    std::int32_t parameter{ -1 };
};

// An arc in segments: piece i from epochs[i] to epochs[i + 1]. With Epoch, the first piece carries the local column
// of the initial epoch; the boundaries are fixed epochs. S = 6 components, or 7 with the mass (spec 0026 (2)).
template< math::DerivativePolicy G, bool Epoch, int S = 6 >
struct SegmentedArc
{
    using Global = math::Dual< double, G >;
    using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

    std::vector< Tdb > epochs;                   // t0, the boundaries b_1 .. b_n, t1
    ModelArc< G, Epoch, S > first;               // segment 0
    std::vector< ModelArc< G, false, S > > rest; // segments 1 .. n
    // Spec 0019 (5): the mass in each segment over the mass at t0, with the global columns of the burns' mass
    // ratios; empty: no burn changes the mass, or S = 7 (the state holds the mass).
    std::vector< Global > mass_ratio{};
    // Spec 0027 (3): each segment's mass rate over the mass at t0 [1/s], from its thrust; empty: no thrust term.
    std::vector< Global > mass_rate{};
    // Spec 0027 revision 4: the initial epoch's offset (value 0), by which the first segment starts later.
    Global start_offset{};

    // The mass at the segment's start over the mass at t0.
    [[nodiscard]] Global relative_mass( std::size_t segment ) const
    {
        return mass_ratio.empty() ? Global{ 1.0 } : mass_ratio[std::min( segment, mass_ratio.size() - 1 )];
    }

    // The mass at t over the mass at t0: the segment's start and, under thrust, what it spent since (spec 0027 (3)).
    [[nodiscard]] Global relative_mass_at( const Tdb& t ) const
    {
        const std::size_t s = segment( t ).value_or( 0 );
        Global out = relative_mass( s );
        if ( s < mass_rate.size() )
        {
            const Global elapsed = Global{ ( t - epochs[s] ).to_seconds() };
            out = out + mass_rate[s] * ( s == 0 ? elapsed - start_offset : elapsed );
        }
        return out;
    }

    [[nodiscard]] std::size_t segments() const noexcept { return rest.size() + 1; }

    // Accepted steps and evaluations of all pieces.
    [[nodiscard]] std::int64_t accepted() const
    {
        std::int64_t n = first.accepted();
        for ( const auto& piece : rest )
        {
            n += piece.accepted();
        }
        return n;
    }

    [[nodiscard]] std::int64_t evaluations() const
    {
        std::int64_t n = first.evaluations();
        for ( const auto& piece : rest )
        {
            n += piece.evaluations();
        }
        return n;
    }

    // The segment of t: the first whose closed interval holds t (at a boundary, the segment that ends there).
    [[nodiscard]] std::expected< std::size_t, Error > segment( const Tdb& t ) const
    {
        const bool forward = !( epochs.back() < epochs.front() );
        const auto before = [forward]( const Tdb& a, const Tdb& b ) { return forward ? a < b : b < a; };
        if ( before( t, epochs.front() ) || before( epochs.back(), t ) )
        {
            return std::unexpected{ Error{ .component = "dynamics.segments", .message = "epoch outside the arc" } };
        }
        const auto ends = std::span{ epochs }.subspan( 1 );
        const auto it = std::ranges::partition_point( ends, [&]( const Tdb& e ) { return before( e, t ); } );
        return static_cast< std::size_t >( it - ends.begin() );
    }

    // The state at the fixed epoch t (in the arc) with the inputs' global columns, eq. (14).
    [[nodiscard]] std::expected< Vec< Global, S >, Error > state( const Tdb& t ) const
    {
        const auto i = segment( t );
        if ( !i )
        {
            return std::unexpected{ i.error() };
        }
        return *i == 0 ? first.state( t ) : rest[*i - 1].state( t );
    }

    // The state's value at the fixed epoch t (in the arc), without the global columns.
    [[nodiscard]] std::expected< Vec< double, S >, Error > values( const Tdb& t ) const
    {
        const auto i = segment( t );
        if ( !i )
        {
            return std::unexpected{ i.error() };
        }
        const auto l = *i == 0 ? first.local( t ) : rest[*i - 1].local( t );
        if ( !l )
        {
            return std::unexpected{ l.error() };
        }
        return l->x;
    }
};

namespace detail::segments_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "dynamics.segments", .message = std::move( message ) };
}

// The boundaries strictly monotone from t0 to t1, and one value vector per segment.
template< class P >
[[nodiscard]] std::expected< void, Error > check(
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > boundaries,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, std::span< const P > p )
{
    if ( p.size() != boundaries.size() + 1 )
    {
        return std::unexpected{ error(
            std::format( "{} parameter value vectors for {} segments", p.size(), boundaries.size() + 1 ) ) };
    }
    const bool forward = !( t1 < t0 );
    const auto after = [forward]( const auto& a, const auto& b ) { return forward ? b < a : a < b; };
    auto previous = t0;
    for ( std::size_t i = 0; i < boundaries.size(); ++i )
    {
        if ( !after( boundaries[i], previous ) )
        {
            return std::unexpected{ error(
                std::format(
                    "boundary {} at {} is not after {} in the direction of propagation", i, boundaries[i],
                    previous ) ) };
        }
        previous = boundaries[i];
    }
    if ( !boundaries.empty() && !after( t1, previous ) )
    {
        return std::unexpected{ error(
            std::format( "the last boundary {} is not before the arc end {}", previous, t1 ) ) };
    }
    return {};
}

// The first step of the next DOP853 piece (spec 0014, "Segments"): the larger of the controller's proposal after the
// step shortened to the boundary and the step before that one; 0 (Hairer's estimate) after a Stormer-Cowell piece.
// A piece of a single step says nothing of the step the dynamics take (it may be microseconds long: a manoeuvre
// beside a boundary, spec 0019): the next piece then starts with at least the step this one started with, `carried`,
// and never with a step below the step quantum, which could not be taken (Hairer's estimate instead).
template< math::DerivativePolicy G, bool Epoch, int S >
[[nodiscard]] double next_step( const ModelArc< G, Epoch, S >& piece, double carried )
{
    const double next = std::visit(
        [carried]< class R >( const R& r )
        {
            if constexpr ( R::multistep )
            {
                return 0.0;
            }
            else
            {
                const auto& t = r.trajectory;
                double h = std::abs( t.end.h );
                if ( t.segments.size() >= 2 )
                {
                    h = std::max( h, std::abs( t.segments[t.segments.size() - 2].h ) );
                }
                else
                {
                    h = std::max( h, carried );
                }
                return h;
            }
        },
        piece.run );
    return next < step_quantum ? 0.0 : next;
}

// Spec 0019 (1) applied to the state at a boundary: the velocity jumps by Q dv.
template< math::DerivativePolicy G >
void apply_impulse( const Impulse< G >& impulse, Vec< math::Dual< double, G >, 6 >& x )
{
    using Global = math::Dual< double, G >;
    Vec3< Global > dv = impulse.delta_v;
    if ( impulse.rtn )
    {
        const Vec3< Global > r = x.template head< 3 >();
        const Vec3< Global > v = x.template tail< 3 >();
        const auto axes = rtn_axes( r, v ).axes;
        dv = axes[0] * impulse.delta_v[0] + axes[1] * impulse.delta_v[1] + axes[2] * impulse.delta_v[2];
    }
    for ( int i = 0; i < 3; ++i )
    {
        x[3 + i] = x[3 + i] + dv[i];
    }
}

template< math::DerivativePolicy G >
[[nodiscard]] std::expected< void, Error > check_impulses(
    std::span< const Impulse< G > > impulses, std::size_t boundaries )
{
    for ( std::size_t k = 0; k < impulses.size(); ++k )
    {
        if ( impulses[k].boundary >= boundaries )
        {
            return std::unexpected{ error(
                std::format(
                    "impulse {} at boundary {}: there are {} boundaries", k, impulses[k].boundary, boundaries ) ) };
        }
        for ( std::size_t j = 0; j < k; ++j )
        {
            if ( impulses[j].boundary == impulses[k].boundary )
            {
                return std::unexpected{ error(
                    std::format( "impulses {} and {} at the same boundary {}", j, k, impulses[k].boundary ) ) };
            }
        }
        const double ratio = impulses[k].mass_ratio.transform( []( const auto& r ) { return r.v; } ).value_or( 1.0 );
        if ( !( ratio > 0.0 ) || !std::isfinite( ratio ) )
        {
            return std::unexpected{ error( std::format( "impulse {}: a mass ratio of {}", k, ratio ) ) };
        }
    }
    return {};
}

// One term's part of mass_scales: a drag or radiation pressure term gives its mass and its scale parameter; the scale
// of any other term is noted in `others`.
template< class F >
[[nodiscard]] std::expected< void, Error > mass_term(
    const F& f, std::size_t i, const ModelDescription& d, MassScales& out, std::vector< std::string_view >& others )
{
    if constexpr ( std::same_as< F, Thrust > )
    {
        return std::unexpected{ error(
            std::format(
                "dynamics.forces[{}] is a thrust term: a mass change takes the mass parameter (spec 0026) or the mass "
                "in the state (spec 0027)",
                i ) ) };
    }
    else if constexpr ( std::same_as< F, Drag > || std::same_as< F, SolarRadiationPressure > )
    {
        if ( f.scale.empty() )
        {
            return std::unexpected{ error(
                std::format(
                    "dynamics.forces[{}] has no scale parameter: a mass change needs one on every term with a mass "
                    "(a parameter of value 1 will do)",
                    i ) ) };
        }
        if ( out.mass != 0.0 && f.mass != out.mass )
        {
            return std::unexpected{ error(
                std::format(
                    "dynamics.forces[{}] has a mass of {} kg, another term {} kg: one spacecraft has one mass", i,
                    f.mass, out.mass ) ) };
        }
        out.mass = f.mass;
        const auto at = std::ranges::find( d.parameters, f.scale, &ParameterDescription::name );
        const auto index = static_cast< std::size_t >( at - d.parameters.begin() );
        if ( std::ranges::find( out.parameters, index ) == out.parameters.end() )
        {
            out.parameters.push_back( index );
        }
    }
    else if constexpr ( requires { f.scale; } )
    {
        if ( !f.scale.empty() )
        {
            others.push_back( f.scale );
        }
    }
    return {};
}

// Spec 0019 (5): segment i's parameter values with the scales of the terms with a mass divided by the relative mass;
// spec 0026: with a mass parameter, that parameter times the relative mass instead.
template< class Global >
[[nodiscard]] std::vector< Global > lighter(
    const std::vector< Global >& p, const MassScales& scales, const Global& relative )
{
    std::vector< Global > out = p;
    if ( scales.parameter >= 0 )
    {
        const auto k = static_cast< std::size_t >( scales.parameter );
        out[k] = out[k] * relative;
        return out;
    }
    for ( const std::size_t k : scales.parameters )
    {
        out[k] = out[k] / relative;
    }
    return out;
}

} // namespace detail::segments_impl

// Spec 0019 (5): what a mass change acts on. An error where the model cannot take one: no drag or radiation pressure
// term (no mass), such a term without a scale parameter, terms of different masses, or a parameter that scales both
// a term with a mass and one without.
[[nodiscard]] inline std::expected< MassScales, Error > mass_scales( const Model& model )
{
    const ModelDescription& d = model.description();
    // Spec 0026: a model that names its mass parameter (the build checked one, on every term with a mass, of one
    // mass) needs no scale parameters.
    for ( const auto& force : d.dynamics.forces )
    {
        const std::string_view named = std::visit(
            []< class F >( const F& f ) -> std::string_view
            {
                if constexpr ( requires { f.mass_parameter; } )
                {
                    return f.mass_parameter;
                }
                return {};
            },
            force );
        if ( !named.empty() )
        {
            const auto at = std::ranges::find( d.parameters, named, &ParameterDescription::name );
            const auto index = at - d.parameters.begin();
            return MassScales{ .mass = model.parameters()[static_cast< std::size_t >( index )],
                               .parameters = {},
                               .parameter = static_cast< std::int32_t >( index ) };
        }
    }
    MassScales out;
    std::vector< std::string_view > others;
    for ( std::size_t i = 0; i < d.dynamics.forces.size(); ++i )
    {
        const auto ok = std::visit(
            [&]( const auto& f ) { return detail::segments_impl::mass_term( f, i, d, out, others ); },
            d.dynamics.forces[i] );
        if ( !ok )
        {
            return std::unexpected{ ok.error() };
        }
    }
    if ( out.parameters.empty() )
    {
        return std::unexpected{ detail::segments_impl::error(
            "the model has no drag or radiation pressure term: it has no mass to change" ) };
    }
    for ( const std::size_t k : out.parameters )
    {
        if ( std::ranges::find( others, std::string_view{ d.parameters[k].name } ) != others.end() )
        {
            return std::unexpected{ detail::segments_impl::error(
                std::format(
                    "parameter '{}' scales a term with a mass and one without: a mass change cannot use it",
                    d.parameters[k].name ) ) };
        }
    }
    return out;
}

namespace detail::segments_impl
{

// Spec 0019 (5): what the impulses' mass changes act on; nothing where none of them changes the mass.
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< std::optional< MassScales >, Error > changing_mass(
    const Model& model, std::span< const Impulse< G > > impulses )
{
    if ( !std::ranges::any_of( impulses, []( const Impulse< G >& i ) { return i.mass_ratio.has_value(); } ) )
    {
        return std::optional< MassScales >{};
    }
    auto found = mass_scales( model );
    if ( !found )
    {
        return std::unexpected{ found.error() };
    }
    return std::optional< MassScales >{ std::move( *found ) };
}

// Spec 0019 (5), spec 0027 (3): what the segments' masses act on: nothing without a burn that changes the mass and
// without a thrust term; a thrust term needs the model's mass parameter, which carries each segment's mass.
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< std::optional< MassScales >, Error > segment_masses(
    const Model& model, std::span< const Impulse< G > > impulses )
{
    auto changing = changing_mass( model, impulses );
    if ( !changing || !model.view().thrust )
    {
        return changing;
    }
    if ( !*changing )
    {
        auto found = mass_scales( model );
        if ( !found )
        {
            return std::unexpected{ found.error() };
        }
        *changing = std::move( *found );
    }
    if ( ( *changing )->parameter < 0 )
    {
        return std::unexpected{ error(
            "a thrust term needs the model's mass parameter (spec 0027 (3)): the spacecraft's mass_parameter" ) };
    }
    return changing;
}

// Spec 0027 (4): what segment i's thrust spends: its mass rate over the mass at t0 (from its own parameter values,
// `original` the unscaled ones that hold the mass at t0), added to the relative mass at its end; the first segment
// shorter by the initial epoch's offset (revision 4). Nothing without a thrust term, or with seven components (the
// state carries the mass).
template< int S, math::DerivativePolicy G, bool Epoch >
void spend_thrust(
    const Model& model, bool thrust, const std::optional< MassScales >& scales,
    std::span< const math::Dual< double, G > > original, std::span< const math::Dual< double, G > > values,
    SegmentedArc< G, Epoch, S >& out, std::size_t i, math::Dual< double, G >& relative )
{
    using Global = math::Dual< double, G >;
    if constexpr ( S == 6 )
    {
        if ( !thrust || !scales )
        {
            return;
        }
        const Global rate =
            model_flow( model.view(), values ) / original[static_cast< std::size_t >( scales->parameter )];
        out.mass_rate.push_back( rate );
        const Global elapsed = Global{ ( out.epochs[i + 1] - out.epochs[i] ).to_seconds() };
        relative = relative + rate * ( i == 0 ? elapsed - out.start_offset : elapsed );
    }
}

// The impulse of a boundary, if it has one, applied to the state there, and its mass ratio to the relative mass; with
// seven components to the state's mass, m+ = ( m+ / m- ) m- (spec 0026 (2)).
template< math::DerivativePolicy G, int S >
void apply_impulses(
    std::span< const Impulse< G > > impulses, std::size_t boundary, Vec< math::Dual< double, G >, S >& x,
    math::Dual< double, G >& relative )
{
    for ( const Impulse< G >& impulse : impulses )
    {
        if ( impulse.boundary != boundary )
        {
            continue;
        }
        if constexpr ( S == 6 )
        {
            apply_impulse( impulse, x );
            relative = relative * impulse.mass_ratio.value_or( math::Dual< double, G >{ 1.0 } );
        }
        else
        {
            Vec< math::Dual< double, G >, 6 > rv = x.template head< 6 >();
            apply_impulse( impulse, rv );
            x.template head< 6 >() = rv;
            if ( impulse.mass_ratio )
            {
                x[6] = *impulse.mass_ratio * x[6];
            }
        }
    }
}

template< bool Epoch, math::DerivativePolicy G, class I, int S >
std::expected< SegmentedArc< G, Epoch, S >, Error > propagate(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const math::Dual< double, G >& t0_offset, const Vec< math::Dual< double, G >, S >& x0,
    std::span< const std::vector< math::Dual< double, G > > > p,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > boundaries,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const I& integrator,
    std::span< const Impulse< G > > impulses, double flow = 0.0 )
{
    using Global = math::Dual< double, G >;
    if ( auto ok = check( t0, boundaries, t1, p ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( auto ok = check_impulses( impulses, boundaries.size() ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    // Spec 0019 (5): with a burn that changes the mass, the pieces after it run on the lighter spacecraft; with seven
    // components the state carries the mass (spec 0026 (2)).
    std::optional< MassScales > scales;
    const bool thrust = model.view().thrust;
    if constexpr ( S == 6 )
    {
        auto found = segment_masses( model, impulses );
        if ( !found )
        {
            return std::unexpected{ found.error() };
        }
        scales = std::move( *found );
    }
    Global relative{ 1.0 }; // m / m0
    // Stormer-Cowell: one step for the whole arc (the rule at x0 when it is 0).
    const Vec6d x0_value = math::values( x0 ).template head< 6 >();
    auto settings = model_boundary_impl::with_step( model, x0_value, integrator );
    if ( !settings )
    {
        return std::unexpected{ settings.error() };
    }
    // Element by element: GCC 15 at -O2 reports a range insert into a vector of one element, inlined here, as an
    // out-of-bounds memcpy (-Warray-bounds, a false positive).
    std::vector< time_frames::Epoch< time_frames::TimeScale::TDB > > epochs;
    epochs.reserve( boundaries.size() + 2 );
    epochs.push_back( t0 );
    for ( const auto& b : boundaries )
    {
        epochs.push_back( b );
    }
    epochs.push_back( t1 );
    const auto in_segment = []( std::size_t i, Error e )
    {
        e.message = std::format( "segment {}: {}", i, e.message );
        return e;
    };

    auto first = model_boundary_impl::propagate< Epoch >(
        model, t0, t0_offset, x0, std::span< const Global >{ p[0] }, epochs[1], *settings, flow );
    if ( !first )
    {
        return std::unexpected{ in_segment( 0, first.error() ) };
    }
    SegmentedArc< G, Epoch, S > out{ .epochs = std::move( epochs ), .first = std::move( *first ), .rest = {} };
    out.start_offset = t0_offset;
    out.rest.reserve( boundaries.size() );
    if ( scales )
    {
        out.mass_ratio.push_back( relative );
    }
    spend_thrust< S >(
        model, thrust, scales, std::span< const Global >{ p[0] }, std::span< const Global >{ p[0] }, out, 0, relative );
    for ( std::size_t i = 1; i < out.epochs.size() - 1; ++i )
    {
        const auto& start = out.epochs[i];
        auto xi = i == 1 ? out.first.state( start ) : out.rest.back().state( start );
        if ( !xi )
        {
            return std::unexpected{ in_segment( i, xi.error() ) };
        }
        apply_impulses( impulses, i - 1, *xi, relative );
        std::span< const Global > values{ p[i] };
        std::vector< Global > scaled;
        if ( scales )
        {
            scaled = lighter( p[i], *scales, relative );
            values = scaled;
            out.mass_ratio.push_back( relative );
        }
        if constexpr ( std::same_as< I, Options > )
        {
            settings->h_initial = i == 1 ? next_step( out.first, settings->h_initial )
                                         : next_step( out.rest.back(), settings->h_initial );
        }
        auto piece = model_boundary_impl::propagate< false >(
            model, start, Global{ 0.0 }, *xi, values, out.epochs[i + 1], *settings, flow );
        if ( !piece )
        {
            return std::unexpected{ in_segment( i, piece.error() ) };
        }
        out.rest.push_back( std::move( *piece ) );
        spend_thrust< S >( model, thrust, scales, std::span< const Global >{ p[i] }, values, out, i, relative );
    }
    return out;
}

} // namespace detail::segments_impl

// Spec 0015 (4a): a parameter with steps of its own: the number of its value in each segment (0, 1, ... in time,
// without a gap).
struct ParameterSteps
{
    std::string name;
    std::vector< std::size_t > of_segment;

    [[nodiscard]] std::size_t count() const
    {
        return of_segment.empty() ? 0 : *std::ranges::max_element( of_segment ) + 1;
    }
};

// Spec 0015 (4a): the value's number for each segment of an arc from t0 with these boundaries and end: the step
// [ t0 + k w, t0 + ( k + 1 ) w ) that holds the segment's middle, steps without a segment left out.
[[nodiscard]] inline std::vector< std::size_t > steps_of_segments(
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > boundaries,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, double step )
{
    std::vector< std::size_t > out;
    out.reserve( boundaries.size() + 1 );
    double start = 0.0;
    double before = -1.0;
    for ( std::size_t i = 0; i <= boundaries.size(); ++i )
    {
        const double end = ( ( i < boundaries.size() ? boundaries[i] : t1 ) - t0 ).to_seconds();
        const double window = std::floor( 0.5 * ( start + end ) / step );
        out.push_back( i == 0 ? 0 : out.back() + ( window > before ? 1 : 0 ) );
        before = window;
        start = end;
    }
    return out;
}

namespace detail::segments_impl
{

// The column of a variable that segment i takes: the one, its own, or its step's.
[[nodiscard]] inline std::expected< std::size_t, Error > column_of_segment(
    const std::string& name, std::size_t columns, std::size_t segments, std::size_t i, const ParameterSteps* steps )
{
    if ( steps != nullptr )
    {
        if ( steps->of_segment.size() != segments || steps->count() != columns )
        {
            return std::unexpected{ error(
                std::format(
                    "variable '{}' has {} columns and its steps name {} values for {} segments (of {})", name, columns,
                    steps->count(), steps->of_segment.size(), segments ) ) };
        }
        return steps->of_segment[i];
    }
    if ( columns != 1 && columns != segments )
    {
        return std::unexpected{ error(
            std::format( "variable '{}' has {} columns: 1, or one per segment ({})", name, columns, segments ) ) };
    }
    return columns == 1 ? 0 : i;
}

} // namespace detail::segments_impl

// Values of all model parameters for each of `segments` segments, for propagate_segments: a variable of `vars` with a
// parameter's name and one column gives the same value in every segment, one with `segments` columns its element i in
// segment i, one named in `steps` (spec 0015 (4a)) the element of its step; parameters without a variable are
// constants at their nominal values.
template< math::DerivativePolicy G >
[[nodiscard]] std::expected< std::vector< std::vector< math::Dual< double, G > > >, Error > segment_parameter_values(
    const Model& model, const ad::Variables< G >& vars, std::size_t segments,
    std::span< const ParameterSteps > steps = {} )
{
    if ( segments == 0 )
    {
        return std::unexpected{ detail::segments_impl::error( "no segments" ) };
    }
    std::vector< std::vector< math::Dual< double, G > > > out( segments );
    const auto& parameters = model.description().parameters;
    for ( std::size_t k = 0; k < parameters.size(); ++k )
    {
        const std::string& name = parameters[k].name;
        if ( !vars.contains( name ) )
        {
            for ( auto& p : out )
            {
                p.emplace_back( model.parameters()[k] );
            }
            continue;
        }
        auto v = vars.elements( name );
        if ( !v )
        {
            return std::unexpected{ v.error() };
        }
        const auto own = std::ranges::find( steps, name, &ParameterSteps::name );
        for ( std::size_t i = 0; i < segments; ++i )
        {
            const auto column = detail::segments_impl::column_of_segment(
                name, v->size(), segments, i, own == steps.end() ? nullptr : &*own );
            if ( !column )
            {
                return std::unexpected{ column.error() };
            }
            out[i].push_back( ( *v )[*column] );
        }
    }
    return out;
}

// Propagates x0 from t0 to t1 in the segments between the boundaries (strictly monotone inside the arc; may be empty),
// with the parameter values p[i] in segment i: DOP853 with Options, or Stormer-Cowell with StormerCowellSettings;
// impulsive manoeuvres at boundaries (spec 0019 (1)).
template< math::DerivativePolicy G, class I = Options >
    requires detail::model_boundary_impl::ArcIntegrator< I >
[[nodiscard]] std::expected< SegmentedArc< G, false >, Error > propagate_segments(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const Vec< math::Dual< double, G >, 6 >& x0,
    std::type_identity_t< std::span< const std::vector< math::Dual< double, G > > > > p,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > boundaries,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const I& integrator = {},
    std::type_identity_t< std::span< const Impulse< G > > > impulses = {} )
{
    return detail::segments_impl::propagate< false >(
        model, t0, math::Dual< double, G >{ 0.0 }, x0, p, boundaries, t1, integrator, impulses );
}

// Same, from t0 + t0_offset (value 0; its derivative carries the global columns of the initial epoch), with the local
// column of the epoch in the first piece (spec 0004 (8b)).
template< math::DerivativePolicy G, class I = Options >
    requires detail::model_boundary_impl::ArcIntegrator< I >
[[nodiscard]] std::expected< SegmentedArc< G, true >, Error > propagate_segments(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const math::Dual< double, G >& t0_offset, const Vec< math::Dual< double, G >, 6 >& x0,
    std::type_identity_t< std::span< const std::vector< math::Dual< double, G > > > > p,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > boundaries,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const I& integrator = {},
    std::type_identity_t< std::span< const Impulse< G > > > impulses = {} )
{
    return detail::segments_impl::propagate< true >(
        model, t0, t0_offset, x0, p, boundaries, t1, integrator, impulses );
}

// Spec 0026 (2): x0 = ( r, v, m ), the mass as the state's seventh component, flowing at `flow` [kg/s] (a constant
// test flow until track B's thrust terms; 0: none); a burn's mass ratio multiplies the state's mass. DOP853 only:
// Stormer-Cowell integrates r'' = a, and the arc is refused there.
template< math::DerivativePolicy G, class I = Options >
    requires detail::model_boundary_impl::ArcIntegrator< I >
[[nodiscard]] std::expected< SegmentedArc< G, false, 7 >, Error > propagate_segments(
    const Model& model, const time_frames::Epoch< time_frames::TimeScale::TDB >& t0,
    const Vec< math::Dual< double, G >, 7 >& x0,
    std::type_identity_t< std::span< const std::vector< math::Dual< double, G > > > > p,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > boundaries,
    const time_frames::Epoch< time_frames::TimeScale::TDB >& t1, const I& integrator = {},
    std::type_identity_t< std::span< const Impulse< G > > > impulses = {}, double flow = 0.0 )
{
    return detail::segments_impl::propagate< false >(
        model, t0, math::Dual< double, G >{ 0.0 }, x0, p, boundaries, t1, integrator, impulses, flow );
}

} // namespace lunorbit::dynamics
