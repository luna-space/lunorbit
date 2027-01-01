// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The predicted orbit and its covariance (spec 0017, increment 2, eqs. (2) to (4)), tier H: the OD arc up to t_p, then
// the model propagated from t_p with the prediction's parameters, eq. (3), plus consider parameters; the state's global
// columns are those of q (the OD's) and of the consider parameters, so the covariance is mapped by the columns, eq.
// (4), without finite differences.
//
//   const auto od = estimation::estimate( problem ).value();
//   estimation::PredictionSettings s{ .to = t1 + 24_h, .values = { { "aT", 0.0 } }, .consider = { { "Cd", 0.3 } } };
//   const auto p = estimation::predict( model, od, s ).value();
//   const Vec6d x = p.state( t ).value();             // ICRF [km, km/s]
//   const Mat6d c = p.state_covariance( t ).value();  // ICRF [km^2, km^2/s, km^2/s^2]
#include <algorithm>
#include <cstddef>
#include <expected>
#include <format>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include <Eigen/Core>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/segments.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/od.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit::estimation
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

struct PredictionSettings
{
    std::optional< Tdb > from{}; // t_p in [ t0, t1 ] of the OD arc; none: t1
    Tdb to{};                    // t_e > t_p
    // Eq. (3): parameters given for the prediction by name; the others from the OD (per segment: the mean over the
    // segments whose middle lies in the `mean_over` before t_p) or nominal.
    std::map< std::string, double > values{};
    time_frames::Duration mean_over{ time_frames::Duration::from_hours( 6 ) };
    std::map< std::string, double > consider{}; // eq. (4): standard deviations of consider parameters by name
    // Spec 0017 revision 2: a consider parameter's sigma as a share of its value in the prediction, eq. (3).
    std::map< std::string, double > consider_relative{};
    double covariance_scale{ 1.0 }; // eq. (4): k
    Integrator integrator{ dynamics::Options{} };
    // Spec 0019, "Planned manoeuvres": impulses applied in the prediction, epochs increasing in ( t_p, t_e ), dv in
    // the RTN axes of the state before each. A sigma is the burn's execution uncertainty: consider columns
    // "plan:dv[k][R/T/N]", so the covariance grows after the burn. `estimated` has no meaning here. A planned burn
    // changes the mass as one of the arc does (spec 0019 (3), (4)); the prediction starts with the mass the arc ends
    // with.
    std::vector< Manoeuvre > manoeuvres{};
    // Spec 0027: finite burns applied in the prediction, inside [ t_p, t_e ], in order, without an impulse inside one;
    // a sigma is the execution's uncertainty: consider columns "plan:burn[k][R/T/N]" (or x/y/z). `estimated` has no
    // meaning here. A burn that `continues` one of the OD's (spec 0027 (9)) has that burn's thrust and columns.
    std::vector< FiniteBurn > burns{};
};

struct Prediction
{
    using Global = math::Dual< double, math::Dynamic >;

    const dynamics::Model* model{ nullptr }; // must outlive the prediction
    const OdResult* od{ nullptr };           // must outlive the prediction; none: from a state
    Tdb t0{};
    Tdb from{};
    Tdb to{};
    std::vector< std::string > columns{};                 // q's, then "consider:<name>" per consider parameter
    Eigen::MatrixXd covariance{};                         // of the columns: diag( k^2 P_q, sigma_c^2 ), eq. (4)
    double covariance_scale{ 1.0 };                       // k
    std::map< std::string, double > consider{};           // sigma_c by name, as used (a relative one resolved)
    std::map< std::string, double > parameters{};         // eq. (3): the prediction's values by name
    std::vector< Manoeuvre > manoeuvres{};                // spec 0019: the planned manoeuvres applied
    std::vector< MassChange > masses{};                   // spec 0019 (3), (4): of each planned manoeuvre
    std::vector< BurnResult > burns{};                    // spec 0027: the planned finite burns with their masses
    double mass{ 0.0 };                                   // at t_p [kg]; 0: no mass is modelled
    dynamics::SegmentedArc< math::Dynamic, false > arc{}; // from t_p to t_e

    // Eq. (2): the state at t in [ t0, to ] with its global columns.
    [[nodiscard]] std::expected< Vec< Global, 6 >, Error > state_columns( const Tdb& t ) const
    {
        if ( t < t0 || to < t )
        {
            return std::unexpected{ Error{ .component = "estimation.prediction",
                                           .message = std::format( "{} outside [{}, {}]", t, t0, to ) } };
        }
        return t <= from && od != nullptr ? od->arc.state( t ) : arc.state( t );
    }

    [[nodiscard]] std::expected< Vec6d, Error > state( const Tdb& t ) const
    {
        const auto x = state_columns( t );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        Vec6d out;
        for ( int i = 0; i < 6; ++i )
        {
            out[i] = ( *x )[i].v;
        }
        return out;
    }

    // Eq. (4): the covariance of the state at t in ICRF.
    [[nodiscard]] std::expected< Mat6d, Error > state_covariance( const Tdb& t ) const
    {
        const auto x = state_columns( t );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        const Eigen::Index n = covariance.rows();
        Eigen::Matrix< double, 6, Eigen::Dynamic > j( 6, n );
        for ( int i = 0; i < 6; ++i )
        {
            for ( Eigen::Index c = 0; c < n; ++c )
            {
                j( i, c ) = ( *x )[i].d.get( static_cast< std::size_t >( c ) );
            }
        }
        const Mat6d p = j * covariance * j.transpose();
        return Mat6d{ 0.5 * ( p + p.transpose() ) };
    }
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::prediction_impl
{

using Global = Prediction::Global;

// Spec 0027: the OD's finite-burn helpers, shared with the planned burns.
using detail::od_impl::burn_parameters_problem;
using detail::od_impl::burn_propellant;
using detail::od_impl::level_at;
using detail::od_impl::level_problem;
using detail::od_impl::thrust_term;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "estimation.prediction", .message = std::move( message ) };
}

// A parameter's columns in the OD's q: one ("Cd"), or one per segment ("Cd[0]", "Cd[1]", ...); count 0: none.
struct Columns
{
    std::size_t first{ 0 };
    std::size_t count{ 0 };
};

[[nodiscard]] inline Columns columns_of( const OdResult& od, const std::string& name )
{
    const auto& c = od.columns;
    if ( const auto it = std::ranges::find( c, name ); it != c.end() )
    {
        return { .first = static_cast< std::size_t >( it - c.begin() ), .count = 1 };
    }
    const auto first = std::ranges::find( c, std::format( "{}[0]", name ) );
    if ( first == c.end() )
    {
        return {};
    }
    Columns out{ .first = static_cast< std::size_t >( first - c.begin() ), .count = 0 };
    while ( out.first + out.count < c.size() && c[out.first + out.count] == std::format( "{}[{}]", name, out.count ) )
    {
        ++out.count;
    }
    return out;
}

// Eq. (3), per segment: the segments of the OD arc whose middle lies in [ t_p - H, t_p ]; none: the one of t_p.
[[nodiscard]] inline std::vector< std::size_t > recent_segments(
    const OdResult& od, const Tdb& from, const time_frames::Duration& mean_over )
{
    const auto& e = od.arc.epochs;
    const double h = mean_over.to_seconds();
    std::vector< std::size_t > out;
    for ( std::size_t i = 0; i + 1 < e.size(); ++i )
    {
        const double middle = 0.5 * ( ( e[i] - from ).to_seconds() + ( e[i + 1] - from ).to_seconds() );
        if ( middle <= 0.0 && middle >= -h )
        {
            out.push_back( i );
        }
    }
    if ( out.empty() )
    {
        out.push_back( od.arc.segment( from ).value_or( 0 ) );
    }
    return out;
}

// The value of q's column j with its unit derivative.
[[nodiscard]] inline Global column( const OdResult& od, std::size_t j )
{
    Global g{ od.q[static_cast< Eigen::Index >( j )] };
    g.d.resize( j + 1 );
    g.d[j] = 1.0;
    return g;
}

// Eq. (3) for parameter k of the model, plus its consider column if it has one.
[[nodiscard]] inline Global parameter(
    const dynamics::Model& model, const OdResult& od, const PredictionSettings& s, const Tdb& from, std::size_t k )
{
    const std::string& name = model.description().parameters[k].name;
    if ( const auto v = s.values.find( name ); v != s.values.end() )
    {
        return Global{ v->second };
    }
    const Columns c = columns_of( od, name );
    if ( c.count == 1 )
    {
        return column( od, c.first );
    }
    if ( c.count > 1 )
    {
        // Each segment of S with the value it has: its own, or its step's (spec 0015 (4a)).
        const auto recent = recent_segments( od, from, s.mean_over );
        const auto own = od.steps.find( name );
        Global sum{ 0.0 };
        for ( const std::size_t i : recent )
        {
            const std::size_t value =
                own != od.steps.end() && i < own->second.size() ? own->second[i] : std::min( i, c.count - 1 );
            sum = sum + column( od, c.first + std::min( value, c.count - 1 ) );
        }
        return sum / static_cast< double >( recent.size() );
    }
    return Global{ model.parameters()[k] };
}

// The settings, whatever the start.
// Spec 0027: the planned finite burns lie in ( t_p, t_e ) in order without overlap, each through a thrust term's three
// parameters, with no planned impulse inside one; the model has a mass parameter.
[[nodiscard]] inline std::expected< void, Error > check_planned_burns(
    const dynamics::Model& model, const PredictionSettings& s, const Tdb& from )
{
    if ( !s.burns.empty() && model.view().mass_parameter < 0 )
    {
        return std::unexpected{ error( "planned finite burns need the model's mass parameter (spec 0027 (3))" ) };
    }
    const OdProblem as_problem{ .model = &model, .t0 = from, .t1 = s.to, .manoeuvres = {}, .burns = {} };
    for ( std::size_t k = 0; k < s.burns.size(); ++k )
    {
        const FiniteBurn& b = s.burns[k];
        const auto fail = [k]( const std::string& why )
        { return std::unexpected{ error( std::format( "planned burn {}: {}", k, why ) ) }; };
        if ( b.start < from || !( b.start < b.end ) || s.to < b.end || ( k > 0 && b.start < s.burns[k - 1].end ) )
        {
            return fail( std::format( "burns must lie in [{}, {}], in order, without overlap", from, s.to ) );
        }
        if ( const auto problem = level_problem( b ) )
        {
            return fail( *problem );
        }
        if ( !b.thrust.allFinite() || !( b.sigma.array() >= 0.0 ).all() )
        {
            return fail( "its thrust must be finite, its sigmas not negative" );
        }
        if ( const auto problem = burn_parameters_problem( as_problem, b ) )
        {
            return fail( *problem );
        }
        if ( std::ranges::any_of(
                 s.manoeuvres, [&]( const Manoeuvre& m ) { return b.start < m.epoch && m.epoch < b.end; } ) )
        {
            return fail( "a planned impulse inside it" );
        }
    }
    return {};
}

[[nodiscard]] inline std::expected< void, Error > check_settings(
    const dynamics::Model& model, const PredictionSettings& s, const Tdb& from )
{
    if ( !( from < s.to ) )
    {
        return std::unexpected{ error( std::format( "t_p {} must be before t_e {}", from, s.to ) ) };
    }
    const auto& described = model.description().parameters;
    for ( const auto* names : { &s.values, &s.consider, &s.consider_relative } )
    {
        for ( const auto& [name, value] : *names )
        {
            if ( std::ranges::find( described, name, &dynamics::ParameterDescription::name ) == described.end() )
            {
                return std::unexpected{ error( std::format( "'{}' is not a parameter of the model", name ) ) };
            }
            if ( names != &s.values && !( value >= 0.0 ) )
            {
                return std::unexpected{ error( std::format( "consider sigma of '{}' is {}", name, value ) ) };
            }
            if ( names == &s.consider_relative && s.consider.contains( name ) )
            {
                return std::unexpected{ error(
                    std::format( "consider '{}': a sigma or a relative one, not both", name ) ) };
            }
        }
    }
    if ( !( s.covariance_scale > 0.0 ) )
    {
        return std::unexpected{ error( std::format( "covariance_scale {}", s.covariance_scale ) ) };
    }
    for ( std::size_t k = 0; k < s.manoeuvres.size(); ++k )
    {
        const Manoeuvre& m = s.manoeuvres[k];
        if ( !( from < m.epoch ) || !( m.epoch < s.to ) || ( k > 0 && !( s.manoeuvres[k - 1].epoch < m.epoch ) ) )
        {
            return std::unexpected{ error(
                std::format(
                    "planned manoeuvre {} at {}: epochs must increase in ({}, {})", k, m.epoch, from, s.to ) ) };
        }
        if ( m.sigma.minCoeff() < 0.0 )
        {
            return std::unexpected{ error( std::format( "planned manoeuvre {}: a negative sigma", k ) ) };
        }
        if ( const auto problem = mass_change_problem( m ) )
        {
            return std::unexpected{ error( std::format( "planned manoeuvre {}: {}", k, *problem ) ) };
        }
    }
    return check_planned_burns( model, s, from );
}

[[nodiscard]] inline std::expected< void, Error > check(
    const dynamics::Model& model, const OdResult& od, const PredictionSettings& s, const Tdb& from )
{
    const auto& e = od.arc.epochs;
    if ( e.size() < 2 || od.covariance.rows() != od.q.size() )
    {
        return std::unexpected{ error( "an OD result without its arc or covariance" ) };
    }
    if ( from < e.front() || e.back() < from || !( from < s.to ) )
    {
        return std::unexpected{ error(
            std::format( "t_p {} must lie in the arc [{}, {}] and before t_e {}", from, e.front(), e.back(), s.to ) ) };
    }
    return check_settings( model, s, from );
}

// Spec 0019 (5): the mass a prediction starts with and what a mass change acts on. `relative`: the mass at t_p over
// the model's, with its columns; none: the model's mass. Nothing where neither the start nor a planned burn changes
// the mass.
struct StartMass
{
    dynamics::MassScales scales{};
    Global relative{ 1.0 };
    Global mass{ 0.0 }; // at t_p [kg]
};

[[nodiscard]] inline std::expected< std::optional< StartMass >, Error > start_mass(
    const dynamics::Model& model, const PredictionSettings& settings, const std::optional< Global >& relative )
{
    if ( !relative && !std::ranges::any_of( settings.manoeuvres, &Manoeuvre::changes_mass ) && settings.burns.empty() )
    {
        return std::optional< StartMass >{};
    }
    auto scales = dynamics::mass_scales( model );
    if ( !scales )
    {
        return std::unexpected{ error( std::format( "a mass change: {}", scales.error().message ) ) };
    }
    StartMass out{ .scales = std::move( *scales ), .relative = relative.value_or( Global{ 1.0 } ) };
    out.mass = out.relative * out.scales.mass;
    return std::optional< StartMass >{ std::move( out ) };
}

// Spec 0019, "Planned manoeuvres": the impulses of the planned burns, a component with a sigma as a consider
// column after the n_q columns of the start, and each burn's mass change, eqs. (3), (4), from the mass before it.
struct Planned
{
    std::vector< Tdb > boundaries;
    std::vector< dynamics::Impulse< math::Dynamic > > impulses;
    std::vector< MassChange > masses;
    std::vector< Vec3< Global > > thrusts; // spec 0027: each planned burn's, with its consider columns
};

// The prediction's boundaries: the planned impulses' epochs and the planned burns' start, end and levels' epochs,
// inside ( from, to ).
[[nodiscard]] inline std::vector< Tdb > planned_epochs( const PredictionSettings& settings, const Tdb& from )
{
    std::vector< Tdb > out;
    out.reserve( settings.manoeuvres.size() + 2 * settings.burns.size() );
    for ( const Manoeuvre& m : settings.manoeuvres )
    {
        out.push_back( m.epoch );
    }
    for ( const FiniteBurn& b : settings.burns )
    {
        out.push_back( b.start );
        for ( const BurnLevel& v : b.levels )
        {
            out.push_back( v.until );
        }
        out.push_back( b.end );
    }
    std::erase_if( out, [&]( const Tdb& t ) { return !( from < t ) || !( t < settings.to ); } );
    std::ranges::sort( out );
    const auto [first, last] = std::ranges::unique( out );
    out.erase( first, last );
    return out;
}

// Spec 0027 (9): the thrust of a burn that continues the OD's burn `j`: the estimate, as its columns of q where it was
// estimated; none: it was applied as given.
[[nodiscard]] inline std::expected< std::optional< Vec3< Global > >, Error > continued_thrust(
    const OdResult* od, std::size_t j, const std::vector< std::string >& columns, const char* axes )
{
    if ( od == nullptr || j >= od->burns.size() )
    {
        return std::unexpected{ error(
            std::format( "a planned burn continues the OD's burn {}, which it has not", j ) ) };
    }
    const BurnResult& b = od->burns[j];
    if ( !b.estimated )
    {
        return std::optional< Vec3< Global > >{};
    }
    Vec3< Global > f;
    for ( int i = 0; i < 3; ++i )
    {
        const std::string name = std::format( "burn[{}][{}]", j, axes[i] );
        const auto column = std::ranges::find( columns, name );
        if ( column == columns.end() )
        {
            return std::unexpected{ error( std::format( "the OD has no column '{}'", name ) ) };
        }
        Global component{ b.thrust[i] };
        const auto c = static_cast< std::size_t >( column - columns.begin() );
        component.d.resize( c + 1 );
        component.d[c] = 1.0;
        f[i] = std::move( component );
    }
    return std::optional< Vec3< Global > >{ std::move( f ) };
}

// Spec 0027: each planned burn's thrust, a component with a sigma as a consider column; a burn that continues one of
// the OD's (9) with that burn's thrust.
[[nodiscard]] inline std::expected< std::vector< Vec3< Global > >, Error > planned_thrusts(
    const PredictionSettings& settings, std::size_t n_q, std::vector< double >& consider,
    std::vector< std::string >& columns, const dynamics::Model& model, const OdResult* od )
{
    std::vector< Vec3< Global > > out;
    out.reserve( settings.burns.size() );
    for ( std::size_t k = 0; k < settings.burns.size(); ++k )
    {
        const FiniteBurn& b = settings.burns[k];
        const dynamics::ForceTerm* term = thrust_term( model, b );
        const char* axes = term != nullptr && term->thrust.inertial ? "xyz" : "RTN";
        Vec3d given = b.thrust;
        if ( b.continues )
        {
            auto estimate = continued_thrust( od, *b.continues, columns, axes );
            if ( !estimate )
            {
                return std::unexpected{ estimate.error() };
            }
            if ( *estimate )
            {
                out.push_back( std::move( **estimate ) );
                continue;
            }
            given = od->burns[*b.continues].thrust;
        }
        Vec3< Global > f;
        for ( int i = 0; i < 3; ++i )
        {
            Global component{ given[i] };
            if ( b.sigma[i] > 0.0 )
            {
                const std::size_t j = n_q + consider.size();
                component.d.resize( j + 1 );
                component.d[j] = 1.0;
                consider.push_back( b.sigma[i] );
                columns.push_back( std::format( "plan:burn[{}][{}]", k, axes[i] ) );
            }
            f[i] = std::move( component );
        }
        out.push_back( std::move( f ) );
    }
    return out;
}

[[nodiscard]] inline std::expected< Planned, Error > planned_impulses(
    const PredictionSettings& settings, const Tdb& from, std::size_t n_q, std::vector< double >& consider,
    std::vector< std::string >& columns, const std::optional< StartMass >& start, const dynamics::Model* model,
    std::vector< Vec3< Global > > thrusts )
{
    Planned out;
    out.boundaries = planned_epochs( settings, from );
    out.thrusts = std::move( thrusts );
    Global mass = start ? start->mass : Global{ 0.0 };
    std::size_t spent = 0; // spec 0027: the planned burns whose propellant the mass has lost
    for ( std::size_t m = 0; m < settings.manoeuvres.size(); ++m )
    {
        const Manoeuvre& planned = settings.manoeuvres[m];
        const std::string_view axes = planned.rtn ? "RTN" : "xyz";
        for ( ; spent < out.thrusts.size() && !( planned.epoch < settings.burns[spent].end ); ++spent )
        {
            mass = mass - burn_propellant( settings.burns[spent], *model, out.thrusts[spent] );
        }
        const auto boundary =
            static_cast< std::size_t >( std::ranges::find( out.boundaries, planned.epoch ) - out.boundaries.begin() );
        dynamics::Impulse< math::Dynamic > impulse{ .boundary = boundary, .rtn = planned.rtn };
        for ( int i = 0; i < 3; ++i )
        {
            Global component{ planned.delta_v[i] };
            if ( planned.sigma[i] > 0.0 )
            {
                const std::size_t j = n_q + consider.size();
                component.d.resize( j + 1 );
                component.d[j] = 1.0;
                consider.push_back( planned.sigma[i] );
                columns.push_back( std::format( "plan:dv[{}][{}]", m, axes[static_cast< std::size_t >( i )] ) );
            }
            impulse.delta_v[i] = std::move( component );
        }
        MassChange change{ .delta_mass = 0.0, .mass = mass.v };
        if ( planned.changes_mass() )
        {
            auto ratio = mass_ratio( planned, impulse.delta_v, mass );
            if ( !ratio )
            {
                return std::unexpected{ error( std::format( "planned manoeuvre {}: {}", m, ratio.error().message ) ) };
            }
            const Global after = mass_after( planned, mass, *ratio );
            // A mass change reported is recorded as reported.
            change = MassChange{ .delta_mass = planned.delta_mass != 0.0 ? planned.delta_mass : after.v - mass.v,
                                 .mass = after.v };
            mass = after;
            impulse.mass_ratio = std::move( *ratio );
        }
        out.masses.push_back( change );
        out.impulses.push_back( std::move( impulse ) );
    }
    return out;
}

// Spec 0027: each planned burn's thrust into the prediction's pieces it covers, times their levels.
inline void planned_burn_values(
    const PredictionSettings& settings, const Tdb& from, std::span< const Tdb > boundaries,
    std::span< const Vec3< Global > > thrusts, std::vector< std::vector< Global > >& p )
{
    for ( std::size_t i = 0; i < p.size(); ++i )
    {
        const Tdb a = i == 0 ? from : boundaries[i - 1];
        const Tdb b = i < boundaries.size() ? boundaries[i] : settings.to;
        const Tdb middle = a + time_frames::Duration::nearest( 0.5 * ( b - a ).to_seconds() ).value();
        for ( std::size_t k = 0; k < settings.burns.size(); ++k )
        {
            const FiniteBurn& burn = settings.burns[k];
            if ( middle < burn.start || !( middle < burn.end ) )
            {
                continue;
            }
            const Global level{ level_at( burn, middle ) };
            for ( std::size_t c = 0; c < 3; ++c )
            {
                p[i][burn.parameters[c]] = level * thrusts[k][static_cast< Eigen::Index >( c )];
            }
        }
    }
}

// Spec 0027: the planned burns as applied, with the mass before and after each from the prediction's arc.
[[nodiscard]] inline std::vector< BurnResult > planned_burn_results(
    const dynamics::Model& model, const PredictionSettings& settings, std::span< const Vec3< Global > > thrusts,
    const dynamics::SegmentedArc< math::Dynamic, false >& arc, const std::optional< StartMass >& start )
{
    std::vector< BurnResult > out;
    out.reserve( settings.burns.size() );
    const double mass = start ? start->mass.v : 0.0;
    for ( std::size_t k = 0; k < settings.burns.size(); ++k )
    {
        const FiniteBurn& b = settings.burns[k];
        const dynamics::ForceTerm* term = thrust_term( model, b );
        BurnResult r{ .start = b.start,
                      .end = b.end,
                      .thrust = math::values( thrusts[k] ),
                      .sigma = b.sigma,
                      .estimated = false,
                      .inertial = term != nullptr && term->thrust.inertial };
        r.mass_before = mass * arc.relative_mass_at( b.start ).v;
        r.mass_after = mass * arc.relative_mass_at( b.end ).v;
        r.propellant = r.mass_before - r.mass_after;
        if ( term != nullptr && r.mass_after > 0.0 )
        {
            r.delta_v = standard_gravity * term->thrust.specific_impulse * std::log( r.mass_before / r.mass_after );
        }
        out.push_back( r );
    }
    return out;
}

// Eqs. (3), (4) and spec 0019: the prediction's parameters (given values, else `value_of( k )`) with their consider
// columns after the start's `columns`, the planned manoeuvres, the covariance of all columns and the propagation.
// `relative`: the mass at t_p over the model's (spec 0019 (5)); none: the model's mass.
template< class ValueOf >
[[nodiscard]] std::expected< Prediction, Error > assemble(
    const dynamics::Model& model, const PredictionSettings& settings, const Tdb& t0, const Tdb& from,
    const Vec< Global, 6 >& x_from, std::vector< std::string > columns, const Eigen::MatrixXd& start_covariance,
    const OdResult* od, ValueOf value_of, const std::optional< Global >& relative = {} )
{
    const std::size_t n_q = columns.size();
    auto start = start_mass( model, settings, relative );
    if ( !start )
    {
        return std::unexpected{ start.error() };
    }
    std::map< std::string, double > values;
    std::map< std::string, double > used; // the consider sigmas, a relative one resolved
    std::vector< double > consider;
    std::vector< std::vector< Global > > p( 1 );
    const auto& described = model.description().parameters;
    for ( std::size_t k = 0; k < described.size(); ++k )
    {
        Global value = value_of( k );
        const std::string& name = described[k].name;
        const auto absolute = settings.consider.find( name );
        const auto relative_sigma = settings.consider_relative.find( name );
        if ( absolute != settings.consider.end() || relative_sigma != settings.consider_relative.end() )
        {
            // Spec 0017 revision 2: a relative sigma is a share of the prediction's value.
            const double sigma =
                absolute != settings.consider.end() ? absolute->second : relative_sigma->second * std::abs( value.v );
            const std::size_t j = n_q + consider.size();
            value.d.resize( std::max( value.d.size(), j + 1 ) );
            value.d[j] = 1.0;
            consider.push_back( sigma );
            used[name] = sigma;
            columns.push_back( "consider:" + name );
        }
        values[described[k].name] = value.v;
        p[0].push_back( std::move( value ) );
    }
    // Spec 0026: with a mass parameter, the mass at t_p is the relative mass times its value (the OD's estimate, a
    // value given for the prediction, or the nominal one).
    if ( *start && ( *start )->scales.parameter >= 0 )
    {
        ( *start )->mass = ( *start )->relative * p[0][static_cast< std::size_t >( ( *start )->scales.parameter )];
    }
    // Spec 0019 (5): the terms with a mass act on the spacecraft as light as the arc left it.
    if ( *start && relative )
    {
        p[0] = dynamics::detail::segments_impl::lighter( p[0], ( *start )->scales, ( *start )->relative );
    }
    // Spec 0019, "Planned manoeuvres", and spec 0027: a piece after each planned impulse and in each planned burn,
    // the same parameters in all but the burns' thrust.
    auto thrusts = planned_thrusts( settings, n_q, consider, columns, model, od );
    if ( !thrusts )
    {
        return std::unexpected{ thrusts.error() };
    }
    auto planned = planned_impulses( settings, from, n_q, consider, columns, *start, &model, std::move( *thrusts ) );
    if ( !planned )
    {
        return std::unexpected{ planned.error() };
    }
    const std::vector< Tdb >& boundaries = planned->boundaries;
    const std::vector< dynamics::Impulse< math::Dynamic > >& impulses = planned->impulses;
    p.resize( boundaries.size() + 1, p[0] );
    planned_burn_values( settings, from, boundaries, planned->thrusts, p );
    const auto n = static_cast< Eigen::Index >( n_q + consider.size() );
    Eigen::MatrixXd covariance = Eigen::MatrixXd::Zero( n, n );
    const double k2 = settings.covariance_scale * settings.covariance_scale;
    const auto nq = static_cast< Eigen::Index >( n_q );
    covariance.topLeftCorner( nq, nq ) = k2 * start_covariance;
    for ( std::size_t c = 0; c < consider.size(); ++c )
    {
        const auto j = static_cast< Eigen::Index >( n_q + c );
        covariance( j, j ) = consider[c] * consider[c];
    }
    auto arc = std::visit(
        [&]( const auto& integrator )
        {
            return dynamics::propagate_segments(
                model, from, x_from, std::span< const std::vector< Global > >{ p },
                std::span< const Tdb >{ boundaries }, settings.to, integrator,
                std::span< const dynamics::Impulse< math::Dynamic > >{ impulses } );
        },
        settings.integrator );
    if ( !arc )
    {
        return std::unexpected{ arc.error() };
    }
    return Prediction{ .model = &model,
                       .od = od,
                       .t0 = t0,
                       .from = from,
                       .to = settings.to,
                       .columns = std::move( columns ),
                       .covariance = std::move( covariance ),
                       .covariance_scale = settings.covariance_scale,
                       .consider = std::move( used ),
                       .parameters = std::move( values ),
                       .manoeuvres = settings.manoeuvres,
                       .masses = std::move( planned->masses ),
                       .burns = planned_burn_results( model, settings, planned->thrusts, *arc, *start ),
                       .mass = *start ? ( *start )->mass.v : 0.0,
                       .arc = std::move( *arc ) };
}

} // namespace detail::prediction_impl

// Eqs. (2) to (4): the orbit of the OD result `od` (computed with `model`) predicted to settings.to.
[[nodiscard]] std::expected< Prediction, Error > predict(
    const dynamics::Model& model, const OdResult& od, const PredictionSettings& settings );

// A prediction's start without an OD result (spec 0021 revision 3, the start of a plan): a state at an epoch, its
// covariance, and the parameters' values by name (the others nominal); the mass at the epoch where it is not the
// model's (spec 0019 (5): after the burns of the run it continues).
// NOLINTBEGIN(readability-redundant-member-init)
struct StateStart
{
    Tdb epoch{};
    Vec6d x{ Vec6d::Zero() };
    Mat6d covariance{ Mat6d::Zero() };
    std::map< std::string, double > parameters{};
    double mass{ 0.0 }; // kg; 0: the model's
};
// NOLINTEND(readability-redundant-member-init)

// Eqs. (2) to (4) from a state: its six columns "x0[0]" to "x0[5]" carry the start's covariance; settings.from is
// the start's epoch, settings.values override the start's parameters.
[[nodiscard]] std::expected< Prediction, Error > predict_from_state(
    const dynamics::Model& model, const StateStart& start, const PredictionSettings& settings );

} // namespace lunorbit::estimation
