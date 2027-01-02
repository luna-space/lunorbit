// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Batch least-squares orbit determination from GNSS navigation fixes (spec 0015, "Estimated parameters" and
// "Estimator") and from ground stations' tracking (spec 0043), either or both, tier H: Gauss-Newton on a segmented arc
// (spec 0014), each step by the square-root information solver (srif.hpp), with a priori information, data editing (eq.
// (8)), convergence in units of the formal standard deviations, residuals, statistics and the formal covariance.
//
//   const Vec6d guess = estimation::initial_state( model, fixes, t0 ).value();  // from the fixes near t0
//   estimation::OdProblem problem{ .model = &model, .t0 = t0, .t1 = t1, .boundaries = b, .x0 = guess,
//                                  .estimated = { { .name = "Cd" }, { .name = "aT", .per_segment = true } },
//                                  .fixes = fixes };
//   const auto od = estimation::estimate( problem ).value();   // od.x0, od.parameters["aT"], od.covariance, ...
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include <Eigen/Cholesky>
#include <Eigen/Core>

#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/host/integrate.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/segments.hpp"
#include "lunorbit/dynamics/stormer_cowell.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/estimation/host/srif.hpp"
#include "lunorbit/estimation/host/tracking.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/host/dynamic.hpp"
#include "lunorbit/math/host/variables.hpp"
#include "lunorbit/time_frames/host/format.hpp"

namespace lunorbit::estimation
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

// A model parameter to estimate: one value for the arc, or one per segment, or (spec 0015 (4a)) one per step of its
// own, counted from t0, of the segments whose middle the step holds. Its initial value is also its a priori value;
// with sigma > 0, the a priori information enters eq. (5).
struct Estimated
{
    std::string name{};
    bool per_segment{ false };
    std::optional< double > value{}; // none: the model's nominal value
    double sigma{ 0.0 };             // a priori standard deviation; 0: none
    double step{ 0.0 };              // [s], with per_segment: a value per step of this length; 0: per segment
};

// The fixes' offset from the centre of mass in the RTN axes of the orbit, constant over the arc (spec 0015 (2a)): the
// antenna for an attitude that follows the orbital frame. Each component known, or estimated from rtn as the initial
// and a priori value, with an a priori standard deviation. The along-track component is nearly a phase of the orbit and
// barely observable: known, or estimated with an a priori sigma (spec 0015, increment 4).
struct AntennaOffset
{
    Vec3d rtn{ Vec3d::Zero() };        // km
    std::array< bool, 3 > estimated{}; // R, T, N
    Vec3d sigma{ Vec3d::Zero() };      // km; 0: none

    [[nodiscard]] bool any_estimated() const noexcept { return estimated[0] || estimated[1] || estimated[2]; }
};

// Spec 0019: an impulsive manoeuvre at an epoch inside the arc, dv in the RTN axes of the state before it [km/s]:
// applied as known, or estimated from dv as the initial and a priori value, with a priori standard deviations.
// The burn's mass change (spec 0019 (3), (4)), one of the two or neither: delta_mass, the propellant spent as
// reported (negative), or specific_impulse, with which the rocket equation gives it from the burn's own dv.
struct Manoeuvre
{
    Tdb epoch{};
    Vec3d delta_v{ Vec3d::Zero() };
    Vec3d sigma{ Vec3d::Zero() }; // km/s; 0: none
    bool estimated{ true };
    double delta_mass{ 0.0 };       // kg, negative; 0: none
    double specific_impulse{ 0.0 }; // s; 0: none
    bool rtn{ true };               // dv in the RTN axes of the state before the burn; false: in ICRF (spec 0027)

    [[nodiscard]] bool changes_mass() const noexcept { return delta_mass != 0.0 || specific_impulse != 0.0; }
};

// Spec 0027 (increment 3b): a level of a finite burn's thrust until an epoch (the profile); the last runs to the end.
struct BurnLevel
{
    Tdb until{};
    double level{ 1.0 };
};

// Spec 0027 (increment 3b): a finite burn, a thrust over [start, end] inside the arc through three parameters of the
// model (a thrust term's components, in its frame), which the burn sets in its segments to its thrust times each
// segment's level; outside the burns they stay zero. The thrust [kN] estimated, from `thrust` as the initial and a
// priori value with `sigma`, or applied as given. Its start, end and levels' epochs become segment boundaries.
struct FiniteBurn
{
    Tdb start{};
    Tdb end{};
    std::array< std::size_t, 3 > parameters{}; // the model's parameters of the thrust's components
    std::vector< BurnLevel > levels{};         // the profile; empty: level 1 throughout
    Vec3d thrust{ Vec3d::Zero() };             // kN
    Vec3d sigma{ Vec3d::Zero() };              // kN; 0: none
    bool estimated{ true };
    // Spec 0027 (9), in a prediction only: the OD result's burn whose part in the arc this part continues; its thrust
    // is that burn's (where estimated, with its columns of q), and `thrust` and `sigma` are used only where it was
    // applied as given.
    std::optional< std::size_t > continues{};
};

// A finite burn as estimated (or applied): its thrust, the formal sigma and |F| / sigma per component; the mass before
// and after it [kg], the propellant it spent, and its velocity change along its thrust [km/s] (the rocket equation).
struct BurnResult
{
    Tdb start{};
    Tdb end{};
    Vec3d thrust{ Vec3d::Zero() };
    Vec3d sigma{ Vec3d::Zero() };
    Vec3d significance{ Vec3d::Zero() };
    bool estimated{ true };
    bool inertial{ false }; // the thrust's frame: ICRF; false: RTN
    double mass_before{ 0.0 };
    double mass_after{ 0.0 };
    double propellant{ 0.0 };
    double delta_v{ 0.0 };
};

// A manoeuvre as estimated (or applied): dv, its formal sigma and |dv| / sigma per component; the mass change and
// the mass after the burn where the arc models one (spec 0019 (3), (4)), else 0.
struct ManoeuvreResult
{
    Tdb epoch{};
    Vec3d delta_v{ Vec3d::Zero() };
    Vec3d sigma{ Vec3d::Zero() };
    Vec3d significance{ Vec3d::Zero() };
    bool estimated{ true };
    double delta_mass{ 0.0 }; // kg
    double mass{ 0.0 };       // kg
};

// The mass change of a burn and the mass after it [kg] (spec 0019 (3), (4)); 0 and 0: no mass is modelled.
struct MassChange
{
    double delta_mass{ 0.0 };
    double mass{ 0.0 };
};

// Spec 0019 (4): the standard acceleration of gravity that defines the specific impulse [km/s^2].
inline constexpr double standard_gravity = 9.80665e-3;

// A manoeuvre's mass change as given: delta_mass negative or 0, specific_impulse positive or 0, not both. The
// message, or nothing.
[[nodiscard]] std::optional< std::string > mass_change_problem( const Manoeuvre& m );

// The mass after a burn from the mass before it and the burn's mass ratio: the sum with a mass change reported
// (spec 0019 (3)), which keeps a round report round, else the product (4).
template< class T >
[[nodiscard]] T mass_after( const Manoeuvre& m, const T& mass, const T& ratio )
{
    return m.delta_mass != 0.0 ? T{ mass + m.delta_mass } : T{ mass * ratio };
}

// Spec 0019 (3), (4): the mass after the burn over the mass before it, `mass` [kg], with the columns of dv (4) and
// of the mass. At dv = 0 the rocket equation spends nothing, and its derivative is taken as 0.
[[nodiscard]] inline std::expected< math::Dual< double, math::Dynamic >, Error > mass_ratio(
    const Manoeuvre& m, const Vec3< math::Dual< double, math::Dynamic > >& dv,
    const math::Dual< double, math::Dynamic >& mass )
{
    using Global = math::Dual< double, math::Dynamic >;
    if ( m.delta_mass != 0.0 )
    {
        if ( !( mass.v + m.delta_mass > 0.0 ) )
        {
            return std::unexpected{ Error{
                .component = "estimation.od",
                .message = std::format( "a mass change of {} kg from a mass of {} kg", m.delta_mass, mass.v ) } };
        }
        return ( mass + m.delta_mass ) / mass;
    }
    const Global square = dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2];
    if ( square.v == 0.0 )
    {
        return Global{ 1.0 };
    }
    return exp( -sqrt( square ) / ( standard_gravity * m.specific_impulse ) );
}

// The position residuals of the fixes used in one segment, in the orbit's RTN axes (spec 0019, "Detection").
struct SegmentStatistics
{
    Tdb start{};
    Tdb end{};
    std::size_t fixes{ 0 };
    Vec3d residual_rms_rtn{ Vec3d::Zero() };
    Vec3d residual_mean_rtn{ Vec3d::Zero() };
};

struct OdProblem
{
    const dynamics::Model* model{ nullptr }; // must outlive the result
    Tdb t0{};
    Tdb t1{};
    std::vector< Tdb > boundaries{};        // interior segment boundaries (spec 0014), increasing
    Vec6d x0{ Vec6d::Zero() };              // initial (and a priori) state at t0 in ICRF [km, km/s]
    Vec6d x0_sigma{ Vec6d::Zero() };        // a priori standard deviations; 0: none
    std::optional< Mat6d > x0_covariance{}; // a full a priori covariance instead (spec 0018 (1)); not with x0_sigma
    std::vector< Estimated > estimated{};   // the model parameters to estimate; the others stay nominal
    FixSet fixes{};
    AntennaOffset antenna{};
    std::vector< Manoeuvre > manoeuvres{}; // spec 0019; their epochs become boundaries
    std::vector< FiniteBurn > burns{};     // spec 0027; their epochs become boundaries
    Tracking tracking{};                   // spec 0043: beside the fixes, or alone
    std::vector< TrackingBias > biases{};  // of the tracking, one a station and kind at most
    TideRaisersAt raisers{};               // the Moon and the Sun, where the tracking's stations move with the tide
    std::function< StateAt( StateAt ) > geocentric{}; // the arc's states as the Earth's stations see them, asked where
                                                      // the dynamics' centre is another body (Geocentre::seen)
};

using Integrator = std::variant< dynamics::Options, dynamics::StormerCowellSettings >;

struct OdSettings
{
    Integrator integrator{ dynamics::Options{} };
    int max_iterations{ 20 };     // anew where the tracking's edits are reviewed (spec 0043), three times at most
    double epsilon{ 1e-2 };       // eq. (7); above the integration's noise in steps (spec 0015)
    bool use_velocities{ false }; // fit the fixes' velocities as well (they need sigma_v > 0)
    double edit{ 4.0 };           // eq. (8): k; 0: no editing
    int edit_iterations{ 3 };     // revision 8: linearisations after the first that decide the edits; then frozen
    double edit_cap{ 0.1 };       // revision 8: the largest share of the fixes edited; 0: no cap
    Eigen::Index batch_rows{ 1000 };
};

// One Gauss-Newton iteration: at its linearisation point, the weighted RMS of the measurements used and how many are
// edited; its step, eq. (7).
struct Iteration
{
    double rms{ 0.0 };
    std::size_t edited{ 0 };
    double step{ 0.0 };
};

// Spec 0043: a tracking measurement on the estimated orbit: y - h less the bias, in its kind's unit; the elevation it
// was seen at [rad]; false: edited, eq. (8) within its kind.
struct TrackingResidual
{
    double residual{ 0.0 };
    double elevation{ 0.0 };
    bool used{ true };
};

// A bias as estimated (or applied), with its formal sigma.
struct TrackingBiasResult
{
    std::string station{};
    TrackingKind kind{ TrackingKind::Range };
    double value{ 0.0 };
    double sigma{ 0.0 };
    bool estimated{ true };
};

struct OdResult
{
    std::vector< std::string > columns{}; // x0[0] .. x0[5], the estimated parameters (aT[k] per
                                          // segment), antenna[R/T/N], the burns' and the manoeuvres',
                                          // bias[STATION.KIND]
    Eigen::VectorXd q{};
    Vec6d x0{ Vec6d::Zero() };
    Vec3d antenna{ Vec3d::Zero() };              // the fixes' offset in RTN, eq. (2a) [km]: estimated, or the known one
    std::vector< Tdb > boundaries{};             // the segment boundaries as used (the manoeuvres' epochs merged)
    std::vector< ManoeuvreResult > manoeuvres{}; // spec 0019
    std::vector< BurnResult > burns{};           // spec 0027
    std::vector< SegmentStatistics > segments{}; // per segment
    std::map< std::string, std::vector< double > > parameters{}; // by name: one value, or one per segment or step
    // Spec 0015 (4a): for a parameter with steps of its own, the number of its value in each segment.
    std::map< std::string, std::vector< std::size_t > > steps{};
    Eigen::MatrixXd covariance{};         // formal, of q
    std::vector< Vec6d > residuals{};     // per fix, y - h in ITRF [km, km/s]; velocities 0 when not fitted
    std::vector< Vec3d > residuals_rtn{}; // the position residuals in the RTN axes of the estimated orbit
    std::vector< bool > used{};           // per fix: false when edited, eq. (8)
    std::size_t edited{ 0 };              // fixes and tracking measurements edited
    double edit_threshold{ 0.0 };         // eq. (8): k max( 1, s ); infinite without editing
    bool converged{ true };               // revision 8: false after max_iterations without convergence
    double rms{ 0.0 };                    // weighted RMS of the fitted components (1: as their sigma)
    double variance_factor{ 0.0 };        // J( q ) / ( m - n + n_a )
    std::size_t measurements{ 0 };        // fitted components m (of the fixes and the tracking used)
    int iterations{ 0 };                  // Gauss-Newton steps
    std::vector< Iteration > history{};
    std::vector< TrackingResidual > tracking{}; // spec 0043: per tracking measurement
    std::vector< TrackingBiasResult > biases{};
    std::array< double, tracking_kinds.size() > tracking_thresholds{}; // eq. (8) by kind; infinite without editing
    dynamics::SegmentedArc< math::Dynamic, false > arc{};              // the estimated orbit (values and columns of q)
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::od_impl
{

using Global = math::Dual< double, math::Dynamic >;

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "estimation.od", .message = std::move( message ) };
}

// The columns of q (eq. (4)): x0, then each estimated parameter in the model's order (one column, or one per segment),
// with the column scales of spec 0015 and the a priori standard deviations.
struct Layout
{
    struct Parameter
    {
        std::size_t index{ 0 };  // the model parameter
        Eigen::Index first{ 0 }; // its first column
        Eigen::Index count{ 1 }; // 1, or the number of segments, or of its own steps
        const Estimated* estimated{ nullptr };
    };
    std::vector< std::string > names;
    std::vector< Parameter > parameters;
    std::array< Eigen::Index, 3 > antenna{ -1, -1, -1 }; // the column of each offset component; -1: known
    std::vector< Eigen::Index > manoeuvres;              // the first of the three columns of each manoeuvre; -1: known
    std::vector< Eigen::Index > burns;                   // the first of the three columns of each burn; -1: known
    std::vector< Eigen::Index > biases;                  // the column of each tracking bias; -1: known
    Eigen::VectorXd scale;          // column j of the scaled problem is column j of q times scale[j]
    Eigen::VectorXd sigma;          // a priori; 0: none
    Eigen::VectorXd prior;          // a priori values
    std::optional< Mat6d > x0_root; // L^-1 of the a priori covariance of x0, spec 0018 (1); none: x0_sigma
};

// Spec 0019: the manoeuvres' epochs increase inside the arc, their values are finite, and a mass change is one the
// model can take (eqs. (3) to (5)).
[[nodiscard]] inline std::expected< void, Error > check_manoeuvres( const OdProblem& p )
{
    for ( std::size_t k = 0; k < p.manoeuvres.size(); ++k )
    {
        const Manoeuvre& m = p.manoeuvres[k];
        if ( !( p.t0 < m.epoch ) || !( m.epoch < p.t1 ) || ( k > 0 && !( p.manoeuvres[k - 1].epoch < m.epoch ) ) )
        {
            return std::unexpected{ error(
                std::format( "manoeuvre {} at {}: epochs must increase inside the arc", k, m.epoch ) ) };
        }
        if ( !m.delta_v.allFinite() || !( m.sigma.array() >= 0.0 ).all() )
        {
            return std::unexpected{ error( std::format( "manoeuvre {}: dv must be finite, sigmas not negative", k ) ) };
        }
        if ( const auto problem = mass_change_problem( m ) )
        {
            return std::unexpected{ error( std::format( "manoeuvre {}: {}", k, *problem ) ) };
        }
        if ( m.changes_mass() )
        {
            if ( const auto scales = dynamics::mass_scales( *p.model ); !scales )
            {
                return std::unexpected{ error(
                    std::format( "manoeuvre {} changes the mass: {}", k, scales.error().message ) ) };
            }
        }
    }
    return {};
}

// Spec 0027: the thrust term whose three parameters a burn sets; null: none.
[[nodiscard]] inline const dynamics::ForceTerm* thrust_term( const dynamics::Model& model, const FiniteBurn& b )
{
    for ( const dynamics::ForceTerm& term : model.view().terms )
    {
        if ( term.kind != dynamics::ForceKind::Thrust )
        {
            continue;
        }
        bool same = true;
        for ( std::size_t c = 0; c < 3; ++c )
        {
            same = same && std::cmp_equal( term.thrust.parameters[c], b.parameters[c] );
        }
        if ( same )
        {
            return &term;
        }
    }
    return nullptr;
}

// Spec 0027: a burn's profile: increasing epochs inside it, the last at its end, finite levels not negative.
[[nodiscard]] inline std::optional< std::string > level_problem( const FiniteBurn& b )
{
    for ( std::size_t i = 0; i < b.levels.size(); ++i )
    {
        const BurnLevel& v = b.levels[i];
        const Tdb& before = i == 0 ? b.start : b.levels[i - 1].until;
        if ( !( before < v.until ) || b.end < v.until || !std::isfinite( v.level ) || v.level < 0.0 )
        {
            return "its levels' epochs must increase inside it, and its levels be finite and not negative";
        }
    }
    if ( !b.levels.empty() && !( b.levels.back().until == b.end ) )
    {
        return "its last level must run to its end";
    }
    return std::nullopt;
}

// Spec 0027: a burn's parameters are a thrust term's three, nominal zero and not estimated as parameters.
[[nodiscard]] inline std::optional< std::string > burn_parameters_problem( const OdProblem& p, const FiniteBurn& b )
{
    if ( thrust_term( *p.model, b ) == nullptr )
    {
        return "its parameters are not a thrust term's three";
    }
    const auto& described = p.model->description().parameters;
    for ( const std::size_t i : b.parameters )
    {
        if ( described[i].value != 0.0 || std::ranges::count( p.estimated, described[i].name, &Estimated::name ) > 0 )
        {
            return std::format(
                "parameter '{}' is the burns': nominal zero, not estimated as a parameter", described[i].name );
        }
    }
    return std::nullopt;
}

// Spec 0027: the burns lie inside the arc in order without overlap, each through a thrust term's three parameters
// (nominal zero, not estimated as parameters), with no impulse inside it; the model has a mass parameter.
[[nodiscard]] inline std::expected< void, Error > check_burns( const OdProblem& p )
{
    if ( p.burns.empty() )
    {
        return {};
    }
    if ( p.model->view().mass_parameter < 0 )
    {
        return std::unexpected{ error( "finite burns need the model's mass parameter" ) };
    }
    for ( std::size_t k = 0; k < p.burns.size(); ++k )
    {
        const FiniteBurn& b = p.burns[k];
        const auto fail = [k]( const std::string& why )
        { return std::unexpected{ error( std::format( "burn {}: {}", k, why ) ) }; };
        if ( b.start < p.t0 || !( b.start < b.end ) || p.t1 < b.end || ( k > 0 && b.start < p.burns[k - 1].end ) )
        {
            return fail( "burns must lie inside the arc, in order, without overlap" );
        }
        if ( const auto problem = level_problem( b ) )
        {
            return fail( *problem );
        }
        if ( !b.thrust.allFinite() || !( b.sigma.array() >= 0.0 ).all() )
        {
            return fail( "its thrust must be finite, its sigmas not negative" );
        }
        if ( const auto problem = burn_parameters_problem( p, b ) )
        {
            return fail( *problem );
        }
        if ( std::ranges::any_of(
                 p.manoeuvres, [&]( const Manoeuvre& m ) { return b.start < m.epoch && m.epoch < b.end; } ) )
        {
            return fail( "an impulse inside it" );
        }
    }
    return {};
}

// Spec 0043: the biases are of the tracking's stations, one a station and kind, finite, their sigmas not negative.
[[nodiscard]] inline std::expected< void, Error > check_biases( const OdProblem& p )
{
    for ( std::size_t k = 0; k < p.biases.size(); ++k )
    {
        const TrackingBias& b = p.biases[k];
        if ( b.station >= p.tracking.stations.size() )
        {
            return std::unexpected{ error(
                std::format( "bias {}: station {} of {}", k, b.station, p.tracking.stations.size() ) ) };
        }
        const auto name = std::format( "{}.{}", p.tracking.stations[b.station].name, tracking_kind_name( b.kind ) );
        if ( !std::isfinite( b.value ) || !( b.sigma >= 0.0 ) || !std::isfinite( b.sigma ) )
        {
            return std::unexpected{ error(
                std::format( "the bias of {}: a finite value, and a sigma not negative", name ) ) };
        }
        for ( std::size_t j = 0; j < k; ++j )
        {
            if ( p.biases[j].station == b.station && p.biases[j].kind == b.kind )
            {
                return std::unexpected{ error( std::format( "the bias of {} given twice", name ) ) };
            }
        }
    }
    return {};
}

// The estimated parameters exist, once each, with sigma >= 0.
[[nodiscard]] inline std::expected< void, Error > check_estimated( const OdProblem& p )
{
    for ( const Estimated& e : p.estimated )
    {
        if ( !p.model->parameter_index( e.name ) )
        {
            return std::unexpected{ error( std::format( "'{}' is not a parameter of the model", e.name ) ) };
        }
        if ( std::ranges::count( p.estimated, e.name, &Estimated::name ) > 1 )
        {
            return std::unexpected{ error( std::format( "parameter '{}' estimated twice", e.name ) ) };
        }
        if ( !( e.sigma >= 0.0 ) )
        {
            return std::unexpected{ error( std::format( "parameter '{}': sigma must not be negative", e.name ) ) };
        }
        if ( !( e.step >= 0.0 ) || !std::isfinite( e.step ) || ( e.step > 0.0 && !e.per_segment ) )
        {
            return std::unexpected{ error(
                std::format(
                    "parameter '{}': a step is a positive time and needs per_segment (a value per step of the "
                    "segments)",
                    e.name ) ) };
        }
    }
    if ( !p.antenna.rtn.allFinite() || !( p.antenna.sigma.array() >= 0.0 ).all() )
    {
        return std::unexpected{ error( "antenna: the offset must be finite and its sigmas not negative" ) };
    }
    if ( p.x0_covariance && ( p.x0_sigma.array() > 0.0 ).any() )
    {
        return std::unexpected{ error( "x0_covariance and x0_sigma: one or the other" ) };
    }
    if ( auto ok = check_manoeuvres( p ); !ok )
    {
        return ok;
    }
    if ( auto ok = check_biases( p ); !ok )
    {
        return ok;
    }
    return check_burns( p );
}

// Spec 0018 (1): L^-1 for P_a = L L^T.
[[nodiscard]] inline std::expected< Mat6d, Error > covariance_root( const Mat6d& p )
{
    if ( !p.allFinite() || ( p - p.transpose() ).cwiseAbs().maxCoeff() > 1e-12 * p.cwiseAbs().maxCoeff() )
    {
        return std::unexpected{ error( "x0_covariance must be finite and symmetric" ) };
    }
    const Eigen::LLT< Mat6d > llt( p );
    if ( llt.info() != Eigen::Success )
    {
        return std::unexpected{ error( "x0_covariance is not positive definite" ) };
    }
    return Mat6d{ llt.matrixL().solve( Mat6d::Identity() ) };
}

// The scale of a parameter's column: its a priori sigma, else its value's magnitude, else 1.
[[nodiscard]] inline double column_scale( double sigma, double value ) noexcept
{
    if ( sigma > 0.0 )
    {
        return sigma;
    }
    return value != 0.0 ? std::abs( value ) : 1.0;
}

// The columns of q as they are laid out: names, scales, a priori sigmas and values.
struct ColumnList
{
    std::vector< std::string > names;
    std::vector< double > scale;
    std::vector< double > sigma;
    std::vector< double > prior;

    // Adds a column; its index.
    Eigen::Index add( std::string name, double column_scale, double column_sigma, double column_prior )
    {
        names.push_back( std::move( name ) );
        scale.push_back( column_scale );
        sigma.push_back( column_sigma );
        prior.push_back( column_prior );
        return static_cast< Eigen::Index >( names.size() ) - 1;
    }
};

// The columns of the estimated model parameters, in the model's order (one, or one per segment, or one per step of
// the parameter's own: spec 0015 (4a)).
inline void parameter_columns(
    const OdProblem& p, std::size_t segments, std::span< const dynamics::ParameterSteps > steps, Layout& l,
    ColumnList& c )
{
    const auto& described = p.model->description().parameters;
    for ( std::size_t k = 0; k < described.size(); ++k )
    {
        const auto e = std::ranges::find( p.estimated, described[k].name, &Estimated::name );
        if ( e == p.estimated.end() )
        {
            continue;
        }
        const double value = e->value.value_or( p.model->parameters()[k] );
        const auto own = std::ranges::find( steps, e->name, &dynamics::ParameterSteps::name );
        const std::size_t per_arc = e->per_segment ? segments : 1;
        const auto count = static_cast< Eigen::Index >( own != steps.end() ? own->count() : per_arc );
        l.parameters.push_back(
            { .index = k, .first = static_cast< Eigen::Index >( c.names.size() ), .count = count, .estimated = &*e } );
        for ( Eigen::Index s = 0; s < count; ++s )
        {
            c.add(
                e->per_segment ? std::format( "{}[{}]", e->name, s ) : e->name, column_scale( e->sigma, value ),
                e->sigma, value );
        }
    }
}

// The columns of the antenna's estimated components (spec 0015 (2a)).
inline void antenna_columns( const OdProblem& p, Layout& l, ColumnList& c )
{
    for ( int i = 0; i < 3; ++i )
    {
        if ( p.antenna.estimated[static_cast< std::size_t >( i )] )
        {
            l.antenna[static_cast< std::size_t >( i )] = c.add(
                std::format( "antenna[{}]", "RTN"[i] ), p.antenna.sigma[i] > 0.0 ? p.antenna.sigma[i] : 1e-3,
                p.antenna.sigma[i], p.antenna.rtn[i] ); // 1 m
        }
    }
}

// Spec 0019 (2): three columns per estimated manoeuvre.
// Spec 0027: the three thrust components of each estimated burn, in its term's frame [kN].
inline void burn_columns( const OdProblem& p, Layout& l, ColumnList& c )
{
    for ( std::size_t k = 0; k < p.burns.size(); ++k )
    {
        const FiniteBurn& b = p.burns[k];
        l.burns.push_back( b.estimated ? static_cast< Eigen::Index >( c.names.size() ) : -1 );
        if ( !b.estimated )
        {
            continue;
        }
        const dynamics::ForceTerm* term = thrust_term( *p.model, b );
        const char* axes = term != nullptr && term->thrust.inertial ? "xyz" : "RTN";
        for ( int i = 0; i < 3; ++i )
        {
            c.add(
                std::format( "burn[{}][{}]", k, axes[i] ), b.sigma[i] > 0.0 ? b.sigma[i] : 1e-4, b.sigma[i],
                b.thrust[i] ); // 0.1 N
        }
    }
}

inline void manoeuvre_columns( const OdProblem& p, Layout& l, ColumnList& c )
{
    for ( std::size_t k = 0; k < p.manoeuvres.size(); ++k )
    {
        const Manoeuvre& m = p.manoeuvres[k];
        l.manoeuvres.push_back( m.estimated ? static_cast< Eigen::Index >( c.names.size() ) : -1 );
        if ( !m.estimated )
        {
            continue;
        }
        for ( int i = 0; i < 3; ++i )
        {
            c.add(
                std::format( "dv[{}][{}]", k, ( m.rtn ? "RTN" : "xyz" )[i] ), m.sigma[i] > 0.0 ? m.sigma[i] : 1e-5,
                m.sigma[i],
                m.delta_v[i] ); // 1 cm/s
        }
    }
}

// Spec 0043: a column per estimated bias, after every column of the propagation's variables, which the orbit's partials
// have: a bias is a measurement's alone.
inline void bias_columns( const OdProblem& p, Layout& l, ColumnList& c )
{
    for ( const TrackingBias& b : p.biases )
    {
        if ( !b.estimated )
        {
            l.biases.push_back( -1 );
            continue;
        }
        double scale = 1e-4; // an angle's [rad]
        if ( b.kind == TrackingKind::Range || b.kind == TrackingKind::RangeOneWay )
        {
            scale = 1e-2; // 10 m
        }
        else if ( b.kind == TrackingKind::RangeRate )
        {
            scale = 1e-6; // 1 mm/s
        }
        l.biases.push_back( c.add(
            std::format( "bias[{}.{}]", p.tracking.stations[b.station].name, tracking_kind_name( b.kind ) ),
            b.sigma > 0.0 ? b.sigma : scale, b.sigma, b.value ) );
    }
}

[[nodiscard]] inline std::expected< Layout, Error > layout(
    const OdProblem& p, std::size_t segments, std::span< const dynamics::ParameterSteps > steps = {} )
{
    if ( auto ok = check_estimated( p ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    Layout l;
    ColumnList c;
    for ( int i = 0; i < 6; ++i )
    {
        c.add( std::format( "x0[{}]", i ), i < 3 ? 1.0 : 1e-3, p.x0_sigma[i], p.x0[i] ); // 1 km, 1 m/s
    }
    parameter_columns( p, segments, steps, l, c );
    antenna_columns( p, l, c );
    burn_columns( p, l, c );
    manoeuvre_columns( p, l, c );
    bias_columns( p, l, c );
    const auto vec = []( const std::vector< double >& v )
    {
        return Eigen::VectorXd{ Eigen::Map< const Eigen::VectorXd >(
            v.data(), static_cast< Eigen::Index >( v.size() ) ) };
    };
    l.names = std::move( c.names );
    l.scale = vec( c.scale );
    l.sigma = vec( c.sigma );
    l.prior = vec( c.prior );
    if ( p.x0_covariance )
    {
        auto root = covariance_root( *p.x0_covariance );
        if ( !root )
        {
            return std::unexpected{ root.error() };
        }
        l.x0_root = *root;
    }
    return l;
}

// What a linearisation at q gives: the information array of eq. (6) in scaled columns, the residuals and the arc.
struct Linearisation
{
    Srif srif;
    std::vector< Vec6d > residuals;
    std::vector< bool > used;
    std::size_t edited{ 0 };
    double threshold{ 0.0 };
    double measured_sum{ 0.0 }; // the first sum of eq. (5), over the fixes and the tracking used
    double prior_sum{ 0.0 };    // the second
    std::size_t measurements{ 0 };
    std::vector< TrackingResidual > tracking; // spec 0043
    std::array< double, tracking_kinds.size() > tracking_thresholds{};
    dynamics::SegmentedArc< math::Dynamic, false > arc;

    [[nodiscard]] double rms() const
    {
        return measurements > 0 ? std::sqrt( measured_sum / static_cast< double >( measurements ) ) : 0.0;
    }

    // Whether another linearisation edits the same measurements.
    [[nodiscard]] bool same_edits( const Linearisation& o ) const
    {
        return used == o.used &&
               std::ranges::equal( tracking, o.tracking, {}, &TrackingResidual::used, &TrackingResidual::used );
    }
};

// Eq. (8): the median of e for Gaussian errors at their sigma, sqrt( median( chi^2_d ) / d ) for d = 1, 3 and 6
// (SciPy's chi2.median).
inline constexpr double median_e1 = 0.6744897501960817;
inline constexpr double median_e3 = 0.8880641651696379;
inline constexpr double median_e6 = 0.9441151613589589;

// Eq. (8): the threshold k max( 1, s ), s = median( e ) / m_d, from the normalised residuals of all fixes; infinite
// for k = 0.
[[nodiscard]] inline double edit_threshold( std::vector< double > e, double k, int components )
{
    if ( !( k > 0.0 ) || e.empty() )
    {
        return std::numeric_limits< double >::infinity();
    }
    const auto middle = e.begin() + static_cast< std::ptrdiff_t >( e.size() / 2 );
    std::ranges::nth_element( e, middle );
    double of_gaussian = median_e6;
    if ( components == 1 )
    {
        of_gaussian = median_e1;
    }
    else if ( components == 3 )
    {
        of_gaussian = median_e3;
    }
    const double s = *middle / of_gaussian;
    return k * std::max( 1.0, s );
}

// The checked inputs of an estimation: the fixes' TDB epochs and ITRF maps, and the layout.
struct Prepared
{
    std::vector< Tdb > tau;
    std::vector< ItrfMap > maps;
    Layout layout;
    std::size_t segments{ 1 };
    std::vector< Tdb > boundaries;                 // the problem's, the manoeuvres' epochs merged in (spec 0019)
    std::vector< std::size_t > manoeuvre_boundary; // the boundary of each manoeuvre
    std::vector< dynamics::ParameterSteps > steps; // spec 0015 (4a): the parameters with steps of their own
    std::vector< std::int32_t > burn_of_segment;   // spec 0027: the burn each segment lies in; -1: none
    std::vector< double > level_of_segment;        // and its level there
};

// Spec 0015 (4a): the value's number in each segment, for each estimated parameter with a step of its own.
[[nodiscard]] inline std::vector< dynamics::ParameterSteps > parameter_steps(
    const OdProblem& p, std::span< const Tdb > boundaries )
{
    std::vector< dynamics::ParameterSteps > out;
    for ( const Estimated& e : p.estimated )
    {
        if ( e.per_segment && e.step > 0.0 )
        {
            out.push_back(
                { .name = e.name, .of_segment = dynamics::steps_of_segments( p.t0, boundaries, p.t1, e.step ) } );
        }
    }
    return out;
}

// A boundary this close to a manoeuvre's epoch is the manoeuvre's (spec 0019): boundaries spaced in TDB from t0 and
// a manoeuvre's epoch given in GPS time differ by the periodic part of TDB - TT, microseconds over a day.
inline constexpr double manoeuvre_boundary_tolerance = 1e-3; // [s]

// Spec 0019, spec 0027: the epochs the arc must break at: each manoeuvre's, and each finite burn's start, end and
// levels' epochs strictly inside the arc.
[[nodiscard]] inline std::vector< Tdb > event_epochs( const OdProblem& p )
{
    std::vector< Tdb > out;
    out.reserve( p.manoeuvres.size() + 2 * p.burns.size() );
    for ( const Manoeuvre& m : p.manoeuvres )
    {
        out.push_back( m.epoch );
    }
    for ( const FiniteBurn& b : p.burns )
    {
        out.push_back( b.start );
        out.push_back( b.end );
        for ( const BurnLevel& v : b.levels )
        {
            out.push_back( v.until );
        }
    }
    std::erase_if( out, [&]( const Tdb& t ) { return !( p.t0 < t ) || !( t < p.t1 ); } );
    return out;
}

// Spec 0027: the burn each segment lies in (-1: none) and its level there, by the segment's middle.
inline void burn_segments( const OdProblem& p, Prepared& out )
{
    out.burn_of_segment.assign( out.segments, -1 );
    out.level_of_segment.assign( out.segments, 0.0 );
    for ( std::size_t i = 0; i < out.segments; ++i )
    {
        const Tdb a = i == 0 ? p.t0 : out.boundaries[i - 1];
        const Tdb b = i < out.boundaries.size() ? out.boundaries[i] : p.t1;
        const Tdb middle = a + time_frames::Duration::nearest( 0.5 * ( b - a ).to_seconds() ).value();
        for ( std::size_t k = 0; k < p.burns.size(); ++k )
        {
            const FiniteBurn& burn = p.burns[k];
            if ( middle < burn.start || !( middle < burn.end ) )
            {
                continue;
            }
            out.burn_of_segment[i] = static_cast< std::int32_t >( k );
            const auto level =
                std::ranges::find_if( burn.levels, [&]( const BurnLevel& v ) { return middle < v.until; } );
            out.level_of_segment[i] = level == burn.levels.end() ? 1.0 : level->level;
        }
    }
}

// Spec 0019, spec 0027: the boundaries with the manoeuvres' and the burns' epochs merged in, each manoeuvre's boundary
// index, and the burn of each segment. A boundary within the tolerance of such an epoch gives way to it, which stays
// exact.
inline void merge_manoeuvres( const OdProblem& p, Prepared& out )
{
    const std::vector< Tdb > events = event_epochs( p );
    out.boundaries.clear();
    for ( const Tdb& b : p.boundaries )
    {
        const bool at_an_event = std::ranges::any_of(
            events,
            [&]( const Tdb& e ) { return std::abs( ( b - e ).to_seconds() ) <= manoeuvre_boundary_tolerance; } );
        if ( !at_an_event )
        {
            out.boundaries.push_back( b );
        }
    }
    for ( const Tdb& e : events )
    {
        if ( std::ranges::find( out.boundaries, e ) == out.boundaries.end() )
        {
            out.boundaries.push_back( e );
        }
    }
    std::ranges::sort( out.boundaries );
    for ( const Manoeuvre& m : p.manoeuvres )
    {
        out.manoeuvre_boundary.push_back(
            static_cast< std::size_t >( std::ranges::find( out.boundaries, m.epoch ) - out.boundaries.begin() ) );
    }
    out.segments = out.boundaries.size() + 1;
    burn_segments( p, out );
}

// What is wrong with the problem as given.
[[nodiscard]] inline std::optional< Error > problem_with( const OdProblem& p, const OdSettings& s )
{
    if ( p.model == nullptr )
    {
        return error( "no model" );
    }
    if ( p.model->earth_orientation().count == 0 )
    {
        return error(
            p.fixes.epochs.empty() && !p.tracking.measurements.empty()
                ? "the model needs earth_orientation for the stations' places"
                : "the model needs earth_orientation for fixes in ITRF" );
    }
    if ( !( p.t0 < p.t1 ) )
    {
        return error( std::format( "t0 {} is not before t1 {}", p.t0, p.t1 ) );
    }
    const FixSet& f = p.fixes;
    if ( f.positions.size() != f.epochs.size() || ( !f.velocities.empty() && f.velocities.size() != f.epochs.size() ) )
    {
        return error( "the fixes have different numbers of epochs, positions and velocities" );
    }
    if ( f.epochs.empty() && p.tracking.measurements.empty() )
    {
        return error( "no measurements: neither fixes nor tracking" );
    }
    if ( const auto e = tracking_problem( p.tracking ) )
    {
        return e;
    }
    if ( p.tracking.station_tides && !p.raisers )
    {
        return error( "the stations' tide needs the Moon and the Sun (the raisers)" );
    }
    const auto& d = p.model->description();
    const auto center = std::ranges::find( d.bodies, d.dynamics.center, &dynamics::BodyDescription::name );
    if ( center != d.bodies.end() && center->naif_id != 399 )
    {
        if ( !f.epochs.empty() )
        {
            return error(
                std::format(
                    "the dynamics' centre is '{}': a receiver's fixes are the Earth's, and so is the orbit they "
                    "determine",
                    center->name ) );
        }
        if ( !p.geocentric )
        {
            return error(
                std::format(
                    "the dynamics' centre is '{}': its orbit from the Earth is asked for (OdProblem::geocentric)",
                    center->name ) );
        }
    }
    if ( !f.epochs.empty() &&
         ( !( f.sigma_r > 0.0 ) || ( s.use_velocities && ( f.velocities.empty() || !( f.sigma_v > 0.0 ) ) ) ) )
    {
        return error( "sigma_r (and, fitting velocities, the velocities and sigma_v) must be given" );
    }
    return std::nullopt;
}

[[nodiscard]] inline std::expected< Prepared, Error > prepare( const OdProblem& p, const OdSettings& s )
{
    if ( const auto e = problem_with( p, s ) )
    {
        return std::unexpected{ *e };
    }
    const auto table = p.model->earth_orientation();
    const FixSet& f = p.fixes;
    Prepared out;
    merge_manoeuvres( p, out );
    for ( std::size_t i = 0; i < f.epochs.size(); ++i )
    {
        const Tdb tau = tdb_of( f.epochs[i] );
        if ( tau < p.t0 || p.t1 < tau )
        {
            return std::unexpected{ error(
                std::format(
                    "fix {} at {} is outside the arc, {} to {}; keep those inside it (fixes_within; in Python, "
                    "fixes.within( start, end ))",
                    i, f.epochs[i], p.t0, p.t1 ) ) };
        }
        auto map = itrf_map( table, tau );
        if ( !map )
        {
            return std::unexpected{ map.error() };
        }
        out.tau.push_back( tau );
        out.maps.push_back( *map );
    }
    out.steps = parameter_steps( p, out.boundaries );
    auto l = layout( p, out.segments, out.steps );
    if ( !l )
    {
        return std::unexpected{ l.error() };
    }
    out.layout = std::move( *l );
    return out;
}

// Eq. (8): the residuals y - h of all fixes on the arc and their normalised sizes e.
struct Residuals
{
    std::vector< Vec6d > residuals;
    std::vector< double > e;
};

[[nodiscard]] inline std::expected< Residuals, Error > residuals(
    const FixSet& f, const Prepared& prep, const dynamics::SegmentedArc< math::Dynamic, false >& arc,
    const Vec3d& antenna, int components )
{
    Residuals out;
    out.residuals.reserve( f.epochs.size() );
    out.e.reserve( f.epochs.size() );
    for ( std::size_t i = 0; i < f.epochs.size(); ++i )
    {
        const auto x = arc.values( prep.tau[i] );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        const Vec6d h = to_itrf( prep.maps[i], with_offset( Vec6d{ *x }, antenna ) );
        Vec6d residual = Vec6d::Zero();
        double sum = 0.0;
        for ( int c = 0; c < components; ++c )
        {
            residual[c] = ( c < 3 ? f.positions[i][c] : f.velocities[i][c - 3] ) - h[c];
            const double w = residual[c] / ( c < 3 ? f.sigma_r : f.sigma_v );
            sum += w * w;
        }
        out.residuals.push_back( residual );
        out.e.push_back( std::sqrt( sum / components ) );
    }
    return out;
}

// Eq. (8): the factor on the threshold of the first linearisation, whose orbit may still be far off (gross outliers
// only).
inline constexpr double first_edit_factor = 10.0;

[[nodiscard]] inline bool antenna_estimated( const Layout& l ) noexcept
{
    return l.antenna[0] >= 0 || l.antenna[1] >= 0 || l.antenna[2] >= 0;
}

// The antenna's offset at q: the estimated components from their columns, the others known.
[[nodiscard]] inline Vec3d antenna_at( const OdProblem& p, const Layout& l, const Eigen::VectorXd& q )
{
    Vec3d out = p.antenna.rtn;
    for ( std::size_t i = 0; i < 3; ++i )
    {
        if ( l.antenna[i] >= 0 )
        {
            out[static_cast< Eigen::Index >( i )] = q[l.antenna[i]];
        }
    }
    return out;
}

// Eq. (2a): the offset at q, its estimated components as the variable "antenna" (after the model's parameters,
// which the propagation takes from vars by name), the others constant.
// Spec 0019: each manoeuvre's dv at q (estimated, or as given).
[[nodiscard]] inline std::vector< Vec3d > manoeuvres_at( const OdProblem& p, const Layout& l, const Eigen::VectorXd& q )
{
    std::vector< Vec3d > out;
    out.reserve( p.manoeuvres.size() );
    for ( std::size_t k = 0; k < p.manoeuvres.size(); ++k )
    {
        const Eigen::Index first = l.manoeuvres[k];
        out.push_back( first >= 0 ? Vec3d{ q.segment< 3 >( first ) } : p.manoeuvres[k].delta_v );
    }
    return out;
}

// Spec 0026: the mass at t0, the model's mass parameter as estimated or at its nominal value; 0 without one.
[[nodiscard]] inline double start_mass( const OdProblem& p, const OdResult& out )
{
    const std::int32_t k = p.model->view().mass_parameter;
    if ( k < 0 )
    {
        return 0.0;
    }
    const auto& name = p.model->description().parameters[static_cast< std::size_t >( k )].name;
    if ( const auto it = out.parameters.find( name ); it != out.parameters.end() && !it->second.empty() )
    {
        return it->second.front();
    }
    return p.model->parameters()[static_cast< std::size_t >( k )];
}

// Spec 0027: each finite burn as estimated or applied: its thrust and sigmas, the mass before and after it from the
// arc (eqs. (3), (4)), the propellant, and its velocity change by the rocket equation, g0 Isp ln( m_before / m_after ).
inline void burn_results( const OdProblem& p, const Layout& l, const Eigen::VectorXd& q, OdResult& out )
{
    const double m0 = start_mass( p, out );
    for ( std::size_t k = 0; k < p.burns.size(); ++k )
    {
        const FiniteBurn& b = p.burns[k];
        const Eigen::Index first = l.burns[k];
        const dynamics::ForceTerm* term = thrust_term( *p.model, b );
        BurnResult r{ .start = b.start,
                      .end = b.end,
                      .estimated = first >= 0,
                      .inertial = term != nullptr && term->thrust.inertial };
        r.thrust = first >= 0 ? Vec3d{ q.segment< 3 >( first ) } : b.thrust;
        for ( Eigen::Index i = 0; i < 3; ++i )
        {
            r.sigma[i] = first >= 0 ? std::sqrt( out.covariance( first + i, first + i ) ) : 0.0;
            r.significance[i] = r.sigma[i] > 0.0 ? std::abs( r.thrust[i] ) / r.sigma[i] : 0.0;
        }
        r.mass_before = m0 * out.arc.relative_mass_at( b.start ).v;
        r.mass_after = m0 * out.arc.relative_mass_at( b.end ).v;
        r.propellant = r.mass_before - r.mass_after;
        if ( term != nullptr && r.mass_after > 0.0 )
        {
            r.delta_v = standard_gravity * term->thrust.specific_impulse * std::log( r.mass_before / r.mass_after );
        }
        out.burns.push_back( r );
    }
}

// Spec 0019 (3), (4): each manoeuvre's mass change and the mass after it, from the model's mass at t0 burn by burn
// with the velocity changes as estimated; left at 0 where no manoeuvre changes the mass. A mass change reported is
// recorded as reported, and the mass after it is the sum (not the arc's ratios multiplied back, which would leave
// their rounding in both).
inline void manoeuvre_masses( const OdProblem& p, OdResult& out )
{
    if ( out.arc.mass_ratio.empty() )
    {
        return;
    }
    const auto scales = dynamics::mass_scales( *p.model );
    double mass = scales ? scales->mass : 0.0;
    if ( scales && scales->parameter >= 0 )
    {
        // Spec 0026: the mass parameter's value at t0, its estimate where it is estimated.
        const auto& name = p.model->description().parameters[static_cast< std::size_t >( scales->parameter )].name;
        if ( const auto it = out.parameters.find( name ); it != out.parameters.end() && !it->second.empty() )
        {
            mass = it->second.front();
        }
    }
    std::size_t spent = 0; // spec 0027: the finite burns before the manoeuvre
    for ( std::size_t k = 0; k < out.manoeuvres.size(); ++k )
    {
        for ( ; spent < out.burns.size() && !( out.manoeuvres[k].epoch < out.burns[spent].end ); ++spent )
        {
            mass -= out.burns[spent].propellant;
        }
        const Vec3d& dv = out.manoeuvres[k].delta_v;
        const auto ratio = mass_ratio(
            p.manoeuvres[k], Vec3< Global >{ Global{ dv[0] }, Global{ dv[1] }, Global{ dv[2] } }, Global{ mass } );
        const double after =
            p.manoeuvres[k].changes_mass() && ratio ? mass_after( p.manoeuvres[k], mass, ratio->v ) : mass;
        out.manoeuvres[k].delta_mass = p.manoeuvres[k].delta_mass != 0.0 ? p.manoeuvres[k].delta_mass : after - mass;
        out.manoeuvres[k].mass = after;
        mass = after;
    }
}

// Spec 0027: each burn's thrust at q, the estimated ones as the variables "burn[k]" (their columns after the
// antenna's, before the manoeuvres').
[[nodiscard]] inline std::vector< Vec3< Global > > burn_variables(
    const OdProblem& p, const Layout& l, const Eigen::VectorXd& q, ad::Variables<>& vars )
{
    std::vector< Vec3< Global > > out;
    out.reserve( p.burns.size() );
    for ( std::size_t k = 0; k < p.burns.size(); ++k )
    {
        if ( l.burns[k] >= 0 )
        {
            out.push_back( vars.add( std::format( "burn[{}]", k ), Vec3d{ q.segment< 3 >( l.burns[k] ) } ) );
            continue;
        }
        const Vec3d& f = p.burns[k].thrust;
        out.emplace_back( Global{ f[0] }, Global{ f[1] }, Global{ f[2] } );
    }
    return out;
}

// Spec 0027 (2): the propellant a burn spends with thrust f [kg]: |f| times its levels' time over g0 Isp.
template< class T >
[[nodiscard]] T burn_propellant( const FiniteBurn& b, const dynamics::Model& model, const Vec3< T >& f )
{
    double seconds = 0.0;
    Tdb from = b.start;
    for ( const BurnLevel& v : b.levels )
    {
        seconds += v.level * ( v.until - from ).to_seconds();
        from = v.until;
    }
    if ( b.levels.empty() )
    {
        seconds = ( b.end - b.start ).to_seconds();
    }
    const dynamics::ForceTerm* term = thrust_term( model, b );
    using std::sqrt;
    const T size = sqrt( f[0] * f[0] + f[1] * f[1] + f[2] * f[2] );
    return size * T{ seconds / ( standard_gravity * term->thrust.specific_impulse ) };
}

// The burn's level at t (inside it).
[[nodiscard]] inline double level_at( const FiniteBurn& b, const Tdb& t )
{
    const auto level = std::ranges::find_if( b.levels, [&]( const BurnLevel& v ) { return t < v.until; } );
    return level == b.levels.end() ? 1.0 : level->level;
}

// Spec 0027: each burn's thrust into the segments it lies in, times their levels.
inline void apply_burns(
    const OdProblem& p, const Prepared& prep, std::span< const Vec3< Global > > thrusts,
    std::vector< std::vector< Global > >& values )
{
    for ( std::size_t i = 0; i < values.size(); ++i )
    {
        const std::int32_t k = prep.burn_of_segment[i];
        if ( k < 0 )
        {
            continue;
        }
        const auto kk = static_cast< std::size_t >( k );
        for ( std::size_t c = 0; c < 3; ++c )
        {
            values[i][p.burns[kk].parameters[c]] =
                Global{ prep.level_of_segment[i] } * thrusts[kk][static_cast< Eigen::Index >( c )];
        }
    }
}

// Spec 0019 (1): the impulses of the manoeuvres, the estimated ones as global columns; with their mass ratios,
// eqs. (3), (4), from the model's mass at t0.
[[nodiscard]] inline std::expected< std::vector< dynamics::Impulse< math::Dynamic > >, Error > impulse_variables(
    const OdProblem& p, const Layout& l, const Prepared& prep, const Eigen::VectorXd& q, ad::Variables<>& vars,
    std::span< const Vec3< Global > > thrusts = {} )
{
    std::vector< dynamics::Impulse< math::Dynamic > > out;
    const auto values = manoeuvres_at( p, l, q );
    Global mass{ 0.0 };
    if ( std::ranges::any_of( p.manoeuvres, &Manoeuvre::changes_mass ) )
    {
        const auto scales = dynamics::mass_scales( *p.model );
        if ( !scales )
        {
            return std::unexpected{ scales.error() };
        }
        mass = Global{ scales->mass };
        // Spec 0026: the mass parameter's value at t0 with its column where it is estimated.
        if ( scales->parameter >= 0 )
        {
            const auto& name = p.model->description().parameters[static_cast< std::size_t >( scales->parameter )].name;
            if ( vars.contains( name ) )
            {
                if ( auto value = vars.elements( name ); value && !value->empty() )
                {
                    mass = value->front();
                }
            }
        }
    }
    std::size_t spent = 0; // spec 0027: the burns whose propellant the mass has lost
    for ( std::size_t k = 0; k < p.manoeuvres.size(); ++k )
    {
        for ( ; spent < thrusts.size() && !( p.manoeuvres[k].epoch < p.burns[spent].end ); ++spent )
        {
            mass = mass - burn_propellant( p.burns[spent], *p.model, thrusts[spent] );
        }
        dynamics::Impulse< math::Dynamic > impulse{ .boundary = prep.manoeuvre_boundary[k],
                                                    .rtn = p.manoeuvres[k].rtn };
        if ( l.manoeuvres[k] >= 0 )
        {
            impulse.delta_v = vars.add( std::format( "dv[{}]", k ), values[k] );
        }
        else
        {
            impulse.delta_v = Vec3< Global >{ Global{ values[k][0] }, Global{ values[k][1] }, Global{ values[k][2] } };
        }
        if ( p.manoeuvres[k].changes_mass() )
        {
            auto ratio = mass_ratio( p.manoeuvres[k], impulse.delta_v, mass );
            if ( !ratio )
            {
                return std::unexpected{ error( std::format( "manoeuvre {}: {}", k, ratio.error().message ) ) };
            }
            mass = mass_after( p.manoeuvres[k], mass, *ratio );
            impulse.mass_ratio = std::move( *ratio );
        }
        out.push_back( std::move( impulse ) );
    }
    return out;
}

[[nodiscard]] inline Vec3< Global > offset_variables(
    const OdProblem& p, const Layout& l, const Eigen::VectorXd& q, ad::Variables<>& vars )
{
    const Vec3d antenna = antenna_at( p, l, q );
    Vec3< Global > o{ Global{ antenna[0] }, Global{ antenna[1] }, Global{ antenna[2] } };
    std::vector< double > estimated_components;
    for ( std::size_t i = 0; i < 3; ++i )
    {
        if ( l.antenna[i] >= 0 )
        {
            estimated_components.push_back( antenna[static_cast< Eigen::Index >( i )] );
        }
    }
    if ( estimated_components.empty() )
    {
        return o;
    }
    const auto ov = vars.add( "antenna", estimated_components );
    std::size_t k = 0;
    for ( std::size_t i = 0; i < 3; ++i )
    {
        if ( l.antenna[i] >= 0 )
        {
            o[static_cast< Eigen::Index >( i )] = ov[k++];
        }
    }
    return o;
}

// The a priori rows of eq. (6): ( q_j - q_a,j ) / sigma_j in scaled columns, and, with a full a priori covariance of
// x0, the six rows L^-1 S of spec 0018 (1).
inline void prior_rows( const Layout& l, const Eigen::VectorXd& q, Linearisation& out )
{
    const auto n = static_cast< Eigen::Index >( l.names.size() );
    for ( Eigen::Index j = 0; j < n; ++j )
    {
        if ( l.sigma[j] > 0.0 )
        {
            auto row = out.srif.row();
            row( j ) = l.scale[j] / l.sigma[j];
            row( n ) = ( l.prior[j] - q[j] ) / l.sigma[j];
            out.prior_sum += row( n ) * row( n );
        }
    }
    // Spec 0018 (1): the six rows L^-1 S of a full a priori covariance of x0.
    if ( l.x0_root )
    {
        const Vec6d difference = l.prior.head< 6 >() - q.head< 6 >();
        for ( Eigen::Index k = 0; k < 6; ++k )
        {
            auto row = out.srif.row();
            for ( Eigen::Index j = 0; j < 6; ++j )
            {
                row( j ) = l.scale[j] * ( *l.x0_root )( k, j );
            }
            row( n ) = l.x0_root->row( k ).dot( difference );
            out.prior_sum += row( n ) * row( n );
        }
    }
}

// Revision 8: which fixes are edited, eq. (8), at most a share `cap` of them (those with the largest e); and the
// threshold, the smallest e edited where the cap applies.
[[nodiscard]] inline std::vector< bool > edits( const std::vector< double >& e, double& threshold, double cap )
{
    std::vector< std::size_t > beyond;
    for ( std::size_t i = 0; i < e.size(); ++i )
    {
        if ( e[i] > threshold )
        {
            beyond.push_back( i );
        }
    }
    const auto most = static_cast< std::size_t >( std::floor( cap * static_cast< double >( e.size() ) ) );
    if ( cap > 0.0 && beyond.size() > most )
    {
        std::ranges::sort( beyond, [&]( std::size_t a, std::size_t b ) { return e[a] > e[b]; } );
        beyond.resize( most );
        threshold = beyond.empty() ? std::numeric_limits< double >::infinity() : e[beyond.back()];
    }
    std::vector< bool > used( e.size(), true );
    for ( const std::size_t i : beyond )
    {
        used[i] = false;
    }
    return used;
}

// Spec 0043: which of the tracking is edited, eq. (8) within each kind, by the residuals of `out`; whether it changed.
bool decide_tracking_edits( const OdProblem& p, const OdSettings& s, bool first, Linearisation& out );

// Spec 0043: the tracking's residuals on the arc, y - h less the biases at q; its edits, eq. (8) within each kind, or
// those of `frozen`; and the rows of the measurements used, after the fixes'.
[[nodiscard]] std::expected< void, Error > track(
    const OdProblem& p, const OdSettings& s, const Layout& l, const Eigen::VectorXd& q, bool first,
    const Linearisation* frozen, Linearisation& out );

// The propagation and eq. (6) at q: the a priori rows, then the rows of the fixes, all in scaled columns. The first
// linearisation edits by first_edit_factor times the threshold; with `frozen` (revision 8) the edits are its.
[[nodiscard]] inline std::expected< Linearisation, Error > linearise(
    const OdProblem& p, const OdSettings& s, const Prepared& prep, const Eigen::VectorXd& q, bool first,
    const Linearisation* frozen = nullptr )
{
    const Layout& l = prep.layout;
    const auto n = static_cast< Eigen::Index >( l.names.size() );
    ad::Variables vars;
    const Vec6d x0 = q.head< 6 >();
    const auto x0v = vars.add( "x0", x0 );
    for ( const auto& par : l.parameters )
    {
        const auto& name = p.model->description().parameters[par.index].name;
        const Eigen::VectorXd values = q.segment( par.first, par.count );
        vars.add( name, std::span< const double >{ values.data(), static_cast< std::size_t >( par.count ) } );
    }
    const Vec3< Global > o = offset_variables( p, l, q, vars );
    const auto thrusts = burn_variables( p, l, q, vars );
    const auto impulses = impulse_variables( p, l, prep, q, vars, thrusts );
    if ( !impulses )
    {
        return std::unexpected{ impulses.error() };
    }
    auto values = dynamics::segment_parameter_values( *p.model, vars, prep.segments, prep.steps );
    if ( !values )
    {
        return std::unexpected{ values.error() };
    }
    apply_burns( p, prep, thrusts, *values );
    auto arc = std::visit(
        [&]( const auto& integrator )
        {
            return dynamics::propagate_segments(
                *p.model, p.t0, x0v, *values, prep.boundaries, p.t1, integrator, *impulses );
        },
        s.integrator );
    if ( !arc )
    {
        return std::unexpected{ arc.error() };
    }
    Linearisation out{ .srif = Srif{ n, s.batch_rows },
                       .residuals = {},
                       .used = {},
                       .edited = 0,
                       .threshold = 0.0,
                       .measured_sum = 0.0,
                       .prior_sum = 0.0,
                       .measurements = 0,
                       .tracking = {},
                       .arc = std::move( *arc ) };
    prior_rows( l, q, out );
    // Eq. (8): the residuals of all fixes, their normalised size e and the threshold.
    const FixSet& f = p.fixes;
    const int components = s.use_velocities ? 6 : 3;
    const auto sigma = [&]( int c ) { return c < 3 ? f.sigma_r : f.sigma_v; };
    auto all = residuals( f, prep, out.arc, antenna_at( p, l, q ), components );
    if ( !all )
    {
        return std::unexpected{ all.error() };
    }
    out.residuals = std::move( all->residuals );
    const std::vector< double > e = std::move( all->e );
    if ( frozen != nullptr )
    {
        out.threshold = frozen->threshold;
        out.used = frozen->used;
    }
    else
    {
        out.threshold = edit_threshold( e, s.edit, components ) * ( first ? first_edit_factor : 1.0 );
        out.used = edits( e, out.threshold, s.edit_cap );
    }
    // Eq. (6): the rows of the fixes used.
    for ( std::size_t i = 0; i < f.epochs.size(); ++i )
    {
        if ( !out.used[i] )
        {
            ++out.edited;
            continue;
        }
        const auto x = out.arc.state( prep.tau[i] );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        const Vec< Global, 6 > h = to_itrf( prep.maps[i], with_offset( *x, o ) );
        for ( int c = 0; c < components; ++c )
        {
            const double w = 1.0 / sigma( c );
            auto row = out.srif.row();
            const auto width = std::min( static_cast< Eigen::Index >( h[c].columns() ), n );
            for ( Eigen::Index j = 0; j < width; ++j )
            {
                row( j ) = w * h[c].d[static_cast< std::size_t >( j )] * l.scale[j];
            }
            row( n ) = w * out.residuals[i][c];
            out.measured_sum += row( n ) * row( n );
            ++out.measurements;
        }
    }
    if ( auto ok = track( p, s, l, q, first, frozen, out ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    out.srif.flush();
    return out;
}

// A rank deficiency of the linearisation, as an error naming the column.
[[nodiscard]] inline std::optional< Error > deficiency( Srif& srif, const Layout& l )
{
    if ( const auto j = srif.deficient() )
    {
        return error(
            std::format(
                "rank deficient: '{}' is not determined by the measurements (a segment without any needs an a priori "
                "sigma)",
                l.names[static_cast< std::size_t >( *j )] ) );
    }
    return std::nullopt;
}

// The result at the final iterate q from its linearisation.
// Spec 0019, "Detection": the position residuals of the fixes used, per segment (a boundary epoch belongs to the
// segment that ends there).
[[nodiscard]] inline std::vector< SegmentStatistics > segment_statistics( const Prepared& prep, const OdResult& od )
{
    std::vector< SegmentStatistics > out( prep.segments );
    std::vector< Vec3d > squares( prep.segments, Vec3d::Zero() );
    for ( std::size_t i = 0; i < od.residuals_rtn.size(); ++i )
    {
        if ( !od.used[i] )
        {
            continue;
        }
        const auto k = static_cast< std::size_t >(
            std::ranges::lower_bound( prep.boundaries, prep.tau[i] ) - prep.boundaries.begin() );
        ++out[k].fixes;
        out[k].residual_mean_rtn += od.residuals_rtn[i];
        squares[k] += od.residuals_rtn[i].cwiseAbs2();
    }
    for ( std::size_t k = 0; k < prep.segments; ++k )
    {
        const double n = out[k].fixes > 0 ? static_cast< double >( out[k].fixes ) : 1.0;
        out[k].residual_mean_rtn /= n;
        out[k].residual_rms_rtn = ( squares[k] / n ).cwiseSqrt();
        out[k].start = k == 0 ? od.arc.epochs.front() : prep.boundaries[k - 1];
        out[k].end = k == prep.boundaries.size() ? od.arc.epochs.back() : prep.boundaries[k];
    }
    return out;
}

// Spec 0043: the stations' biases, estimated or as given.
inline void bias_results( const OdProblem& p, const Layout& l, const Eigen::VectorXd& q, OdResult& out )
{
    for ( std::size_t k = 0; k < p.biases.size(); ++k )
    {
        const TrackingBias& b = p.biases[k];
        const Eigen::Index j = l.biases[k];
        out.biases.push_back(
            { .station = p.tracking.stations[b.station].name,
              .kind = b.kind,
              .value = j >= 0 ? q[j] : b.value,
              .sigma = j >= 0 ? std::sqrt( out.covariance( j, j ) ) : 0.0,
              .estimated = j >= 0 } );
    }
}

[[nodiscard]] inline std::expected< OdResult, Error > result(
    const OdProblem& p, const Prepared& prep, const Eigen::VectorXd& q, const Vec3d& antenna, Linearisation lin,
    int iterations, std::vector< Iteration >&& history )
{
    const Layout& l = prep.layout;
    if ( auto e = deficiency( lin.srif, l ) )
    {
        return std::unexpected{ *e };
    }
    auto scaled = lin.srif.covariance();
    if ( !scaled )
    {
        return std::unexpected{ scaled.error() };
    }
    const auto n = static_cast< Eigen::Index >( l.names.size() );
    const Eigen::Index n_a = ( l.sigma.array() > 0.0 ).count() + ( l.x0_root ? 6 : 0 );
    const auto dof = static_cast< Eigen::Index >( lin.measurements ) - n + n_a;
    std::vector< Vec3d > rtn;
    rtn.reserve( lin.residuals.size() );
    for ( std::size_t i = 0; i < lin.residuals.size(); ++i )
    {
        const auto x = lin.arc.values( prep.tau[i] );
        if ( !x )
        {
            return std::unexpected{ x.error() };
        }
        const Vec3d r = x->head< 3 >();
        const Vec3d v = x->tail< 3 >();
        const auto axes = dynamics::rtn_axes( r, v ).axes;
        const Vec3d icrf = prep.maps[i].r * lin.residuals[i].head< 3 >();
        rtn.emplace_back( icrf.dot( axes[0] ), icrf.dot( axes[1] ), icrf.dot( axes[2] ) );
    }
    OdResult out{ .columns = l.names,
                  .q = q,
                  .x0 = q.head< 6 >(),
                  .antenna = antenna,
                  .parameters = {},
                  .covariance = l.scale.asDiagonal() * *scaled * l.scale.asDiagonal(),
                  .residuals = std::move( lin.residuals ),
                  .residuals_rtn = std::move( rtn ),
                  .used = std::move( lin.used ),
                  .edited = lin.edited,
                  .edit_threshold = lin.threshold,
                  .rms = lin.rms(),
                  .variance_factor = dof > 0 ? ( lin.measured_sum + lin.prior_sum ) / static_cast< double >( dof )
                                             : std::numeric_limits< double >::quiet_NaN(),
                  .measurements = lin.measurements,
                  .iterations = iterations,
                  .history = std::move( history ),
                  .tracking = std::move( lin.tracking ),
                  .tracking_thresholds = lin.tracking_thresholds,
                  .arc = std::move( lin.arc ) };
    for ( const auto& par : l.parameters )
    {
        const Eigen::VectorXd values = q.segment( par.first, par.count );
        out.parameters[par.estimated->name] = { values.begin(), values.end() };
    }
    if ( antenna_estimated( l ) )
    {
        out.parameters["antenna"] = { antenna[0], antenna[1], antenna[2] };
    }
    out.boundaries = prep.boundaries;
    for ( const dynamics::ParameterSteps& own : prep.steps )
    {
        out.steps[own.name] = own.of_segment;
    }
    for ( std::size_t k = 0; k < p.manoeuvres.size(); ++k )
    {
        const Eigen::Index first = l.manoeuvres[k];
        ManoeuvreResult m{ .epoch = p.manoeuvres[k].epoch, .estimated = first >= 0 };
        m.delta_v = first >= 0 ? Vec3d{ q.segment< 3 >( first ) } : p.manoeuvres[k].delta_v;
        for ( Eigen::Index i = 0; i < 3; ++i )
        {
            m.sigma[i] = first >= 0 ? std::sqrt( out.covariance( first + i, first + i ) ) : 0.0;
            m.significance[i] = m.sigma[i] > 0.0 ? std::abs( m.delta_v[i] ) / m.sigma[i] : 0.0;
        }
        out.manoeuvres.push_back( m );
    }
    bias_results( p, l, q, out );
    burn_results( p, l, q, out );
    manoeuvre_masses( p, out );
    out.segments = segment_statistics( prep, out );
    return out;
}

} // namespace detail::od_impl

// Spec 0015: estimates x0 and the estimated parameters from the fixes and the tracking (spec 0043) by Gauss-Newton
// until eq. (7) holds and the linearisation at the new iterate edits the same measurements as the one before it; the
// result is that linearisation.
[[nodiscard]] std::expected< OdResult, Error > estimate( const OdProblem& problem, const OdSettings& settings = {} );

// Spec 0015, "Initial state": the polynomial state of the fixes near t0, refined by fitting the state alone (the
// model's nominal parameters, editing on) to the fixes of [ t0, t0 + refine ].
[[nodiscard]] std::expected< Vec6d, Error > initial_state(
    const dynamics::Model& model, const FixSet& fixes, const Tdb& t0, const InitialStateSettings& settings = {} );

// Segment boundaries every `length` from t0, before t1; a last segment shorter than half the length joins the one
// before it (a day in GPS time is microseconds more or less in TDB, and would leave a segment without fixes).
[[nodiscard]] inline std::vector< Tdb > segment_boundaries( const Tdb& t0, const Tdb& t1, time_frames::Duration length )
{
    std::vector< Tdb > out;
    for ( Tdb b = t0 + length; length < ( t1 - b ) * 2; b = b + length )
    {
        out.push_back( b );
    }
    return out;
}

} // namespace lunorbit::estimation
