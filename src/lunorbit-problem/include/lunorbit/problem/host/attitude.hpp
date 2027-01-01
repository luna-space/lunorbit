// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The attitude along a low-thrust transfer (spec 0029), tier H: increment 1, option 1, one design point's revolution.
// The thrust along the body's +Z on the law's direction while thrusting, the solar array turning about the body's Y,
// the turn about the thrust chosen for the most power within the body's rate and acceleration limits; a Hermite-Simpson
// collocation of the attitude quaternion and the body rates in the eccentric longitude, periodic over the revolution,
// solved by the sparse SQP. Derivatives by dual numbers, interval by interval and point by point. Increment 4 (revision
// 7): with coasts (a fraction below one, eclipses) +Z is free on them and on the law ahead of each arc, the pointing
// rows (19) with a bounded slack each.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include "lunorbit/dynamics/attitude_revolution.hpp"
#include "lunorbit/dynamics/averaged.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/equinoctial.hpp"
#include "lunorbit/dynamics/low_precision_bodies.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/problem/host/sparse.hpp"
#include "lunorbit/problem/host/sparse_sqp.hpp"

namespace lunorbit::problem
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
// Spec 0029 (5): the body's agility envelope on each body axis [rad/s, rad/s^2] (tier K, attitude_revolution.hpp).
using AttitudeLimits = dynamics::AttitudeLimits;

// Spec 0029 (3) to (10): one design point's revolution in attitude: the design's model, the point's averaged state
// ( p [km], f, g, h, k, m [kg] ) and costates, its free fraction (NaN: the model's), its time [s since the model's
// bodies' epoch] for the Sun and the light; the Sun's direction in the transfer's frame (none: the model's at the
// time); the intervals M; the limits.
struct AttitudeSetup
{
    dynamics::AveragedModel model{};
    dynamics::AveragedState< double > x{ dynamics::AveragedState< double >::Zero() };
    dynamics::Costates< double > lambda{ dynamics::Costates< double >::Zero() };
    double fraction{ std::numeric_limits< double >::quiet_NaN() };
    double time{ 0.0 };
    std::optional< Vec3d > sun{};
    std::size_t intervals{ 32 };
    AttitudeLimits limits{};
    double slewing{ dynamics::attitude_slewing };
    // Revision 10: (31) the weight of the accelerations' variation from mesh point to mesh point; (30) +Z's cone at
    // the midpoints [rad, an axis] (NaN: the mesh's, dynamics::mesh_cone: 1e-3 from 43 intervals on, wider below).
    double jerk{ dynamics::attitude_jerk };
    double cone{ std::numeric_limits< double >::quiet_NaN() };
    // Revision 14, (36): the slewing's and the jerk's accelerations over the lesser of the body's limit and this many
    // times the revolution's mean motion squared (infinite: over the limit alone, as before the revision).
    double smoothing{ dynamics::attitude_smoothing };
    // Without `sun`: the Sun at the model's bodies' epoch plus `time` in their frame (the low-precision series) even
    // where the model leaves the Sun's pull and the shadow out (a design's epoch and frame).
    bool sun_at_epoch{ false };
    // (28), (37): with coasts, the depth into a coast, in its switch's widths, from which +Z is free (at least 1; the
    // hold ends at the switch's middle).
    double margin{ dynamics::pointing_margin };
    // (38): a revolution whose pointing asks more than this many times what the body reaches across +Z is answered
    // infeasible at once, unsolved (at least 1; infinite: every revolution is solved).
    double refusal{ dynamics::attitude_refusal };
};

// (38): what holding +Z on the law asks of the body at the most: the law's turn between two mesh points next to each
// other with the engine on, or the slew across a coast from the arc before it to the arc after it, as the angle between
// the law's two directions over the time between them [rad/s], against what the body reaches across +Z, the two
// limits across it together [rad/s]; where: the time from F = 0 at which the interval or the coast starts and its
// length [s], and whether it is a coast. Nothing asked (the rate 0) where fewer than two mesh points hold +Z.
struct AttitudeDemand
{
    double rate{ 0.0 };
    double available{ 0.0 };
    double time{ 0.0 };
    double duration{ 0.0 };
    bool coast{ false };
};

// Spec 0029 (10): the attitude at the 2 M points (the eccentric longitude F, the time from F = 0 [s], the quaternion
// turning the body's axes into the transfer's frame, the body rates [rad/s] and accelerations [rad/s^2], the thrust's
// weight w), the energy collected over the revolution against all of it (1: the array always on the Sun), the yaw
// steering's largest rate and acceleration (the first guess's: what the ideal asks), and +Z's largest angle from the
// law's direction where the thrust's weight is one half or more [rad] and where it is less (the coasts: how far +Z left
// the law there; 0 without coasts); revision 6: the answer's largest violation over its tolerance (1 or less: met;
// the SQP's last reported iteration need not be the answer, a feasibility fallback's are not).
struct AttitudeResult
{
    SqpResult sqp{};
    std::vector< double > longitudes{};
    std::vector< double > times{};
    std::vector< Eigen::Vector4d > q{};
    std::vector< Vec3d > rates{};
    std::vector< Vec3d > accelerations{};
    std::vector< double > weights{};
    double power{ 0.0 };
    double guess_power{ 0.0 };
    double guess_rate{ 0.0 };
    double guess_acceleration{ 0.0 };
    double pointing{ 0.0 };
    double coast_pointing{ 0.0 };
    double mesh_pointing{ 0.0 }; // revision 10: `pointing` at the mesh points alone (the even points; (30))
    double infeasibility{ 0.0 };
    // (38): what the pointing asks of the body, and whether the revolution was answered infeasible at once for it
    // (unsolved: the attitude is the first guess's, yaw steering's, which the limits do not bound).
    AttitudeDemand demand{};
    bool refused{ false };
    // For the attitude's views, at the 2 M points: the true longitude, the mean orbit's position [km], the law's
    // direction t, the body's Y and Z, the turn about t from u_1 towards u_2 flown and yaw steering's (9), continuous,
    // the latter by whole turns and half turns nearest the former (the array's Y and -Y collect alike) [rad], the power
    // collected (2); the Sun's direction.
    std::vector< double > true_longitudes{};
    std::vector< Vec3d > positions{};
    std::vector< Vec3d > thrust{};
    std::vector< Vec3d > body_y{};
    std::vector< Vec3d > body_z{};
    std::vector< double > yaw{};
    std::vector< double > ideal_yaw{};
    std::vector< double > node_power{};
    Vec3d sun{ Vec3d::Zero() };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::attitude_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "problem.attitude", .message = std::move( message ) };
}

// The unknowns of a point: the quaternion (4), the rates over their limit (3), the accelerations over theirs (3).
constexpr std::size_t per_point = 10;
using dynamics::power_floor;

// (3), (4): what a point of the revolution carries, fixed: its eccentric longitude, dt / dF, the thrust's weight, the
// light, the pointing's bound b (19) (0 without coasts), the law's direction and the pair across it, the Sun's
// direction, its quadrature weight in F.
struct Point
{
    double F{ 0.0 };
    double tau{ 0.0 };
    double w{ 0.0 };
    double light{ 1.0 };
    double bound{ 0.0 };
    Vec3d t{ Vec3d::Zero() };
    Vec3d u1{ Vec3d::Zero() };
    Vec3d u2{ Vec3d::Zero() };
    Vec3d sun{ Vec3d::Zero() };
    double weight{ 0.0 };
    double longitude{ 0.0 };         // the true longitude L( F )
    Vec3d position{ Vec3d::Zero() }; // the mean orbit's position there [km]
};

struct Data
{
    AttitudeSetup setup;
    std::vector< Point > points; // 2 M
    double h{ 0.0 };             // the interval in F
    double sign{ 1.0 };          // (8): q at the end, s q at the start
    double total{ 1.0 };         // the quadrature of the light over the revolution: (7)'s ideal
    double period{ 1.0 };        // the quadrature of the time over the revolution
    bool coasting{ true };       // (19), (30): the pointing rows with their slacks (revision 10: always)
    bool coasts{ false };        // a fraction below one, eclipses or the zone: the thrust has coasts

    [[nodiscard]] std::size_t intervals() const noexcept { return setup.intervals; }
    [[nodiscard]] std::size_t count() const noexcept { return points.size(); }
    [[nodiscard]] Eigen::Index column( std::size_t k ) const noexcept
    {
        return static_cast< Eigen::Index >( per_point * ( k % count() ) );
    }
    // (8): the last unknown, rho, the scale on the start's q at the wrapped end.
    [[nodiscard]] Eigen::Index scale_column() const noexcept
    {
        return static_cast< Eigen::Index >( per_point * count() );
    }
    // (19): point k's two slacks, after rho (none without coasts).
    [[nodiscard]] Eigen::Index slack_column( std::size_t k ) const noexcept
    {
        return scale_column() + 1 + static_cast< Eigen::Index >( 2 * k );
    }
    [[nodiscard]] Eigen::Index unknowns() const noexcept
    {
        return scale_column() + 1 + ( coasting ? static_cast< Eigen::Index >( 2 * count() ) : 0 );
    }
    // The rows: interval i's 14 defects (Simpson's q and rates, then Hermite's), then point k's two pointing rows, then
    // the start's norm.
    [[nodiscard]] static Eigen::Index defect_row( std::size_t i ) noexcept
    {
        return static_cast< Eigen::Index >( 14 * i );
    }
    [[nodiscard]] Eigen::Index pointing_row( std::size_t k ) const noexcept
    {
        return static_cast< Eigen::Index >( 14 * intervals() + 2 * k );
    }
    [[nodiscard]] Eigen::Index norm_row() const noexcept
    {
        return static_cast< Eigen::Index >( 14 * intervals() + 2 * count() );
    }
    [[nodiscard]] Eigen::Index equations() const noexcept { return norm_row() + 1; }
};

// The body's Y and Z in the transfer's frame from a quaternion of any norm (tier K, attitude_revolution.hpp).
template< class T >
using Axes = dynamics::BodyAxes< T >;

template< class T >
[[nodiscard]] Axes< T > axes( const T& w, const T& x, const T& y, const T& z )
{
    return dynamics::body_axes( w, x, y, z );
}

// (5), (8): the kinematics and an interval's defects (tier K, attitude_revolution.hpp).
template< class T, class S >
[[nodiscard]] std::array< T, 7 > rates_of( const std::array< T, 10 >& u, const S& tau, const AttitudeLimits& limits )
{
    return dynamics::attitude_rates( u, tau, limits );
}

template< class T, class S >
[[nodiscard]] std::array< T, 14 > interval_defects(
    double h, const AttitudeLimits& limits, const std::array< T, 10 >& a, const std::array< T, 10 >& m,
    const std::array< T, 10 >& b, const S& ta, const S& tm, const S& tb )
{
    return dynamics::attitude_defects( h, limits, a, m, b, ta, tm, tb );
}

// Interval i's 14 defects from its three points' unknowns (a, the midpoint m, b; b the start's, q times s rho, for the
// last interval).
template< class T >
[[nodiscard]] std::array< T, 14 > defects_of(
    const Data& d, std::size_t i, const std::array< T, 10 >& a, const std::array< T, 10 >& m,
    const std::array< T, 10 >& b )
{
    const std::size_t ka = 2 * i;
    return interval_defects(
        d.h, d.setup.limits, a, m, b, d.points[ka].tau, d.points[ka + 1].tau, d.points[( ka + 2 ) % d.count()].tau );
}

// (6), (19): point k's Z . u_j, j = 1, 2: the pointing rows without coasts (w = 1), and with them less b s_j, the
// slacks' part, which the callers take off.
template< class T >
[[nodiscard]] std::array< T, 2 > pointing_of( const Point& p, const std::array< T, 4 >& q )
{
    const Axes< T > e = axes( q[0], q[1], q[2], q[3] );
    std::array< T, 2 > out{};
    out[0] = e.z[0] * p.u1[0] + e.z[1] * p.u1[1] + e.z[2] * p.u1[2];
    out[1] = e.z[0] * p.u2[0] + e.z[1] * p.u2[1] + e.z[2] * p.u2[2];
    return out;
}

// (7): point k's share of the objective: minus its weighted power over the revolution's ideal, plus the slewing's
// share (its accelerations' square over their limit's, weighted by its time).
template< class T >
[[nodiscard]] T objective_of( const Data& d, const Point& p, const std::array< T, 10 >& u )
{
    const Axes< T > e = axes( u[0], u[1], u[2], u[3] );
    const T c = e.y[0] * p.sun[0] + e.y[1] * p.sun[1] + e.y[2] * p.sun[2];
    const T slew = u[7] * u[7] + u[8] * u[8] + u[9] * u[9];
    const T lost = dynamics::power_lost( c );
    return ( p.weight * p.tau * p.light / d.total ) * lost + ( d.setup.slewing * p.weight * p.tau / d.period ) * slew;
}

// The 10 unknowns of point k from z, as dual variables numbered from `first`, q times `factor` (the wrapped end's).
template< class D >
[[nodiscard]] std::array< D, 10 > locals(
    const Data& d, const Eigen::VectorXd& z, std::size_t k, std::size_t first, const D& factor = D{ 1.0 } )
{
    std::array< D, 10 > out;
    const Eigen::Index at = d.column( k );
    for ( std::size_t c = 0; c < 10; ++c )
    {
        out[c] = D::variable( z[at + static_cast< Eigen::Index >( c )], first + c );
        if ( c < 4 )
        {
            out[c] = factor * out[c];
        }
    }
    return out;
}

template< class D, class DD >
[[nodiscard]] std::array< DD, 10 > nested(
    const Data& d, const Eigen::VectorXd& z, std::size_t k, std::size_t first, const DD& factor = DD{ 1.0 } )
{
    std::array< DD, 10 > out;
    const Eigen::Index at = d.column( k );
    for ( std::size_t c = 0; c < 10; ++c )
    {
        out[c] = DD::variable( D::variable( z[at + static_cast< Eigen::Index >( c )], first + c ), first + c );
        if ( c < 4 )
        {
            out[c] = factor * out[c];
        }
    }
    return out;
}

[[nodiscard]] inline std::array< double, 10 > plain(
    const Data& d, const Eigen::VectorXd& z, std::size_t k, double factor = 1.0 )
{
    std::array< double, 10 > out{};
    const Eigen::Index at = d.column( k );
    for ( std::size_t c = 0; c < 10; ++c )
    {
        out[c] = z[at + static_cast< Eigen::Index >( c )] * ( c < 4 ? factor : 1.0 );
    }
    return out;
}

// (8): whether interval i ends at the wrap, on the start's q times s rho.
[[nodiscard]] inline bool wraps( const Data& d, std::size_t i ) noexcept
{
    return 2 * i + 2 == d.count();
}

// The factor on interval i's end b's q: 1 inside, s rho at the wrap (rho the interval's local unknown 30).
[[nodiscard]] inline double end_factor( const Data& d, const Eigen::VectorXd& z, std::size_t i )
{
    return wraps( d, i ) ? d.sign * z[d.scale_column()] : 1.0;
}

template< class D >
[[nodiscard]] D end_factor( const Data& d, const Eigen::VectorXd& z, std::size_t i )
{
    return wraps( d, i ) ? d.sign * D::variable( z[d.scale_column()], 30 ) : D{ 1.0 };
}

template< class D, class DD >
[[nodiscard]] DD end_factor( const Data& d, const Eigen::VectorXd& z, std::size_t i )
{
    return wraps( d, i ) ? d.sign * DD::variable( D::variable( z[d.scale_column()], 30 ), 30 ) : DD{ 1.0 };
}

[[nodiscard]] inline Eigen::VectorXd constraints( const Data& d, const Eigen::VectorXd& z )
{
    Eigen::VectorXd g( d.equations() );
    for ( std::size_t i = 0; i < d.intervals(); ++i )
    {
        const auto r = defects_of(
            d, i, plain( d, z, 2 * i ), plain( d, z, 2 * i + 1 ), plain( d, z, 2 * i + 2, end_factor( d, z, i ) ) );
        for ( std::size_t c = 0; c < 14; ++c )
        {
            g[Data::defect_row( i ) + static_cast< Eigen::Index >( c )] = r[c];
        }
    }
    for ( std::size_t k = 0; k < d.count(); ++k )
    {
        const auto u = plain( d, z, k );
        const auto r = pointing_of( d.points[k], std::array< double, 4 >{ u[0], u[1], u[2], u[3] } );
        g[d.pointing_row( k )] = r[0];
        g[d.pointing_row( k ) + 1] = r[1];
        if ( d.coasting ) // (19)
        {
            g[d.pointing_row( k )] -= d.points[k].bound * z[d.slack_column( k )];
            g[d.pointing_row( k ) + 1] -= d.points[k].bound * z[d.slack_column( k ) + 1];
        }
    }
    g[d.norm_row()] = z.head< 4 >().squaredNorm();
    return g;
}

using Triplets = std::vector< Eigen::Triplet< double > >;
// An interval's 30 local unknowns (a's 0 to 9, m's 10 to 19, b's 20 to 29) and the wrap's rho (30).
using D31 = math::Dual< double, math::Static< 31 > >;
using DD31 = math::Dual< D31, math::Static< 31 > >;
using D4 = math::Dual< double, math::Static< 4 > >;
using D10 = math::Dual< double, math::Static< 10 > >;
using DD10 = math::Dual< D10, math::Static< 10 > >;

// The global column of interval i's local unknown j.
[[nodiscard]] inline Eigen::Index interval_column( const Data& d, std::size_t i, std::size_t j ) noexcept
{
    return j == 30 ? d.scale_column() : d.column( 2 * i + j / 10 ) + static_cast< Eigen::Index >( j % 10 );
}

// Point k's two pointing rows' entries (6), (19): by its quaternion, and with coasts by its slacks.
inline void pointing_entries( const Data& d, const Eigen::VectorXd& z, std::size_t k, Triplets& e )
{
    const Eigen::Index at = d.column( k );
    std::array< D4, 4 > q;
    for ( std::size_t c = 0; c < 4; ++c )
    {
        q[c] = D4::variable( z[at + static_cast< Eigen::Index >( c )], c );
    }
    const auto r = pointing_of( d.points[k], q );
    for ( std::size_t j = 0; j < 2; ++j )
    {
        for ( std::size_t c = 0; c < 4; ++c )
        {
            if ( r[j].d[c] != 0.0 )
            {
                e.emplace_back(
                    d.pointing_row( k ) + static_cast< Eigen::Index >( j ), at + static_cast< Eigen::Index >( c ),
                    r[j].d[c] );
            }
        }
        if ( d.coasting ) // (19): the slack's
        {
            e.emplace_back(
                d.pointing_row( k ) + static_cast< Eigen::Index >( j ),
                d.slack_column( k ) + static_cast< Eigen::Index >( j ), -d.points[k].bound );
        }
    }
}

[[nodiscard]] inline SparseMatrix jacobian( const Data& d, const Eigen::VectorXd& z )
{
    Triplets e;
    e.reserve( std::size_t{ 420 } * d.intervals() + std::size_t{ 8 } * d.count() + 18 );
    for ( std::size_t i = 0; i < d.intervals(); ++i )
    {
        const auto r = defects_of(
            d, i, locals< D31 >( d, z, 2 * i, 0 ), locals< D31 >( d, z, 2 * i + 1, 10 ),
            locals< D31 >( d, z, 2 * i + 2, 20, end_factor< D31 >( d, z, i ) ) );
        for ( std::size_t c = 0; c < 14; ++c )
        {
            for ( std::size_t j = 0; j < 31; ++j )
            {
                if ( r[c].d[j] != 0.0 )
                {
                    e.emplace_back(
                        Data::defect_row( i ) + static_cast< Eigen::Index >( c ), interval_column( d, i, j ),
                        r[c].d[j] );
                }
            }
        }
    }
    for ( std::size_t k = 0; k < d.count(); ++k )
    {
        pointing_entries( d, z, k, e );
    }
    for ( Eigen::Index c = 0; c < 4; ++c )
    {
        e.emplace_back( d.norm_row(), c, 2.0 * z[c] );
    }
    SparseMatrix out( d.equations(), d.unknowns() );
    out.setFromTriplets( e.begin(), e.end() );
    return out;
}

inline void lower( Triplets& e, Eigen::Index r, Eigen::Index c, double v )
{
    if ( v != 0.0 )
    {
        e.emplace_back( std::max( r, c ), std::min( r, c ), v );
    }
}

// (31), revision 10: the coefficient of | alpha_b - alpha_a |^2 (the accelerations over their limit, at an interval's
// two mesh points) in the objective: the weight times M, which is ( 2 pi )^2 times the mean square over the revolution
// of the acceleration's slope in the eccentric longitude (the same answer on any mesh).
[[nodiscard]] inline double jerk_coefficient( double weight, std::size_t intervals ) noexcept
{
    return weight * static_cast< double >( intervals );
}

// The Lagrangian's Hessian (lower triangle): sigma times the objective's, plus the rows' weighted by y.
[[nodiscard]] inline SparseMatrix hessian(
    const Data& d, const Eigen::VectorXd& z, double sigma, const Eigen::VectorXd& y )
{
    Triplets e;
    for ( std::size_t i = 0; i < d.intervals(); ++i )
    {
        const auto r = defects_of(
            d, i, nested< D31, DD31 >( d, z, 2 * i, 0 ), nested< D31, DD31 >( d, z, 2 * i + 1, 10 ),
            nested< D31, DD31 >( d, z, 2 * i + 2, 20, end_factor< D31, DD31 >( d, z, i ) ) );
        DD31 phi{ 0.0 };
        for ( std::size_t c = 0; c < 14; ++c )
        {
            phi = phi + y[Data::defect_row( i ) + static_cast< Eigen::Index >( c )] * r[c];
        }
        for ( std::size_t a = 0; a < 31; ++a )
        {
            for ( std::size_t b = 0; b <= a; ++b )
            {
                lower( e, interval_column( d, i, a ), interval_column( d, i, b ), phi.d[a].d[b] );
            }
        }
    }
    for ( std::size_t k = 0; k < d.count(); ++k )
    {
        const Eigen::Index at = d.column( k );
        const auto u = nested< D10, DD10 >( d, z, k, 0 );
        const auto r = pointing_of( d.points[k], std::array< DD10, 4 >{ u[0], u[1], u[2], u[3] } );
        const DD10 phi = y[d.pointing_row( k )] * r[0] + y[d.pointing_row( k ) + 1] * r[1] +
                         sigma * objective_of( d, d.points[k], u );
        for ( std::size_t a = 0; a < 10; ++a )
        {
            for ( std::size_t b = 0; b <= a; ++b )
            {
                lower( e, at + static_cast< Eigen::Index >( a ), at + static_cast< Eigen::Index >( b ), phi.d[a].d[b] );
            }
        }
    }
    for ( std::size_t i = 0; d.setup.jerk > 0.0 && i < d.intervals(); ++i ) // (31)
    {
        const Eigen::Index a = d.column( 2 * i ) + 7;
        const Eigen::Index b = d.column( 2 * i + 2 ) + 7;
        const double c = 2.0 * sigma * jerk_coefficient( d.setup.jerk, d.intervals() );
        for ( Eigen::Index j = 0; j < 3; ++j )
        {
            lower( e, a + j, a + j, c );
            lower( e, b + j, b + j, c );
            lower( e, a + j, b + j, -c );
        }
    }
    for ( Eigen::Index c = 0; c < 4; ++c )
    {
        e.emplace_back( c, c, 2.0 * y[d.norm_row()] );
    }
    SparseMatrix out( d.unknowns(), d.unknowns() );
    out.setFromTriplets( e.begin(), e.end() );
    return out;
}

[[nodiscard]] inline ObjectiveValue objective( const Data& d, const Eigen::VectorXd& z )
{
    ObjectiveValue out{ .f = 0.0, .gradient = Eigen::VectorXd::Zero( z.size() ) };
    for ( std::size_t i = 0; d.setup.jerk > 0.0 && i < d.intervals(); ++i ) // (31)
    {
        const Eigen::Index a = d.column( 2 * i ) + 7;
        const Eigen::Index b = d.column( 2 * i + 2 ) + 7;
        const double c = jerk_coefficient( d.setup.jerk, d.intervals() );
        for ( Eigen::Index j = 0; j < 3; ++j )
        {
            const double delta = z[b + j] - z[a + j];
            out.f += c * delta * delta;
            out.gradient[a + j] -= 2.0 * c * delta;
            out.gradient[b + j] += 2.0 * c * delta;
        }
    }
    for ( std::size_t k = 0; k < d.count(); ++k )
    {
        const Eigen::Index at = d.column( k );
        const D10 v = objective_of( d, d.points[k], locals< D10 >( d, z, k, 0 ) );
        out.f += v.v;
        for ( std::size_t c = 0; c < 10; ++c )
        {
            out.gradient[at + static_cast< Eigen::Index >( c )] += v.d[c];
        }
    }
    return out;
}

[[nodiscard]] inline Vec3d unit( const Vec3d& v )
{
    return v / v.norm();
}

// (4), (19), (27), (28): a point's thrust weight w = sigma nu zeta at the true longitude L of the setup's revolution
// (the switch sw where the thrust has one), and the pointing's bound b there from the switch's, the light's and the
// zone's releases.
struct Weights
{
    double thrust{ 1.0 };
    double bound{ 0.0 };
};

[[nodiscard]] inline Weights weights_at(
    const AttitudeSetup& s, const std::optional< dynamics::ThrustSwitch< double > >& sw, double longitude )
{
    const auto& m = s.model;
    const dynamics::At< double > at{ s.time };
    double sigma = 1.0;
    double released_switch = 0.0;
    double released_light = 0.0;
    double zone = 1.0;
    double released_zone = 0.0;
    if ( sw )
    {
        const double score = dynamics::switch_score( s.x, s.lambda, longitude, m );
        const double argument = ( score - sw->threshold ) / sw->radius;
        sigma = dynamics::detail::averaged_impl::logistic( argument ).value;
        released_switch = dynamics::pointing_release( argument, s.margin );
    }
    if ( m.eclipses )
    {
        released_light = dynamics::pointing_release( dynamics::shadow_argument_at( s.x, longitude, m, at ), s.margin );
    }
    if ( m.sun_exclusion > 0.0 )
    {
        const double argument = dynamics::exclusion_argument_at( s.x, s.lambda, longitude, m, at );
        zone = dynamics::detail::averaged_impl::logistic( argument ).value;
        released_zone = dynamics::pointing_release( argument, s.margin );
    }
    return Weights{ .thrust = sigma * dynamics::light_at( s.x, longitude, m, at ) * zone,
                    .bound = dynamics::pointing_bound( released_switch, released_light, released_zone ) };
}

// (30): a cone within ( 0, 1 ] rad, or none (NaN: the mesh's).
[[nodiscard]] inline bool cone_given_or_mesh( double cone ) noexcept
{
    return std::isnan( cone ) || ( cone > 0.0 && cone <= 1.0 );
}

// (3), (4): the revolution's points, fixed; the Sun's direction; the quadrature's weights (Simpson's per interval).
[[nodiscard]] inline std::expected< std::shared_ptr< Data >, Error > data_of( const AttitudeSetup& s )
{
    const auto& m = s.model;
    if ( s.intervals < 4 || !( s.limits.rate > 0.0 ) || !( s.limits.acceleration > 0.0 ) || !( m.mu > 0.0 ) ||
         !( s.margin >= dynamics::pointing_hold + 1.0 ) || !( s.slewing > 0.0 ) || !( s.jerk >= 0.0 ) ||
         !cone_given_or_mesh( s.cone ) || !( s.smoothing > 0.0 ) || !( s.refusal >= 1.0 ) )
    {
        return std::unexpected{ error(
            "at least 4 intervals, positive limits, a model with mu, a margin of at least 1, a positive slewing "
            "weight, a jerk weight of 0 or more, a cone within ( 0, 1 ] rad, a positive smoothing multiple, a refusal "
            "of at least 1 (spec 0029 (5), (8), (28), (30), (31), (36), (38))" ) };
    }
    Vec3d sun = Vec3d::Zero();
    if ( s.sun )
    {
        sun = *s.sun;
    }
    else if (
        m.bodies.sun != 0.0 || dynamics::detail::averaged_impl::limited( m ) ||
        ( s.sun_at_epoch && dynamics::detail::averaged_impl::about_moon( m.bodies ) ) )
    {
        // Spec 0041 (6): about the model's centre (the Moon's or the Earth's), in the transfer's frame.
        const auto place = dynamics::sun_place( m.bodies, s.time );
        sun = Vec3d{ place[0], place[1], place[2] };
    }
    else if ( s.sun_at_epoch )
    {
        const Vec3d eme = dynamics::low_precision_sun( ( m.bodies.epoch + s.time ) / ( 86400.0 * 36525.0 ) );
        sun = m.bodies.frame * eme;
    }
    if ( !( sun.norm() > 0.0 ) )
    {
        return std::unexpected{ error(
            "the Sun's direction: given, the model's bodies, eclipses or zone, or at its bodies' epoch (spec 0029 "
            "(2))" ) };
    }
    sun = unit( sun );
    auto d = std::make_shared< Data >(
        Data{ .setup = s, .points = {}, .h = 2.0 * std::numbers::pi / static_cast< double >( s.intervals ) } );
    if ( std::isnan( s.cone ) ) // (30): the mesh's
    {
        d->setup.cone = dynamics::mesh_cone( s.intervals );
    }
    const auto& x = s.x;
    const double a = x[0] / ( 1.0 - x[1] * x[1] - x[2] * x[2] );
    const double n = std::sqrt( m.mu / ( a * a * a ) );
    // (36): the smoothing's weights against what the revolution asks where the body could do far more (the data's
    // setup holds the weights as used, as it does the cone).
    const double smoothing = dynamics::smoothing_factor( s.limits.acceleration, n, s.smoothing );
    d->setup.slewing *= smoothing;
    d->setup.jerk *= smoothing;
    const double fraction = std::isnan( s.fraction ) ? m.fraction : s.fraction;
    const dynamics::At< double > at{ s.time };
    std::optional< dynamics::ThrustSwitch< double > > sw;
    if ( fraction < 1.0 )
    {
        sw = dynamics::thrust_switch( x, s.lambda, m, fraction, at );
    }
    d->coasts = fraction < 1.0 || m.eclipses || m.sun_exclusion > 0.0;
    d->coasting = true; // (30): the pointing rows with their slacks at every point, the midpoints' cone
    const std::size_t count = 2 * s.intervals;
    for ( std::size_t k = 0; k < count; ++k )
    {
        Point p;
        p.F = 0.5 * d->h * static_cast< double >( k );
        const double longitude = dynamics::true_longitude( x[1], x[2], p.F );
        p.tau = ( 1.0 - x[1] * std::cos( p.F ) - x[2] * std::sin( p.F ) ) / n;
        const dynamics::Equinoctial< double > el{
            .p = x[0], .f = x[1], .g = x[2], .h = x[3], .k = x[4], .L = longitude
        };
        const Vec6d state = dynamics::state( el, m.mu );
        p.longitude = longitude;
        p.position = state.head< 3 >();
        const auto rtn = dynamics::rtn_axes( Vec3d{ state.head< 3 >() }, Vec3d{ state.tail< 3 >() } );
        const auto law = dynamics::steering_at( x, s.lambda, longitude, m );
        p.t = unit( rtn.axes[0] * law.direction[0] + rtn.axes[1] * law.direction[1] + rtn.axes[2] * law.direction[2] );
        auto across = Vec3d{ cross( p.t, rtn.axes[2] ) };
        if ( across.norm() < 1e-6 ) // the thrust along the orbit's normal: across it in the plane
        {
            across = Vec3d{ cross( p.t, rtn.axes[0] ) };
        }
        p.u1 = unit( across );
        p.u2 = Vec3d{ cross( p.t, p.u1 ) };
        p.light = dynamics::light_at( x, longitude, m, at );
        const Weights weights = weights_at( s, sw, longitude );
        p.w = weights.thrust;
        p.bound = dynamics::midpoint_bound( weights.bound, d->setup.cone, k ); // (19), (28), (30)
        p.sun = sun;
        d->points.push_back( p );
    }
    for ( std::size_t i = 0; i < s.intervals; ++i )
    {
        d->points[2 * i].weight += d->h / 6.0;
        d->points[2 * i + 1].weight += 4.0 * d->h / 6.0;
        d->points[2 * i + 2 < count ? 2 * i + 2 : 0].weight += d->h / 6.0;
    }
    double total = 0.0;
    double period = 0.0;
    for ( const auto& p : d->points )
    {
        total += p.weight * p.tau * p.light;
        period += p.weight * p.tau;
    }
    d->total = total > 0.0 ? total : 1.0;
    d->period = period;
    return d;
}

// A quaternion (scalar first) from the body's axes in the frame (the columns X, Y, Z), Shepperd's way.
[[nodiscard]] inline Eigen::Vector4d quaternion( const Vec3d& X, const Vec3d& Y, const Vec3d& Z )
{
    Mat3d r;
    r.col( 0 ) = X;
    r.col( 1 ) = Y;
    r.col( 2 ) = Z;
    const double tr = r.trace();
    Eigen::Vector4d q;
    if ( tr >= r( 0, 0 ) && tr >= r( 1, 1 ) && tr >= r( 2, 2 ) )
    {
        const double s = 2.0 * std::sqrt( 1.0 + tr );
        q = Eigen::Vector4d{ 0.25 * s, ( r( 2, 1 ) - r( 1, 2 ) ) / s, ( r( 0, 2 ) - r( 2, 0 ) ) / s,
                             ( r( 1, 0 ) - r( 0, 1 ) ) / s };
    }
    else if ( r( 0, 0 ) >= r( 1, 1 ) && r( 0, 0 ) >= r( 2, 2 ) )
    {
        const double s = 2.0 * std::sqrt( 1.0 + r( 0, 0 ) - r( 1, 1 ) - r( 2, 2 ) );
        q = Eigen::Vector4d{ ( r( 2, 1 ) - r( 1, 2 ) ) / s, 0.25 * s, ( r( 0, 1 ) + r( 1, 0 ) ) / s,
                             ( r( 0, 2 ) + r( 2, 0 ) ) / s };
    }
    else if ( r( 1, 1 ) >= r( 2, 2 ) )
    {
        const double s = 2.0 * std::sqrt( 1.0 - r( 0, 0 ) + r( 1, 1 ) - r( 2, 2 ) );
        q = Eigen::Vector4d{ ( r( 0, 2 ) - r( 2, 0 ) ) / s, ( r( 0, 1 ) + r( 1, 0 ) ) / s, 0.25 * s,
                             ( r( 1, 2 ) + r( 2, 1 ) ) / s };
    }
    else
    {
        const double s = 2.0 * std::sqrt( 1.0 - r( 0, 0 ) - r( 1, 1 ) + r( 2, 2 ) );
        q = Eigen::Vector4d{ ( r( 1, 0 ) - r( 0, 1 ) ) / s, ( r( 0, 2 ) + r( 2, 0 ) ) / s,
                             ( r( 1, 2 ) + r( 2, 1 ) ) / s, 0.25 * s };
    }
    return q.normalized();
}

// The body rates of a quaternion's rate: omega = 2 conj( q ) (x) dq / dt, its vector part.
[[nodiscard]] inline Vec3d body_rates( const Eigen::Vector4d& q, const Eigen::Vector4d& dq )
{
    const double w = q[0];
    const Vec3d v{ -q[1], -q[2], -q[3] }; // conj( q )
    const Vec3d u{ dq[1], dq[2], dq[3] };
    return 2.0 * ( w * u + dq[0] * v + Vec3d{ cross( v, u ) } );
}

struct Guess
{
    Eigen::VectorXd z;
    double rate{ 0.0 };
    double acceleration{ 0.0 };
};

// (9): the times of the 2 M points from F = 0, the revolution's period at the end (the trapezoid in F of dt / dF).
[[nodiscard]] inline std::vector< double > times_of( const Data& d )
{
    const std::size_t count = d.count();
    std::vector< double > t( count + 1, 0.0 );
    for ( std::size_t k = 1; k <= count; ++k )
    {
        t[k] = t[k - 1] + 0.25 * d.h * ( d.points[k - 1].tau + d.points[k % count].tau );
    }
    return t;
}

// (9): yaw steering's turn psi about the thrust at the points and the wrap (2 M + 1), from u1 towards u2, continuous:
// Y the unit t x s of the sign that keeps it continuous (the turn before's where | t x s | < 1e-3).
[[nodiscard]] inline std::vector< double > yaw_steering( const Data& d )
{
    const std::size_t count = d.count();
    std::vector< double > psi( count + 1, 0.0 );
    Vec3d previous = Vec3d::Zero();
    for ( std::size_t k = 0; k <= count; ++k )
    {
        const Point& p = d.points[k % count];
        auto y = Vec3d{ cross( p.t, p.sun ) };
        if ( y.norm() < 1e-3 && previous.norm() > 0.0 ) // the Sun on the thrust's line: keep the turn before's
        {
            y = previous - previous.dot( p.t ) * p.t;
        }
        if ( y.norm() < 1e-12 ) // the first point on the Sun's line: any axis across the thrust
        {
            y = p.u1;
        }
        y = unit( y );
        if ( previous.norm() > 0.0 && y.dot( previous ) < 0.0 )
        {
            y = -y;
        }
        previous = y;
        psi[k] = std::atan2( y.dot( p.u2 ), y.dot( p.u1 ) );
        if ( k > 0 ) // continuous
        {
            psi[k] += 2.0 * std::numbers::pi * std::round( ( psi[k - 1] - psi[k] ) / ( 2.0 * std::numbers::pi ) );
        }
    }
    return psi;
}

// The attitude, its rates and accelerations at the 2 M points from a turn psi (2 M + 1, the wrap's last), the rates and
// accelerations by central differences in time across the wrap; the wrap's sign.
struct Kinematics
{
    std::vector< Eigen::Vector4d > q;
    std::vector< Vec3d > omega;
    std::vector< Vec3d > alpha;
    double sign{ 1.0 };
    double rate{ 0.0 };
    double acceleration{ 0.0 };
};

[[nodiscard]] inline Kinematics kinematics(
    const Data& d, const std::vector< double >& psi, const std::vector< double >& t )
{
    const std::size_t count = d.count();
    Kinematics out{ .q = std::vector< Eigen::Vector4d >( count + 1 ), .omega = {}, .alpha = {} };
    for ( std::size_t k = 0; k <= count; ++k )
    {
        const Point& p = d.points[k % count];
        const Vec3d y = std::cos( psi[k] ) * p.u1 + std::sin( psi[k] ) * p.u2;
        out.q[k] = quaternion( Vec3d{ cross( y, p.t ) }, y, p.t );
        if ( k > 0 && out.q[k].dot( out.q[k - 1] ) < 0.0 )
        {
            out.q[k] = -out.q[k];
        }
    }
    out.sign = out.q[count].dot( out.q[0] ) < 0.0 ? -1.0 : 1.0;
    const double period = t[count];
    const auto n = static_cast< std::ptrdiff_t >( count );
    // Point j of the periodic extension: its quaternion (the wrap's sign across it) and its time.
    const auto at = [&]( std::ptrdiff_t j ) -> std::pair< Eigen::Vector4d, double >
    {
        const std::ptrdiff_t wrapped = ( ( j % n ) + n ) % n;
        double turns = 0.0;
        if ( j < 0 )
        {
            turns = -1.0;
        }
        else if ( j >= n )
        {
            turns = 1.0;
        }
        const double sign = turns != 0.0 ? out.sign : 1.0;
        return { sign * out.q[static_cast< std::size_t >( wrapped )],
                 t[static_cast< std::size_t >( wrapped )] + turns * period };
    };
    const auto time_at = [&]( std::ptrdiff_t j ) { return at( j ).second; };
    out.omega.resize( count );
    out.alpha.resize( count );
    for ( std::ptrdiff_t k = 0; k < n; ++k )
    {
        const auto [qa, ta] = at( k - 1 );
        const auto [qb, tb] = at( k + 1 );
        out.omega[static_cast< std::size_t >( k )] =
            body_rates( out.q[static_cast< std::size_t >( k )], ( qb - qa ) / ( tb - ta ) );
    }
    for ( std::ptrdiff_t k = 0; k < n; ++k )
    {
        const auto before = static_cast< std::size_t >( ( k + n - 1 ) % n );
        const auto after = static_cast< std::size_t >( ( k + 1 ) % n );
        const auto here = static_cast< std::size_t >( k );
        out.alpha[here] = ( out.omega[after] - out.omega[before] ) / ( time_at( k + 1 ) - time_at( k - 1 ) );
        out.rate = std::max( out.rate, out.omega[here].cwiseAbs().maxCoeff() );
        out.acceleration = std::max( out.acceleration, out.alpha[here].cwiseAbs().maxCoeff() );
    }
    return out;
}

// (9): psi smoothed in time by a periodic Gaussian of width sigma [s], about the trend of its turn over the revolution.
[[nodiscard]] inline std::vector< double > smoothed(
    const std::vector< double >& psi, const std::vector< double >& t, double sigma )
{
    const std::size_t count = psi.size() - 1;
    const double period = t[count];
    const double turn = psi[count] - psi[0];
    std::vector< double > rest( count );
    std::vector< double > weight( count );
    for ( std::size_t j = 0; j < count; ++j )
    {
        rest[j] = psi[j] - turn * t[j] / period;
        weight[j] = 0.5 * ( t[j + 1] - ( j > 0 ? t[j - 1] : t[count - 1] - period ) );
    }
    std::vector< double > out( count + 1 );
    for ( std::size_t i = 0; i < count; ++i )
    {
        double sum = 0.0;
        double norm = 0.0;
        for ( std::size_t j = 0; j < count; ++j )
        {
            for ( const double turns : { -1.0, 0.0, 1.0 } )
            {
                const double x = ( t[i] - t[j] - turns * period ) / sigma;
                const double w = weight[j] * std::exp( -0.5 * x * x );
                sum += w * rest[j];
                norm += w;
            }
        }
        out[i] = sum / norm + turn * t[i] / period;
    }
    out[count] = out[0] + turn;
    return out;
}

// (9): the first guess. Yaw steering (its largest rate and acceleration: what the ideal asks) where it keeps within 95
// % of the limits; else its turn about the thrust smoothed in time, the narrowest Gaussian (from the points' mean
// spacing, doubling up to an eighth of the period) whose attitude keeps within them, or the one nearest to them. The
// rates and accelerations by differences, clamped to the limits; the wrap's sign; rho 1.
[[nodiscard]] inline Guess first_guess( Data& d )
{
    const std::size_t count = d.count();
    const auto& limits = d.setup.limits;
    const std::vector< double > t = times_of( d );
    const std::vector< double > psi = yaw_steering( d );
    Kinematics best = kinematics( d, psi, t );
    Guess out{ .z = Eigen::VectorXd::Zero( d.unknowns() ), .rate = best.rate, .acceleration = best.acceleration };
    const auto excess = [&]( const Kinematics& k )
    { return std::max( k.rate / limits.rate, k.acceleration / limits.acceleration ); };
    constexpr double margin = 0.95;
    const double period = t[count];
    double sigma = period / static_cast< double >( count );
    while ( excess( best ) > margin && sigma <= 0.125 * period )
    {
        Kinematics k = kinematics( d, smoothed( psi, t, sigma ), t );
        sigma *= 2.0;
        if ( excess( k ) < excess( best ) )
        {
            best = std::move( k );
        }
    }
    d.sign = best.sign;
    out.z[d.scale_column()] = 1.0;
    for ( std::size_t k = 0; k < count; ++k )
    {
        const Eigen::Index c = d.column( k );
        out.z.segment< 4 >( c ) = best.q[k];
        for ( int j = 0; j < 3; ++j )
        {
            out.z[c + 4 + j] = std::clamp( best.omega[k][j] / limits.rate, -1.0, 1.0 );
            out.z[c + 7 + j] = std::clamp( best.alpha[k][j] / limits.acceleration, -1.0, 1.0 );
        }
    }
    return out;
}

// Revision 6: a solve's answer's largest violation over its tolerance (its residual g - target, the problem's
// tolerances), as the SQP reports each iteration's.
[[nodiscard]] inline double violation( const SparseProblem& p, const Eigen::VectorXd& residual )
{
    double out = 0.0;
    const std::size_t rows = std::min( p.constraints.size(), static_cast< std::size_t >( residual.size() ) );
    for ( std::size_t i = 0; i < rows; ++i )
    {
        out = std::max( out, std::fabs( residual[static_cast< Eigen::Index >( i )] ) / p.constraints[i].tolerance );
    }
    return out;
}

// (7): the energy collected over the revolution against its ideal, at z (the slewing's term left out).
[[nodiscard]] inline double power( const Data& d, const Eigen::VectorXd& z )
{
    double out = 0.0;
    for ( std::size_t k = 0; k < d.count(); ++k )
    {
        const Point& p = d.points[k];
        const Eigen::Vector4d q = z.segment< 4 >( d.column( k ) );
        const Axes< double > e = axes( q[0], q[1], q[2], q[3] );
        const double c = e.y[0] * p.sun[0] + e.y[1] * p.sun[1] + e.y[2] * p.sun[2];
        out += ( p.weight * p.tau * p.light / d.total ) * std::sqrt( std::max( 1.0 - c * c, 0.0 ) );
    }
    return out;
}

// The result's fields for the attitude's views (AttitudeResult), from its quaternions on the revolution d.
inline void views_of( const Data& d, AttitudeResult& out )
{
    const std::vector< double > ideal = yaw_steering( d );
    constexpr double pi = std::numbers::pi;
    for ( std::size_t k = 0; k < d.count(); ++k )
    {
        const Point& pt = d.points[k];
        const Eigen::Vector4d& q = out.q[k];
        const auto e = axes( q[0], q[1], q[2], q[3] );
        const Vec3d y{ e.y[0], e.y[1], e.y[2] };
        const Vec3d z{ e.z[0], e.z[1], e.z[2] };
        double yaw = std::atan2( y.dot( pt.u2 ), y.dot( pt.u1 ) );
        if ( k > 0 ) // continuous
        {
            yaw += 2.0 * pi * std::round( ( out.yaw.back() - yaw ) / ( 2.0 * pi ) );
        }
        const double c = y.dot( pt.sun );
        out.true_longitudes.push_back( pt.longitude );
        out.positions.push_back( pt.position );
        out.thrust.push_back( pt.t );
        out.body_y.push_back( y );
        out.body_z.push_back( z );
        out.yaw.push_back( yaw );
        out.node_power.push_back( pt.light * std::sqrt( std::max( 1.0 - c * c, 0.0 ) ) );
    }
    // Yaw steering's by half turns nearest the flown (Y and -Y collect alike).
    const double shift = out.yaw.empty() ? 0.0 : pi * std::round( ( out.yaw.front() - ideal.front() ) / pi );
    for ( std::size_t k = 0; k < d.count(); ++k )
    {
        out.ideal_yaw.push_back( ideal[k] + shift );
    }
    out.sun = d.points.empty() ? Vec3d::Zero() : d.points.front().sun;
}

// (38): what the pointing asks of the body on the revolution d. The mesh points that hold +Z on the law (the even
// points whose bound is the floor's, within its rounding) taken in turn around the revolution: from each to the next
// one, the angle between the law's two directions over the time between them; the largest is the answer, across a
// coast where mesh points lie between the two.
[[nodiscard]] inline AttitudeDemand demand_of( const Data& d )
{
    AttitudeDemand out{ .available = std::numbers::sqrt2 * d.setup.limits.rate };
    const std::size_t n = d.count();
    std::vector< double > times( n, 0.0 );
    for ( std::size_t k = 1; k < n; ++k )
    {
        times[k] = times[k - 1] + 0.25 * d.h * ( d.points[k - 1].tau + d.points[k].tau );
    }
    std::vector< std::size_t > held;
    for ( std::size_t k = 0; k < n; k += 2 )
    {
        if ( d.points[k].bound < 2.0 * dynamics::pointing_floor )
        {
            held.push_back( k );
        }
    }
    if ( held.size() < 2 )
    {
        return out;
    }
    for ( std::size_t j = 0; j < held.size(); ++j )
    {
        const std::size_t a = held[j];
        const std::size_t b = held[( j + 1 ) % held.size()];
        const double duration = b > a ? times[b] - times[a] : d.period - times[a] + times[b];
        const double angle =
            std::atan2( d.points[a].t.cross( d.points[b].t ).norm(), d.points[a].t.dot( d.points[b].t ) );
        const double rate = angle / duration;
        if ( rate > out.rate )
        {
            out.rate = rate;
            out.time = times[a];
            out.duration = duration;
            out.coast = ( b > a ? b - a : n - a + b ) > 2;
        }
    }
    return out;
}

// (10): the result's fields at z on the revolution d (its sqp and first guess's fields left to the caller).
[[nodiscard]] inline AttitudeResult result_of( const Data& d, const Eigen::VectorXd& z )
{
    AttitudeResult out{};
    out.power = power( d, z );
    double time = 0.0;
    for ( std::size_t k = 0; k < d.count(); ++k )
    {
        const auto& pt = d.points[k];
        if ( k > 0 )
        {
            time += 0.25 * d.h * ( d.points[k - 1].tau + pt.tau );
        }
        const Eigen::Index col = d.column( k );
        const Eigen::Vector4d q = z.segment< 4 >( col );
        out.longitudes.push_back( pt.F );
        out.times.push_back( time );
        out.q.emplace_back( q / q.norm() );
        out.rates.emplace_back( d.setup.limits.rate * Vec3d{ z.segment< 3 >( col + 4 ) } );
        // (29): a midpoint's acceleration is its interval's ends' mean (its own unknown is not read).
        const Vec3d alpha =
            k % 2 == 0
                ? Vec3d{ z.segment< 3 >( col + 7 ) }
                : Vec3d{ 0.5 * ( z.segment< 3 >( d.column( k - 1 ) + 7 ) + z.segment< 3 >( d.column( k + 1 ) + 7 ) ) };
        out.accelerations.emplace_back( d.setup.limits.acceleration * alpha );
        out.weights.push_back( pt.w );
        const auto e = axes( q[0], q[1], q[2], q[3] );
        const Vec3d plus{ e.z[0], e.z[1], e.z[2] };
        // The angle by atan2 (acos loses half the digits near 0).
        const double angle = std::atan2( Vec3d{ cross( plus, pt.t ) }.norm(), plus.dot( pt.t ) );
        double& largest = pt.w >= dynamics::thrusting ? out.pointing : out.coast_pointing;
        largest = std::max( largest, angle );
        if ( k % 2 == 0 && pt.w >= dynamics::thrusting )
        {
            out.mesh_pointing = std::max( out.mesh_pointing, angle );
        }
    }
    views_of( d, out );
    return out;
}

} // namespace detail::attitude_impl

// Spec 0029 increment 1: one design point's revolution in attitude as a sparse problem, and its first guess (9) with
// the yaw steering's largest rate and acceleration.
struct AttitudeProblem
{
    SparseProblem problem;
    Eigen::VectorXd z;
    std::shared_ptr< const detail::attitude_impl::Data > data;
    double guess_rate{ 0.0 };
    double guess_acceleration{ 0.0 };
};

[[nodiscard]] std::expected< AttitudeProblem, Error > attitude_problem( const AttitudeSetup& s );

// (12): the attitude's solver options: the objective (the power lost, near 0) unscaled; a met point done where its step
// promises less than 1e-9 of the merit (the violation at its rounding, the objective flat: the filter would take steps
// on the rounding's noise).
[[nodiscard]] SqpOptions attitude_options();

// A revolution's result from its problem (its first guess in `z`) and the SQP's answer: the attitude at the answer, its
// figures and the first guess's (9).
[[nodiscard]] AttitudeResult attitude_result( const AttitudeProblem& start, SqpResult r );

// Spec 0029 increment 1: one design point's revolution in attitude, the most power within the limits.
[[nodiscard]] std::expected< AttitudeResult, Error > attitude_over_revolution(
    const AttitudeSetup& s, const SqpOptions& options = attitude_options() );

} // namespace lunorbit::problem
