// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// GNSS navigation fixes (spec 0015, "Measurement model", "Initial state" and "Simulator"), tier H: the fixes of one
// receiver, from SP3 files or simulated; the map of a propagated state to a fix in ITRF (eqs. (1)-(3)), for any
// scalar type; a polynomial state from the fixes around an epoch (od.hpp refines it: initial_state).
//
//   const FixSet fixes = estimation::simulate_fixes( truth, t0, x0, epochs, { .sigma_r = 5e-3 }, 42 ).value();
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <format>
#include <numbers>
#include <optional>
#include <random>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/QR>

#include "lunorbit/dynamics/dop853.hpp"
#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/trajectory.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/format.hpp"
#include "lunorbit/time_frames/host/sp3.hpp"

namespace lunorbit::estimation
{

using Gps = time_frames::Epoch< time_frames::TimeScale::GPS >;
using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

// The fixes of one receiver: GPS epochs (increasing), positions [km] and, optionally, velocities [km/s] in ITRF, with
// standard deviations per axis.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct FixSet
{
    std::vector< Gps > epochs{};
    std::vector< Vec3d > positions{};
    std::vector< Vec3d > velocities{}; // empty: positions only; otherwise one per epoch
    double sigma_r{ 0.0 };             // km
    double sigma_v{ 0.0 };             // km/s
};
// NOLINTEND(readability-redundant-member-init)

// Spec 0015 (1): the TDB epoch of a GPS epoch (GPS -> TT exactly, TT -> TDB by spec 0011 (2)).
[[nodiscard]] inline Tdb tdb_of( const Gps& t )
{
    return time_frames::tdb_from_tt( time_frames::convert< time_frames::TimeScale::TT >( t ) );
}

// The fixes of one satellite of an SP3 file (positions, and velocities when every record has one), with the given
// standard deviations. The frame of the file is taken as ITRF (spec 0015, "Data").
[[nodiscard]] FixSet fixes_from_sp3( const time_frames::Sp3Satellite& satellite, double sigma_r, double sigma_v );

// The fixes whose TDB epochs lie in [ t0, t1 ].
[[nodiscard]] FixSet fixes_within( const FixSet& fixes, const Tdb& t0, const Tdb& t1 );

// Eqs. (2), (3) at one epoch as a linear map of the ICRF state: position M r, velocity M v + N r, with M = R^T and
// N = -R^T R_dot R^T (R: ITRF -> ICRF).
struct ItrfMap
{
    Mat3d m{ Mat3d::Identity() };
    Mat3d n{ Mat3d::Zero() };
    Mat3d r{ Mat3d::Identity() }; // R itself, for residuals back in ICRF
};

[[nodiscard]] inline std::expected< ItrfMap, Error > itrf_map(
    const time_frames::EarthOrientationTable& table, const Tdb& t )
{
    const auto rot = time_frames::itrf_to_icrf( table, t );
    if ( !rot )
    {
        return std::unexpected{ Error{
            .component = "estimation.fixes",
            .message = std::format( "no Earth orientation at {}: {}", t, describe( rot.error() ) ) } };
    }
    const Mat3d m = rot->r.transpose();
    return ItrfMap{ .m = m, .n = -( m * rot->r_dot * m ), .r = rot->r };
}

// Eqs. (2), (3): the fix (ITRF position and velocity) of an ICRF state, for any scalar type; each element summed in
// a fixed order.
template< class T >
[[nodiscard]] Vec< T, 6 > to_itrf( const ItrfMap& map, const Vec< T, 6 >& x )
{
    Vec< T, 6 > out;
    for ( int i = 0; i < 3; ++i )
    {
        out[i] = map.m( i, 0 ) * x[0] + map.m( i, 1 ) * x[1] + map.m( i, 2 ) * x[2];
        out[3 + i] = map.m( i, 0 ) * x[3] + map.m( i, 1 ) * x[4] + map.m( i, 2 ) * x[5] + map.n( i, 0 ) * x[0] +
                     map.n( i, 1 ) * x[1] + map.n( i, 2 ) * x[2];
    }
    return out;
}

// Spec 0015 (2a): the state with its position moved by the offset o [km] in the RTN axes of ( r, v ) (spec 0014 (13)),
// the velocity unchanged; for any scalar type, so that o's columns and the axes' dependence on the state carry over.
template< class T >
[[nodiscard]] Vec< T, 6 > with_offset( const Vec< T, 6 >& x, const Vec3< T >& o )
{
    const Vec3< T > r = x.template head< 3 >();
    const Vec3< T > v = x.template tail< 3 >();
    const auto rtn = dynamics::rtn_axes( r, v );
    Vec< T, 6 > out = x;
    for ( int i = 0; i < 3; ++i )
    {
        out[i] = r[i] + ( rtn.axes[0][i] * o[0] + rtn.axes[1][i] * o[1] + rtn.axes[2][i] * o[2] );
    }
    return out;
}

// Spec 0015, "Initial state": a polynomial in each axis, of degree `degree` lowered to n - 3 for n fixes (at least 3,
// so at least 6 fixes), fitted by least squares to the fixes within `window` of t0 rotated to ICRF; then (od.hpp,
// initial_state) the state alone fitted to the fixes of [ t0, t0 + refine ] on the model; refine 0: the polynomial's.
struct InitialStateSettings
{
    int degree{ 8 }; // the largest
    time_frames::Duration window{ time_frames::Duration::from_minutes( 10 ) };
    time_frames::Duration refine{ time_frames::Duration::from_minutes( 30 ) };
};

// The polynomial part of the initial state.
[[nodiscard]] std::expected< Vec6d, Error > polynomial_state(
    const dynamics::Model& model, const FixSet& fixes, const Tdb& t0, const InitialStateSettings& settings = {} );

// Gaussian numbers for the simulator (spec 0015, "Simulator"; ADR-0019): uniform numbers from std::mt19937_64, whose
// output the standard fixes, as 53-bit doubles in (0, 1]; the Box-Muller transform, two numbers per pair.
class Gaussian
{
public:
    explicit Gaussian( std::uint64_t seed )
        : engine_{ seed }
    {
    }

    [[nodiscard]] double uniform() { return ( static_cast< double >( engine_() >> 11U ) + 1.0 ) * 0x1p-53; }

    [[nodiscard]] double operator()()
    {
        if ( spare_ )
        {
            const double s = *spare_;
            spare_.reset();
            return s;
        }
        const double radius = std::sqrt( -2.0 * std::log( uniform() ) );
        const double angle = 2.0 * std::numbers::pi * uniform();
        spare_ = radius * std::sin( angle );
        return radius * std::cos( angle );
    }

private:
    std::mt19937_64 engine_;
    std::optional< double > spare_;
};

// The errors of simulated fixes: Gaussian per axis; a fraction of the fixes gets an extra position error of the given
// size in a random direction (outliers); the antenna's constant offset in the orbit's RTN axes (eq. (2a)).
struct Noise
{
    double sigma_r{ 0.0 };          // km
    double sigma_v{ 0.0 };          // km/s
    bool velocities{ true };        // simulate velocities
    double outlier_fraction{ 0.0 }; // of the fixes
    double outlier_size{ 0.0 };     // km
    Vec3d antenna{ Vec3d::Zero() }; // km
};

// Spec 0015, "Simulator": fixes at the GPS epochs (increasing, not before t0) of the state x0 at t0 propagated on the
// model (DOP853 at 1e-13), which needs earth_orientation.
[[nodiscard]] std::expected< FixSet, Error > simulate_fixes(
    const dynamics::Model& model, const Tdb& t0, const Vec6d& x0, std::span< const Gps > epochs, const Noise& noise,
    std::uint64_t seed );

} // namespace lunorbit::estimation
