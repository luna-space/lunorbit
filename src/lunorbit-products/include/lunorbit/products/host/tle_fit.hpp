// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// SGP4's elements fitted to an ephemeris (spec 0023, "The fit"), tier H: the seven elements (or six, B* held) that
// bring SGP4's positions closest to the ephemeris's in TEME at its samples, eq. (3), by Gauss-Newton with step
// halving; the Jacobian from duals through SGP4. The epoch is the TLE's own (its day of the year to the 1e-8 the
// format writes), so that the written elements are those fitted. The errors stated: of the fitted elements (the
// OMM's) and of the elements as the TLE's columns round them.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <format>
#include <numbers>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <Eigen/Core>
#include <Eigen/QR>

#include "lunorbit/dynamics/sgp4.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/products/host/tle.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/host/oem.hpp"
#include "lunorbit/time_frames/teme.hpp"

namespace lunorbit::products
{

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them

struct TleFitSettings
{
    Duration step{ Duration::from_seconds( 60 ) };
    std::optional< Tdb > epoch{}; // none: the span's start
    std::optional< Tdb > start{}; // none: the orbit's (the epoch's segment's) start
    std::optional< Tdb > end{};   // none: its end
    bool estimate_bstar{ true };
    double bstar{ 0.0 }; // held at this when not estimated
    int max_iterations{ 30 };
};

// A fit's position errors against the ephemeris [km]: RMS, in RTN, the largest, at the span's end.
struct TleFitErrors
{
    double rms{ 0.0 };
    Vec3d rms_rtn{ Vec3d::Zero() };
    double largest{ 0.0 };
    double at_end{ 0.0 };
};

struct TleFit
{
    Tdb epoch{};
    Tdb start{};
    Tdb end{};
    std::size_t samples{ 0 };
    bool cut{ false }; // the span stops at a segment break (a burn), which SGP4 cannot follow
    dynamics::Sgp4Elements< double > elements{};
    int iterations{ 0 };
    bool converged{ false };
    TleFitErrors fitted{};  // of the elements as fitted (the OMM's)
    TleFitErrors rounded{}; // of the elements as the TLE writes them
};

// NOLINTEND(readability-redundant-member-init)

namespace detail::tle_fit_impl
{

[[nodiscard]] inline Error error( std::string message )
{
    return Error{ .component = "products.tle_fit", .message = std::move( message ) };
}

// A TLE epoch: the TDB epoch whose UTC day of the year has eight decimals, nearest to t; its year and day.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct TleEpoch
{
    Tdb epoch{};
    std::int32_t year{ 2000 };
    double day{ 1.0 };
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline std::expected< TleEpoch, Error > tle_epoch_near( const Tdb& t )
{
    const auto tag = time_frames::oem_time_tag( t, "UTC" );
    if ( !tag )
    {
        return std::unexpected{ tag.error() };
    }
    const auto& time = tag->time;
    const double seconds = static_cast< double >( time.hour * 3600 + time.minute * 60 + time.second ) +
                           static_cast< double >( time.attoseconds ) * 1e-18;
    const double day = std::round( ( time_frames::day_of_year( tag->date ) + seconds / 86400.0 ) * 1e8 ) / 1e8;
    TleEpoch out{ .year = static_cast< std::int32_t >( tag->date.year ), .day = day };
    const auto epoch = tle_epoch( out.year, out.day );
    if ( !epoch )
    {
        return std::unexpected{ epoch.error() };
    }
    out.epoch = *epoch;
    return out;
}

// Spec 0023, "The fit": the epoch the TLE writes nearest `wanted` in the segment that `wanted` lies in (at a burn's own
// epoch the one after it), or the next one inward where that one lies outside it (a day's eighth decimal is 864 us).
struct EpochInOrbit
{
    TleEpoch epoch;
    std::size_t segment{ 0 };
};

[[nodiscard]] inline std::expected< EpochInOrbit, Error > tle_epoch_in( const Orbit& orbit, const Tdb& wanted )
{
    const auto nearest = tle_epoch_near( wanted );
    if ( !nearest )
    {
        return std::unexpected{ nearest.error() };
    }
    const auto in = orbit.covering( wanted );
    const auto k = in ? in : orbit.covering( nearest->epoch ); // a message's orbit may begin just after `wanted`
    if ( !k )
    {
        return std::unexpected{ error( std::format( "the orbit does not reach the epoch {}", wanted ) ) };
    }
    if ( orbit.covers( *k, nearest->epoch ) )
    {
        return EpochInOrbit{ .epoch = *nearest, .segment = *k };
    }
    const Duration digit = Duration::from_microseconds( 864 );
    const OrbitSegment& s = orbit.segments()[*k];
    const auto inward = tle_epoch_near( nearest->epoch < s.start ? nearest->epoch + digit : nearest->epoch - digit );
    if ( !inward )
    {
        return std::unexpected{ inward.error() };
    }
    if ( !orbit.covers( *k, inward->epoch ) )
    {
        return std::unexpected{ error( std::format( "no epoch a TLE writes inside the orbit near {}", wanted ) ) };
    }
    return EpochInOrbit{ .epoch = *inward, .segment = *k };
}

// A sample: its time since the epoch [min], the ephemeris's position in TEME [km], its RTN axes.
struct Sample
{
    double minutes{ 0.0 };
    Vec3d r{ Vec3d::Zero() };
    Eigen::Matrix3d rtn{ Eigen::Matrix3d::Identity() }; // rows: radial, along-track, cross-track
};

[[nodiscard]] inline Eigen::Matrix3d rtn_of( const Vec6d& x )
{
    const Vec3d r = x.head< 3 >().normalized();
    const Vec3d v = x.tail< 3 >();
    const Vec3d n =
        Vec3d{ r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0] }.normalized();
    const Vec3d t{ n[1] * r[2] - n[2] * r[1], n[2] * r[0] - n[0] * r[2], n[0] * r[1] - n[1] * r[0] };
    Eigen::Matrix3d out;
    out.row( 0 ) = r.transpose();
    out.row( 1 ) = t.transpose();
    out.row( 2 ) = n.transpose();
    return out;
}

// SGP4's elapsed minutes count TT (= TAI) between the TDB epochs: TDB's annual term would move a day's samples by 30
// us.
[[nodiscard]] inline double minutes_between( const Tdb& epoch, const Tdb& t )
{
    return ( time_frames::tt_from_tdb( t ) - time_frames::tt_from_tdb( epoch ) ).to_seconds() / 60.0;
}

[[nodiscard]] inline std::expected< std::vector< Sample >, Error > samples_of(
    const Orbit& orbit, const time_frames::EarthOrientationTable& table, std::size_t segment, const Tdb& epoch,
    const Tdb& start, const Tdb& end, const Duration& step )
{
    // A step that ends within a millisecond of the end lands on it (spec 0023, "The fit"): a span counted in another
    // scale than TDB, two days of UTC, is tens of microseconds longer or shorter than its steps, and the end would
    // else be sampled twice.
    const Duration near = Duration::from_milliseconds( 1 );
    std::vector< Sample > out;
    for ( Tdb t = start;; t = t + step )
    {
        const Tdb at = end < t + near ? end : t;
        const auto x = orbit.itrf( segment, at );
        const auto m = time_frames::itrf_from_teme( table, at );
        if ( !x || !m )
        {
            return std::unexpected{ x ? error( describe( m.error() ) ) : x.error() };
        }
        const Vec6d teme = time_frames::teme_state_from_itrf( *m, *x );
        out.push_back(
            Sample{ .minutes = minutes_between( epoch, at ), .r = teme.head< 3 >(), .rtn = rtn_of( teme ) } );
        if ( !( at < end ) )
        {
            break;
        }
    }
    return out;
}

// The osculating elements of a TEME state as SGP4's (Kozai's mean motion from the osculating a): the first guess.
[[nodiscard]] inline dynamics::Sgp4Elements< double > osculating( const Vec6d& x, double bstar )
{
    constexpr double mu = dynamics::wgs72.mu;
    const Vec3d r = x.head< 3 >();
    const Vec3d v = x.tail< 3 >();
    const Vec3d h{ r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0] };
    const double radius = r.norm();
    const double energy = 0.5 * v.squaredNorm() - mu / radius;
    const double a = -mu / ( 2.0 * energy );
    const Vec3d evec = ( ( v.squaredNorm() - mu / radius ) * r - r.dot( v ) * v ) / mu;
    const double e = evec.norm();
    const double i = std::acos( std::clamp( h[2] / h.norm(), -1.0, 1.0 ) );
    const Vec3d node{ -h[1], h[0], 0.0 };
    const double raan = std::atan2( node[1], node[0] );
    const double turn = 2.0 * std::numbers::pi;
    const double nn = node.norm();
    double argp = std::acos( std::clamp( node.dot( evec ) / ( nn * e ), -1.0, 1.0 ) );
    if ( evec[2] < 0.0 )
    {
        argp = turn - argp;
    }
    double nu = std::acos( std::clamp( evec.dot( r ) / ( e * radius ), -1.0, 1.0 ) );
    if ( r.dot( v ) < 0.0 )
    {
        nu = turn - nu;
    }
    const double ea =
        2.0 * std::atan2( std::sqrt( 1.0 - e ) * std::sin( nu / 2.0 ), std::sqrt( 1.0 + e ) * std::cos( nu / 2.0 ) );
    const double anomaly = ea - e * std::sin( ea );
    const double n = std::sqrt( mu / ( a * a * a ) ) * 60.0; // rad/min
    return { .mean_motion = n,
             .eccentricity = e,
             .inclination = i,
             .node = std::fmod( raan + turn, turn ),
             .argument_of_perigee = argp,
             .mean_anomaly = std::fmod( anomaly + turn, turn ),
             .bstar = bstar };
}

using D = math::Dual< double, math::Static< 7 > >;

[[nodiscard]] inline dynamics::Sgp4Elements< D > seeded( const dynamics::Sgp4Elements< double >& e, bool bstar )
{
    return { .mean_motion = D::variable( e.mean_motion, 0 ),
             .eccentricity = D::variable( e.eccentricity, 1 ),
             .inclination = D::variable( e.inclination, 2 ),
             .node = D::variable( e.node, 3 ),
             .argument_of_perigee = D::variable( e.argument_of_perigee, 4 ),
             .mean_anomaly = D::variable( e.mean_anomaly, 5 ),
             .bstar = bstar ? D::variable( e.bstar, 6 ) : D{ e.bstar } };
}

// A negative eccentricity is the same orbit with the perigee half a revolution on: e > 0 kept, the sign moved into
// omega and M (omega + M unchanged), as a TLE can write only e >= 0.
[[nodiscard]] inline dynamics::Sgp4Elements< double > normalised( dynamics::Sgp4Elements< double > e )
{
    if ( e.eccentricity < 0.0 )
    {
        e.eccentricity = -e.eccentricity;
        e.argument_of_perigee += std::numbers::pi;
        e.mean_anomaly -= std::numbers::pi;
    }
    return e;
}

[[nodiscard]] inline dynamics::Sgp4Elements< double > stepped(
    dynamics::Sgp4Elements< double > e, const Eigen::VectorXd& dz, double scale )
{
    e.mean_motion += scale * dz[0];
    e.eccentricity += scale * dz[1];
    e.inclination += scale * dz[2];
    e.node += scale * dz[3];
    e.argument_of_perigee += scale * dz[4];
    e.mean_anomaly += scale * dz[5];
    if ( dz.size() > 6 )
    {
        e.bstar += scale * dz[6];
    }
    return normalised( e );
}

// The residuals (SGP4 minus the ephemeris) and the cost; residuals may be null.
[[nodiscard]] inline std::expected< double, Error > evaluate(
    const dynamics::Sgp4Elements< double >& e, const std::vector< Sample >& samples, Eigen::VectorXd* residuals )
{
    const auto model = dynamics::sgp4_init( e );
    if ( !model )
    {
        return std::unexpected{ error( dynamics::describe( model.error() ) ) };
    }
    if ( residuals != nullptr )
    {
        residuals->resize( static_cast< Eigen::Index >( 3 * samples.size() ) );
    }
    double cost = 0.0;
    for ( std::size_t k = 0; k < samples.size(); ++k )
    {
        const auto x = dynamics::sgp4_propagate( *model, samples[k].minutes );
        if ( !x )
        {
            return std::unexpected{ error( dynamics::describe( x.error() ) ) };
        }
        const Vec3d d = x->head< 3 >() - samples[k].r;
        if ( residuals != nullptr )
        {
            residuals->segment< 3 >( static_cast< Eigen::Index >( 3 * k ) ) = d;
        }
        cost += d.squaredNorm();
    }
    return cost;
}

// The residuals, the cost and the residuals' Jacobian in the elements (six columns, or seven with B*), from duals.
[[nodiscard]] inline std::expected< double, Error > linearise(
    const dynamics::Sgp4Elements< double >& e, const std::vector< Sample >& samples, bool bstar,
    Eigen::VectorXd& residuals, Eigen::MatrixXd& jacobian )
{
    const auto model = dynamics::sgp4_init( seeded( e, bstar ) );
    if ( !model )
    {
        return std::unexpected{ error( dynamics::describe( model.error() ) ) };
    }
    const auto columns = static_cast< Eigen::Index >( bstar ? 7 : 6 );
    residuals.resize( static_cast< Eigen::Index >( 3 * samples.size() ) );
    jacobian.resize( static_cast< Eigen::Index >( 3 * samples.size() ), columns );
    double cost = 0.0;
    for ( std::size_t k = 0; k < samples.size(); ++k )
    {
        const auto x = dynamics::sgp4_propagate( *model, samples[k].minutes );
        if ( !x )
        {
            return std::unexpected{ error( dynamics::describe( x.error() ) ) };
        }
        for ( Eigen::Index i = 0; i < 3; ++i )
        {
            const auto row = static_cast< Eigen::Index >( 3 * k ) + i;
            const double d = ( *x )[i].v - samples[k].r[i];
            residuals[row] = d;
            cost += d * d;
            for ( Eigen::Index j = 0; j < columns; ++j )
            {
                jacobian( row, j ) = ( *x )[i].d[static_cast< std::size_t >( j )];
            }
        }
    }
    return cost;
}

// Gauss-Newton with step halving from `e`, the columns scaled to unit length for the QR solve; converged when a step
// moves no sample by more than a micrometre or none lowers the cost.
struct Solved
{
    dynamics::Sgp4Elements< double > elements{};
    int iterations{ 0 };
    bool converged{ false };
};

[[nodiscard]] inline std::expected< Solved, Error > gauss_newton(
    dynamics::Sgp4Elements< double > e, const std::vector< Sample >& samples, bool bstar, int max_iterations )
{
    Solved out;
    Eigen::VectorXd residuals;
    Eigen::MatrixXd jacobian;
    for ( out.iterations = 1; out.iterations <= max_iterations; ++out.iterations )
    {
        const auto cost = linearise( e, samples, bstar, residuals, jacobian );
        if ( !cost )
        {
            return std::unexpected{ cost.error() };
        }
        const Eigen::VectorXd norms = jacobian.colwise().norm().transpose().cwiseMax( 1e-300 );
        const Eigen::MatrixXd scaled = jacobian * norms.cwiseInverse().asDiagonal();
        const Eigen::VectorXd step = -scaled.colPivHouseholderQr().solve( residuals );
        const Eigen::VectorXd dz = step.cwiseQuotient( norms );
        double factor = 1.0;
        bool improved = false;
        for ( int halving = 0; halving < 20 && !improved; ++halving, factor *= 0.5 )
        {
            const auto trial = evaluate( stepped( e, dz, factor ), samples, nullptr );
            improved = trial && *trial <= *cost;
            if ( improved )
            {
                e = stepped( e, dz, factor );
            }
        }
        if ( !improved || ( scaled * step ).cwiseAbs().maxCoeff() < 1e-9 )
        {
            out.converged = true;
            break;
        }
    }
    out.elements = e;
    return out;
}

[[nodiscard]] inline std::expected< TleFitErrors, Error > errors_of(
    const dynamics::Sgp4Elements< double >& e, const std::vector< Sample >& samples )
{
    Eigen::VectorXd residuals;
    const auto cost = evaluate( e, samples, &residuals );
    if ( !cost )
    {
        return std::unexpected{ cost.error() };
    }
    TleFitErrors out;
    Vec3d sum = Vec3d::Zero();
    for ( std::size_t k = 0; k < samples.size(); ++k )
    {
        const Vec3d d = residuals.segment< 3 >( static_cast< Eigen::Index >( 3 * k ) );
        const Vec3d rtn = samples[k].rtn * d;
        sum += rtn.cwiseProduct( rtn );
        out.largest = std::max( out.largest, d.norm() );
        out.at_end = d.norm();
    }
    const auto n = static_cast< double >( samples.size() );
    out.rms_rtn = ( sum / n ).cwiseSqrt();
    out.rms = std::sqrt( sum.sum() / n );
    return out;
}

} // namespace detail::tle_fit_impl

// Spec 0023 (3): SGP4's elements fitted to the orbit over the span; the TLE's rounding of them evaluated with `tle`'s
// identifiers (the elements' fields of `tle` are replaced).
[[nodiscard]] std::expected< TleFit, Error > fit_sgp4(
    const Orbit& orbit, const time_frames::EarthOrientationTable& table, const TleFitSettings& settings );

} // namespace lunorbit::products
