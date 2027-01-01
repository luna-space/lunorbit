// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The point functions' catalogue (spec 0032 sections 7.4, 9.2, 9.3, 10.2 and 11.4; section 10.5, increments 6.10 and
// 6.11),
// tier H: each function's traits (its unit, body, axes, mean, wrap, tolerance), its names in the documents and the
// line's head `[mean] [BODY.]FUNCTION[(AXES)]`; a function's setup (its body's gm, its axes, a station's place, its
// body's chain about the centre) with its axes' rows and the state taken about its body. The problem's constraints
// and objective and the arcs' events (section 10.6) read it; the values are the tier-K `point_function.hpp`'s. The
// setup is built by `function_setup` (`trajectory_flight.hpp`), which reads the dynamics' model.
#include <algorithm>
#include <array>
#include <cstddef>
#include <expected>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "lunorbit/dynamics/drag.hpp"
#include "lunorbit/dynamics/host/body_chain.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/dynamics/host/universe_config.hpp"
#include "lunorbit/dynamics/orbit_axes.hpp"
#include "lunorbit/dynamics/point_function.hpp"
#include "lunorbit/host/config/line.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/scalars.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/dual.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/station.hpp"
#include "lunorbit/time_frames/time_error.hpp"

namespace lunorbit::dynamics
{

// A function's row in the catalogue (sections 7.4, 9.2, 9.3 and 10.2): its unit (an epoch's values are epochs, held as
// seconds from 2000-01-01T00:00:00 TDB, its tolerance a time), whether it has a body, axes and a mean, whether it is an
// angle taken across its wrap, its default tolerance in its unit, whether its axes are its body's body-fixed ones,
// whether it is a station's (its prefix names a station), and whether a station's needs a body (spec 0037 (9)).
struct FunctionTraits
{
    config::Unit unit{};
    bool body{ true };
    bool axes{ false };
    bool mean{ false };
    bool wraps{ false };
    double tolerance{ 0.0 };
    bool epoch{ false };
    bool fixed{ false };
    bool station{ false };
    bool past_body{ false };
};

[[nodiscard]] constexpr FunctionTraits traits( PointFunction f ) noexcept
{
    namespace u = config::units;
    constexpr double metre = 1e-3; // km
    constexpr double angle = 1e-6; // rad
    switch ( f )
    {
    case PointFunction::SemiMajorAxis:
    case PointFunction::PerigeeRadius:
    case PointFunction::ApogeeRadius:
        return { .unit = u::length, .mean = true, .tolerance = metre };
    case PointFunction::Eccentricity:
        return { .unit = u::ratio, .mean = true, .tolerance = 1e-6 };
    case PointFunction::Inclination:
        return { .unit = u::angle, .axes = true, .mean = true, .tolerance = angle };
    case PointFunction::Node:
    case PointFunction::ArgumentOfPerigee:
    case PointFunction::ArgumentOfLatitude:
        return { .unit = u::angle, .axes = true, .mean = true, .wraps = true, .tolerance = angle };
    case PointFunction::TrueAnomaly:
        return { .unit = u::angle, .wraps = true, .tolerance = angle };
    case PointFunction::Radius:
        return { .unit = u::length, .tolerance = metre };
    case PointFunction::Speed:
        return { .unit = u::velocity, .tolerance = 1e-6 };
    case PointFunction::X:
    case PointFunction::Y:
    case PointFunction::Z:
        return { .unit = u::length, .axes = true, .tolerance = metre };
    case PointFunction::Vx:
    case PointFunction::Vy:
    case PointFunction::Vz:
        return { .unit = u::velocity, .axes = true, .tolerance = 1e-6 };
    case PointFunction::RadialVelocity:
        return { .unit = u::velocity, .tolerance = 1e-6 };
    case PointFunction::Mass:
        return { .unit = u::mass, .body = false, .tolerance = 1e-3 };
    case PointFunction::Epoch:
        return { .unit = u::time, .body = false, .tolerance = 1e-3, .epoch = true };
    case PointFunction::Longitude:
        return { .unit = u::angle, .axes = true, .wraps = true, .tolerance = angle, .fixed = true };
    case PointFunction::Latitude:
        return { .unit = u::angle, .axes = true, .tolerance = angle, .fixed = true };
    case PointFunction::Height:
        return { .unit = u::length, .axes = true, .tolerance = metre, .fixed = true };
    case PointFunction::Elevation:
    case PointFunction::AboveMask:
        return { .unit = u::angle, .body = false, .tolerance = angle, .station = true };
    case PointFunction::Azimuth:
        return { .unit = u::angle, .body = false, .wraps = true, .tolerance = angle, .station = true };
    case PointFunction::Range:
        return { .unit = u::length, .body = false, .tolerance = metre, .station = true };
    case PointFunction::RangeRate:
        return { .unit = u::velocity, .body = false, .tolerance = 1e-6, .station = true };
    case PointFunction::Clearance:
        return { .unit = u::length, .body = false, .tolerance = metre, .station = true, .past_body = true };
    case PointFunction::Jacobi:
        return { .unit = u::ratio, .body = false, .axes = true, .tolerance = 1e-9 };
    case PointFunction::C3:
        return { .unit = u::specific_energy, .tolerance = 1e-6 };
    case PointFunction::VInfinity:
        return { .unit = u::velocity, .tolerance = 1e-6 };
    case PointFunction::BDotR:
    case PointFunction::BDotT:
        return { .unit = u::length, .axes = true, .tolerance = metre };
    case PointFunction::IncomingRightAscension:
    case PointFunction::OutgoingRightAscension:
        return { .unit = u::angle, .axes = true, .wraps = true, .tolerance = angle };
    case PointFunction::IncomingDeclination:
    case PointFunction::OutgoingDeclination:
    case PointFunction::FlightPathAngle:
        return { .unit = u::angle, .axes = true, .tolerance = angle };
    case PointFunction::DeltaV:
        return { .unit = u::velocity, .body = false, .tolerance = 1e-6 };
    case PointFunction::Light:
        return { .unit = u::ratio, .tolerance = 1e-9 };
    case PointFunction::Penumbra:
    case PointFunction::Umbra:
    case PointFunction::Beta:
        return { .unit = u::angle, .tolerance = angle };
    case PointFunction::RightAscension:
        return { .unit = u::angle, .axes = true, .wraps = true, .tolerance = angle };
    case PointFunction::Declination:
        return { .unit = u::angle, .axes = true, .tolerance = angle };
    }
    return {};
}

} // namespace lunorbit::dynamics

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::PointFunction >
{
    using F = lunorbit::dynamics::PointFunction;
    static constexpr std::array names{
        Choice< F >{ .value = F::SemiMajorAxis, .name = "semi_major_axis", .doc = "The semi-major axis [km]." },
        Choice< F >{ .value = F::Eccentricity, .name = "eccentricity", .doc = "The eccentricity." },
        Choice< F >{ .value = F::PerigeeRadius,
                     .name = "perigee_radius",
                     .doc = "The periapsis radius, p / ( 1 + e ) [km], any eccentricity." },
        Choice< F >{
            .value = F::ApogeeRadius, .name = "apogee_radius", .doc = "The apogee's radius, a ( 1 + e ) [km]." },
        Choice< F >{
            .value = F::Inclination, .name = "inclination", .doc = "The inclination to the axes' equator [rad]." },
        Choice< F >{ .value = F::Node,
                     .name = "node",
                     .doc = "The ascending node's right ascension on the axes' equator [rad], across the wrap." },
        Choice< F >{ .value = F::ArgumentOfPerigee,
                     .name = "argument_of_perigee",
                     .doc = "The argument of perigee from the node on the axes' equator [rad], across the wrap." },
        Choice< F >{ .value = F::ArgumentOfLatitude,
                     .name = "argument_of_latitude",
                     .doc = "The argument of latitude from the node on the axes' equator [rad], across the wrap." },
        Choice< F >{
            .value = F::TrueAnomaly, .name = "true_anomaly", .doc = "The true anomaly [rad], across the wrap." },
        Choice< F >{ .value = F::Radius, .name = "radius", .doc = "The distance from the body [km]." },
        Choice< F >{ .value = F::Speed, .name = "speed", .doc = "The speed relative to the body [km/s]." },
        Choice< F >{ .value = F::X, .name = "x", .doc = "The position's x about the body in the axes [km]." },
        Choice< F >{ .value = F::Y, .name = "y", .doc = "The position's y about the body in the axes [km]." },
        Choice< F >{ .value = F::Z, .name = "z", .doc = "The position's z about the body in the axes [km]." },
        Choice< F >{ .value = F::Vx,
                     .name = "vx",
                     .doc = "The velocity's x about the body, relative to the axes as they turn [km/s]." },
        Choice< F >{ .value = F::Vy,
                     .name = "vy",
                     .doc = "The velocity's y about the body, relative to the axes as they turn [km/s]." },
        Choice< F >{ .value = F::Vz,
                     .name = "vz",
                     .doc = "The velocity's z about the body, relative to the axes as they turn [km/s]." },
        Choice< F >{ .value = F::RadialVelocity,
                     .name = "radial_velocity",
                     .doc = "The distance's rate, r . v / |r| [km/s]: zero at an apsis, rising through it at a "
                            "periapsis." },
        Choice< F >{ .value = F::Mass, .name = "mass", .doc = "The spacecraft's mass [kg]; no body." },
        Choice< F >{ .value = F::Epoch, .name = "epoch", .doc = "The point's epoch, in TDB; no body." },
        Choice< F >{ .value = F::Longitude,
                     .name = "longitude",
                     .doc = "The longitude east in the body's body-fixed axes [rad], across the wrap." },
        Choice< F >{ .value = F::Latitude,
                     .name = "latitude",
                     .doc = "The geodetic latitude on the body's ellipsoid, in its body-fixed axes [rad]." },
        Choice< F >{ .value = F::Height,
                     .name = "height",
                     .doc = "The geodetic height above the body's ellipsoid, in its body-fixed axes [km]." },
        Choice< F >{ .value = F::Elevation,
                     .name = "elevation",
                     .doc = "The point's elevation above the station's horizontal plane [rad]; a station's." },
        Choice< F >{ .value = F::Azimuth,
                     .name = "azimuth",
                     .doc = "The point's azimuth from the station, from north towards east [rad], across the wrap; a "
                            "station's." },
        Choice< F >{ .value = F::Range, .name = "range", .doc = "The distance from the station [km]; a station's." },
        Choice< F >{ .value = F::RangeRate,
                     .name = "range_rate",
                     .doc = "The range's rate, positive receding, relative to the turning body [km/s]; a station's." },
        Choice< F >{ .value = F::AboveMask,
                     .name = "above_mask",
                     .doc = "The elevation less the station's mask at the azimuth [rad], at least 0 where it sees the "
                            "point; a station's." },
        Choice< F >{ .value = F::Clearance,
                     .name = "clearance",
                     .doc = "How far the line from the station to the point passes outside a body, named in "
                            "parentheses [km]: negative where the body hides the point; a station's (spec 0037)." },
        Choice< F >{ .value = F::Jacobi,
                     .name = "jacobi",
                     .doc = "The Jacobi constant in axes that turn with two bodies, of date: the state about their "
                            "barycentre, nondimensional (spec 0032 (5)); no body." },
        Choice< F >{ .value = F::C3,
                     .name = "c3",
                     .doc = "The orbit's energy, v^2 - 2 mu / r [km^2/s^2]: negative where bound (spec 0036)." },
        Choice< F >{ .value = F::VInfinity,
                     .name = "v_infinity",
                     .doc = "The speed at infinity, the root of C3 [km/s]; a hyperbola's." },
        Choice< F >{ .value = F::BDotR,
                     .name = "b_dot_r",
                     .doc = "The incoming asymptote's B . R [km], R = S x T, T along S x z of the axes; a "
                            "hyperbola's." },
        Choice< F >{ .value = F::BDotT,
                     .name = "b_dot_t",
                     .doc = "The incoming asymptote's B . T [km], T along S x z of the axes; a hyperbola's." },
        Choice< F >{ .value = F::IncomingRightAscension,
                     .name = "incoming_right_ascension",
                     .doc = "The incoming asymptote's right ascension in the axes [rad], across the wrap; a "
                            "hyperbola's." },
        Choice< F >{ .value = F::IncomingDeclination,
                     .name = "incoming_declination",
                     .doc = "The incoming asymptote's declination in the axes [rad]; a hyperbola's." },
        Choice< F >{ .value = F::OutgoingRightAscension,
                     .name = "outgoing_right_ascension",
                     .doc = "The outgoing asymptote's right ascension in the axes [rad], across the wrap; a "
                            "hyperbola's." },
        Choice< F >{ .value = F::OutgoingDeclination,
                     .name = "outgoing_declination",
                     .doc = "The outgoing asymptote's declination in the axes [rad]; a hyperbola's." },
        Choice< F >{ .value = F::FlightPathAngle,
                     .name = "flight_path_angle",
                     .doc = "The velocity's angle above the local horizontal, relative to the axes as they turn "
                            "[rad]." },
        Choice< F >{ .value = F::DeltaV,
                     .name = "delta_v",
                     .doc = "An impulse's |delta v| [km/s], at an impulse arc's point; the objective's without a "
                            "point: the sum over the impulses." },
        Choice< F >{ .value = F::Light,
                     .name = "light",
                     .doc = "The share of the Sun's disc the body leaves visible: 1 in full light, 0 in its umbra "
                            "(spec 0037)." },
        Choice< F >{ .value = F::Penumbra,
                     .name = "penumbra",
                     .doc =
                         "The body's outer contact with the Sun's disc, c - ( a + b ) [rad]: positive in full light, "
                         "0 at the penumbra's edge (spec 0037)." },
        Choice< F >{ .value = F::Umbra,
                     .name = "umbra",
                     .doc = "The body's inner contact with the Sun's disc, c - |b - a| [rad]: negative in its umbra or "
                            "its annulus (spec 0037)." },
        Choice< F >{ .value = F::Beta,
                     .name = "beta",
                     .doc = "The Sun's elevation above the orbit's plane about the body, asin( h . s ) [rad] (spec "
                            "0037)." },
        Choice< F >{ .value = F::RightAscension,
                     .name = "right_ascension",
                     .doc = "The point's right ascension about the body in the axes [rad], across the wrap (spec "
                            "0037)." },
        Choice< F >{ .value = F::Declination,
                     .name = "declination",
                     .doc = "The point's declination about the body in the axes [rad] (spec 0037)." },
    };
};

namespace lunorbit::dynamics
{

namespace detail::point_function_impl
{

[[nodiscard]] inline std::unexpected< config::LineError > fail( std::size_t offset, std::string message )
{
    return std::unexpected{ config::LineError{ .offset = offset, .message = std::move( message ) } };
}

} // namespace detail::point_function_impl

// A function's head: [mean] [BODY.]FUNCTION[(AXES)], or STATION.FUNCTION[(BODY)] for a station's look (section 9.3) at
// the point or at a body's centre (spec 0037 (8), the body in `body`), or past a body (9): the problem's constraints
// and objective, and the arcs' events (section 10.6).
// NOLINTBEGIN(readability-redundant-member-init)
struct FunctionHead
{
    PointFunction function{ PointFunction::SemiMajorAxis };
    std::optional< config::Ref< UniverseBody > > body{};
    std::optional< config::Ref< UniverseStation > > station{};
    std::optional< config::Ref< UniverseAxes > > axes{};
    bool mean{ false };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::point_function_impl
{

// The head's parenthesis, at its "(": the body a station looks at (spec 0037 (8)) after a station, else the axes.
[[nodiscard]] inline std::expected< void, config::LineError > read_parenthesis(
    config::LineCursor& c, FunctionHead& out )
{
    c.take();
    const std::size_t name_at = c.offset();
    const std::string_view name = c.done() || c.peek() == ")" ? std::string_view{} : c.take().text;
    if ( out.station )
    {
        auto body = config::Scalar< config::Ref< UniverseBody > >::read( name );
        if ( !body )
        {
            return fail( name_at, "expected the body's name: " + body.error() );
        }
        out.body = std::move( *body );
        return c.expect( ")", "after the body" );
    }
    auto axes = config::Scalar< config::Ref< UniverseAxes > >::read( name );
    if ( !axes )
    {
        return fail( name_at, "expected the axes' name: " + axes.error() );
    }
    out.axes = std::move( *axes );
    return c.expect( ")", "after the axes" );
}

} // namespace detail::point_function_impl

[[nodiscard]] inline std::expected< FunctionHead, config::LineError > read_function_head( config::LineCursor& c )
{
    FunctionHead out{};
    if ( c.peek() == "mean" )
    {
        c.take();
        out.mean = true;
    }
    if ( c.done() || config::single_token( c.peek().front() ) || config::reserved_word( c.peek() ) )
    {
        return detail::point_function_impl::fail(
            c.offset(), std::format( "expected a function, [mean] [BODY.]FUNCTION[(AXES)], found {}", c.found() ) );
    }
    const config::LineToken t = c.take();
    std::string_view name = t.text;
    std::size_t at = t.offset;
    if ( const std::size_t dot = t.text.find( '.' ); dot != std::string_view::npos )
    {
        auto body = config::Scalar< config::Ref< UniverseBody > >::read( t.text.substr( 0, dot ) );
        if ( !body )
        {
            return detail::point_function_impl::fail( t.offset, "expected the body's name: " + body.error() );
        }
        out.body = std::move( *body );
        name = t.text.substr( dot + 1 );
        at = t.offset + dot + 1;
    }
    auto f = config::Scalar< PointFunction >::read( name );
    if ( !f )
    {
        return detail::point_function_impl::fail( at, f.error() );
    }
    out.function = *f;
    if ( traits( *f ).station )
    {
        // The prefix names a station for a station's look.
        if ( const std::optional< config::Ref< UniverseBody > > prefix = std::exchange( out.body, std::nullopt ) )
        {
            out.station = config::Ref< UniverseStation >{ prefix->name };
        }
    }
    if ( c.peek() == "(" )
    {
        if ( auto read = detail::point_function_impl::read_parenthesis( c, out ); !read )
        {
            return std::unexpected{ read.error() };
        }
    }
    return out;
}

[[nodiscard]] inline std::string function_head_text(
    PointFunction f, const std::optional< config::Ref< UniverseBody > >& body,
    const std::optional< config::Ref< UniverseStation > >& station,
    const std::optional< config::Ref< UniverseAxes > >& axes, bool mean )
{
    std::string out = mean ? "mean " : "";
    if ( station )
    {
        out += station->name + ".";
    }
    else if ( body )
    {
        out += body->name + ".";
    }
    out += config::Scalar< PointFunction >::write( f ).scalar;
    if ( axes )
    {
        out += std::format( "({})", axes->name );
    }
    else if ( station && body )
    {
        out += std::format( "({})", body->name );
    }
    return out;
}

// A point function's setup (spec 0032 sections 7.4, 9.2 to 9.4, 10.2 and 10.6): the function, its body's gm (which
// the elements need, section 10.4), its axes (none: ICRF's; a station's look its body's body-fixed ones), for the
// place the body's ellipsoid, for a station's look the station's place, horizontal axes and mask, and, about another
// body than the centre of the dynamics it is flown in, that body's chain about the centre (section 9.4). The
// problem's rows and the arcs' events (section 10.6) evaluate it.
// NOLINTBEGIN(readability-redundant-member-init)
struct FunctionSetup
{
    PointFunction function{ PointFunction::Mass };
    double gm{ 0.0 };
    double mu_secondary{ 0.0 }; // the Jacobi constant's second body's (section 11.4)
    OrbitAxesView axes{};
    Ellipsoid ellipsoid{};
    Vec3d site{ Vec3d::Zero() };
    time_frames::Topocentric< double > horizontal{};
    double mask{ 0.0 };
    std::vector< time_frames::HorizonPoint > horizon{};
    std::optional< BodyChain > about{};
    // Spec 0037: the body the function looks toward about the centre (none where it is the centre): the Sun of the
    // shadow's and the beta angle, the body of a station's look at it or past it (`of_body`); the Sun's radius and the
    // occulter's, or the radius of the body looked past.
    std::optional< BodyChain > toward{};
    bool of_body{ false };
    double sun_radius{ 0.0 };
    double occulter_radius{ 0.0 };
};
// NOLINTEND(readability-redundant-member-init)

// The function's data for its evaluation (`point_value`), its horizon a view of the setup's.
[[nodiscard]] inline PointData point_data( const FunctionSetup& s )
{
    return { .function = s.function,
             .gm = s.gm,
             .mu_secondary = s.mu_secondary,
             .ellipsoid = s.ellipsoid,
             .site = s.site,
             .horizontal = s.horizontal,
             .mask = s.mask,
             .horizon = s.horizon,
             .sun_radius = s.sun_radius,
             .occulter_radius = s.occulter_radius,
             .of_body = s.of_body };
}

// A function's axes: their rows in ICRF at t + dt and their rate, which a station's look, a velocity's components and
// the Jacobi constant need (an Earth station's spec 0011's Q R W and its rate, transposed; the rows ITRF's as
// `axes_rows` gives them; another body's station its body-fixed rows and their rate by a dual, spec 0034 section 2.4);
// for the Jacobi constant the axes' second body about the first (section 11.4), for the shadow's the Sun about the
// function's body (spec 0037 section 2).
template< class T >
struct PointAxes
{
    Mat3< T > rows;
    Mat3< T > rate;
    Vec6< T > pair{ Vec6< T >::Zero() };
};

namespace detail::point_function_impl
{

template< class T >
[[nodiscard]] Expected< PointAxes< T >, time_frames::TimeError > turned_axes(
    const FunctionSetup& s, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const T& dt )
{
    const bool station = traits( s.function ).station;
    if ( station && !s.axes.body() )
    {
        const auto turn = time_frames::itrf_to_icrf( s.axes.earth, t, dt );
        if ( !turn )
        {
            return Unexpected{ turn.error() };
        }
        return PointAxes< T >{ .rows = turn->r.transpose(), .rate = turn->r_dot.transpose() };
    }
    if ( relative_rate( s.function ) || station )
    {
        // Section 10.2: the rows and their rate by a dual offset nested on dt, so that in duals of the epoch the rate's
        // own derivative, the axes' second (section 10.1's Q̈), reaches the epoch's column; a station on another body
        // than the Earth turns with its body-fixed axes so (spec 0034 section 2.4).
        using R = math::Dual< T, math::Static< 1 > >;
        const auto turned = axes_rows( s.axes, t, R::variable( dt, 0 ) );
        if ( !turned )
        {
            return Unexpected{ turned.error() };
        }
        PointAxes< T > out{ .rows = Mat3< T >::Zero(), .rate = Mat3< T >::Zero() };
        for ( int i = 0; i < 3; ++i )
        {
            for ( int j = 0; j < 3; ++j )
            {
                out.rows( i, j ) = ( *turned )( i, j ).v;
                out.rate( i, j ) = ( *turned )( i, j ).d[0];
            }
        }
        if ( s.function == PointFunction::Jacobi )
        {
            const auto pair = rotating_state( s.axes, t, dt );
            if ( !pair )
            {
                return Unexpected{ pair.error() };
            }
            out.pair = *pair;
        }
        return out;
    }
    const auto rows = axes_rows( s.axes, t, dt );
    if ( !rows )
    {
        return Unexpected{ rows.error() };
    }
    return PointAxes< T >{ .rows = *rows, .rate = Mat3< T >::Zero() };
}

} // namespace detail::point_function_impl

template< class T >
[[nodiscard]] Expected< PointAxes< T >, time_frames::TimeError > point_axes(
    const FunctionSetup& s, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const T& dt )
{
    auto out = detail::point_function_impl::turned_axes( s, t, dt );
    if ( !out || !( needs_sun( s.function ) || s.of_body ) )
    {
        return out;
    }
    // Spec 0037: the Sun about the function's body, or the body a station looks at about the station's body: the two
    // bodies' states about the centre.
    if ( s.toward )
    {
        const auto toward = s.toward->state_at( t, dt );
        if ( !toward )
        {
            return Unexpected{ toward.error() };
        }
        out->pair = *toward;
    }
    if ( s.about )
    {
        const auto body = s.about->state_at( t, dt );
        if ( !body )
        {
            return Unexpected{ body.error() };
        }
        out->pair -= *body;
    }
    return out;
}

// Section 9.4: a state x about the centre of the dynamics at t + dt taken about the function's body, where that is
// another (its chain's state at the epoch, a dual offset carrying the body's motion).
template< class T >
[[nodiscard]] std::expected< void, std::string > about_body(
    const FunctionSetup& s, const time_frames::Epoch< time_frames::TimeScale::TDB >& t, const T& dt, Vec6< T >& x )
{
    if ( !s.about )
    {
        return {};
    }
    const auto b = s.about->state( t, dt );
    if ( !b )
    {
        return std::unexpected{ b.error() };
    }
    x -= *b;
    return {};
}

// A body's gm, which a resolved universe holds where it is given or a kernel has it (a barycentre's too, section 10.4).
[[nodiscard]] inline std::expected< double, Error > gm_of(
    const UniverseDescription& universe, std::string_view body, const std::string& path )
{
    const auto b = std::ranges::find( universe.bodies, body, &UniverseBody::name );
    if ( b == universe.bodies.end() )
    {
        return std::unexpected{ Error{ .component = "dynamics.function",
                                       .message = std::format( "{}'s gm: the universe resolved gives it", body ),
                                       .path = path } };
    }
    if ( !b->gm )
    {
        return std::unexpected{ Error{
            .component = "dynamics.function",
            .message = std::format( "{}'s gm: {}", body, detail::universe_impl::remedy( *b, "gm", "GM" ) ),
            .path = path } };
    }
    return *b->gm;
}

} // namespace lunorbit::dynamics
