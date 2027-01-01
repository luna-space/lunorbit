// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Models and states for the orbit-determination tests (spec 0015): LEO at 400 km with J2, drag (Cd) and empirical
// accelerations (aR, aT, aN), the IERS 2010 Earth orientation over January 2026; the richer truth of test 6.
#include <cmath>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/estimation/host/fixes.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"

namespace lunorbit::estimation::test
{

namespace dyn = lunorbit::dynamics;
namespace tf = lunorbit::time_frames;

inline constexpr double mu = 398600.4415;
inline constexpr double earth_radius = 6378.137;

inline Tdb tdb( std::string_view text )
{
    return tf::parse_epoch< tf::TimeScale::TDB >( text ).value();
}

inline Gps gps( std::string_view text )
{
    return tf::parse_epoch< tf::TimeScale::GPS >( text ).value();
}

inline dyn::EarthOrientationDescription orientation()
{
    const std::string tables = LUNORBIT_IERS_TABLES_DIR;
    return dyn::EarthOrientationDescription{ .precession_nutation = { tables + "/tab5.2a.txt", tables + "/tab5.2b.txt",
                                                                      tables + "/tab5.2d.txt" },
                                             .eop = LUNORBIT_EOP_2026_PATH };
}

inline dyn::BodyDescription earth()
{
    return { .name = "Earth",
             .naif_id = 399,
             .gm = mu,
             .radius = 6378.1363,
             .j2 = 1.0826359e-3,
             .shape = dyn::ShapeDescription{ .equatorial_radius = earth_radius, .flattening = 1.0 / 298.257223563 } };
}

inline dyn::SpanDescription week()
{
    return { .start = tdb( "2026-01-01T00:00:00 TDB" ), .end = tdb( "2026-01-08T00:00:00 TDB" ) };
}

inline dyn::Drag drag( double reference_density = 3.725e-3, double scale_height = 58.515 )
{
    return dyn::Drag{ .body = "Earth",
                      .scale = "Cd",
                      .area = 1e-6,
                      .mass = 100.0,
                      .cd = 1.0,
                      .atmosphere = dyn::ExponentialAtmosphere{ .reference_height = 400.0,
                                                                .reference_density = reference_density,
                                                                .scale_height = scale_height } };
}

// J2, drag with Cd and the empirical components aR, aT, aN (parameters aN, Cd, aR, aT: not in the components' order).
// The spacecraft's mass [kg]; `scaled` false: the drag without its scale parameter; `mass_parameter` (spec 0026): a
// parameter "mass" of that value named by the drag term as the spacecraft's mass.
inline dyn::Model leo_model( double mass = 100.0, bool scaled = true, std::optional< double > mass_parameter = {} )
{
    dyn::ModelDescription d;
    d.bodies = { earth() };
    d.parameters = { { .name = "aN", .value = 0.0 },
                     { .name = "Cd", .value = 2.2 },
                     { .name = "aR", .value = 0.0 },
                     { .name = "aT", .value = 0.0 } };
    d.earth_orientation = orientation();
    d.dynamics = { .name = "LEO",
                   .center = "Earth",
                   .span = week(),
                   .forces = {
                       dyn::PointMass{ .body = "Earth" }, dyn::ZonalJ2{ .body = "Earth" }, drag(),
                       dyn::Empirical{ .body = "Earth", .radial = "aR", .along_track = "aT", .cross_track = "aN" } } };
    auto& term = std::get< dyn::Drag >( d.dynamics.forces[2] );
    term.mass = mass;
    if ( !scaled )
    {
        term.scale.clear();
    }
    if ( mass_parameter )
    {
        d.parameters.push_back( { .name = "mass", .value = *mass_parameter } );
        term.mass_parameter = "mass";
    }
    return dyn::build( std::move( d ) ).value();
}

// Circular at 400 km, inclination 51.6 deg, at the ascending node.
inline Vec6d leo400()
{
    const double r = earth_radius + 400.0;
    const double v = std::sqrt( mu / r );
    const double inc = 51.6 * std::numbers::pi / 180.0;
    Vec6d x;
    x << r, 0.0, 0.0, 0.0, v * std::cos( inc ), v * std::sin( inc );
    return x;
}

// GPS epochs every `step` from the GPS epoch of t0 (included) to t1 (included when on the grid).
inline std::vector< Gps > fix_epochs( const Tdb& t0, const Tdb& t1, tf::Duration step )
{
    // The first GPS epoch whose TDB epoch is not before t0: TDB - GPS is 51.184 s plus milliseconds.
    Gps t = gps( "2026-01-01T00:00:00 GPS" );
    while ( tdb_of( t ) < t0 )
    {
        t = t + step;
    }
    std::vector< Gps > out;
    for ( ; !( t1 < tdb_of( t ) ); t = t + step )
    {
        out.push_back( t );
    }
    return out;
}

} // namespace lunorbit::estimation::test
