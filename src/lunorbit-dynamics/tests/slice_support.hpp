// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Test support for the prototype slice (specs 0001, 0005): the reference data (SciPy's DOP853 on the spec's
// equations with CSPICE's ephemerides, oracle/independent/gen_slice_reference.py), DE432 (de432s.bsp) and the
// slice dynamics built from the data file's constants, so that lunorbit and the oracle use bit-identical values
// (spec 0001, "Constants for the prototype").
#include <cstddef>
#include <stdexcept>
#include <string>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/time_frames/calendar.hpp"
#include "lunorbit/time_frames/duration.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"

#include "json_reader.hpp"

namespace lunorbit::dynamics::test
{

using Tdb = time_frames::Epoch< time_frames::TimeScale::TDB >;

struct SliceData
{
    Json reference; // oracle/independent/data/propagation_slice.json
    time_frames::SpkKernels kernels;
    EarthField earth{};
    double mu_moon{ 0.0 };
    double mu_sun{ 0.0 };
    Tdb t0; // 2026-01-01T00:00:00 TDB, the reference epoch of all scenarios

    // "TwoBodyJ2" (no third bodies) or "J2ThirdBody" (Moon and Sun), as in the reference data.
    [[nodiscard]] SliceDynamics dynamics( const std::string& name ) const
    {
        SliceDynamics d{};
        d.earth = earth;
        if ( name == "J2ThirdBody" )
        {
            d.bodies[0] = SliceBody{ .naif_id = 301, .mu = mu_moon };
            d.bodies[1] = SliceBody{ .naif_id = 10, .mu = mu_sun };
            d.body_count = 2;
        }
        else if ( name != "TwoBodyJ2" )
        {
            throw std::invalid_argument{ "unknown dynamics " + name };
        }
        d.images = kernels.images();
        d.segments = kernels.segments();
        return d;
    }
};

inline const SliceData& slice_data()
{
    static const SliceData data = []
    {
        SliceData d{};
        d.reference = load_json( LUNORBIT_SLICE_REFERENCE_PATH );
        if ( !d.kernels.load_file( LUNORBIT_DE432S_PATH ) )
        {
            throw std::runtime_error{ "cannot load de432s.bsp" };
        }
        const Json& c = d.reference["meta"]["constants"];
        const Json& field = c["earth_gravity_field"];
        d.earth = EarthField{ .mu = field["gm_km3_s2"].num(),
                              .radius = field["reference_radius_km"].num(),
                              .j2 = field["j2"].num() };
        d.mu_moon = c["gm_km3_s2"]["Moon"].num();
        d.mu_sun = c["gm_km3_s2"]["Sun"].num();
        d.t0 = time_frames::epoch_from_calendar< time_frames::TimeScale::TDB >(
                   time_frames::DateTime{ .date = { .year = 2026, .month = 1, .day = 1 }, .time = {} } )
                   .value();
        return d;
    }();
    return data;
}

// The slice model as a description (spec 0007): "TwoBodyJ2" or "J2ThirdBody", over the scenarios' 10 days plus
// one, with the same constants as slice_data().dynamics( name ).
inline ModelDescription slice_description( const std::string& name )
{
    const SliceData& data = slice_data();
    ModelDescription d;
    d.ephemerides = { LUNORBIT_DE432S_PATH };
    d.bodies = {
        BodyDescription{
            .name = "Earth", .naif_id = 399, .gm = data.earth.mu, .radius = data.earth.radius, .j2 = data.earth.j2 },
        BodyDescription{ .name = "Moon", .naif_id = 301, .gm = data.mu_moon },
        BodyDescription{ .name = "Sun", .naif_id = 10, .gm = data.mu_sun }
    };
    d.dynamics.name = name;
    d.dynamics.center = "Earth";
    d.dynamics.span = SpanDescription{ .start = data.t0, .end = data.t0 + time_frames::Duration::from_days( 11 ) };
    d.dynamics.forces = { PointMass{ .body = "Earth" }, ZonalJ2{ .body = "Earth" } };
    if ( name == "J2ThirdBody" )
    {
        d.dynamics.forces.emplace_back( ThirdBody{ .body = "Moon", .indirect_oblateness = true } );
        d.dynamics.forces.emplace_back( ThirdBody{ .body = "Sun", .indirect_oblateness = true } );
    }
    else if ( name != "TwoBodyJ2" )
    {
        throw std::invalid_argument{ "unknown dynamics " + name };
    }
    return d;
}

inline Vec6d vec6( const Json& a )
{
    Vec6d v;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        v[i] = a[static_cast< std::size_t >( i )].num();
    }
    return v;
}

inline Mat6d mat6( const Json& a )
{
    Mat6d m;
    for ( Eigen::Index i = 0; i < 6; ++i )
    {
        for ( Eigen::Index j = 0; j < 6; ++j )
        {
            m( i, j ) = a[static_cast< std::size_t >( i )][static_cast< std::size_t >( j )].num();
        }
    }
    return m;
}

// The slice's runs against a file of the reference data's form, checked inside the calling test case: the states,
// the transition matrices and the conservation laws within spec 0005's thresholds (test_slice_propagation.cpp),
// and the initial epoch's partials (spec 0004 test 12; test_event_partials.cpp). The file's scenarios are the
// reference data's own (the same start states and constants).
void check_slice_propagation( const Json& reference );
void check_epoch_partials( const Json& reference );

} // namespace lunorbit::dynamics::test
