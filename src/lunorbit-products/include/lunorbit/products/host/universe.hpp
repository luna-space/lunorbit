// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The products of an orbit in a universe (spec 0042 section 4.5, part 4), tier H: what the passes, the pointing and a
// TLE's fit take from a universe document in a model file's place: one of its stations as the passes' station, and an
// orbit ephemeris message's orbit with the Earth orientation of the universe's model (dynamics::axes_model).
//
//   const auto model = dynamics::axes_model( universe, "leo" ).value();
//   const auto orbit = products::universe_orbit( oem, *model ).value();       // the OEM and the model outlive it
//   const auto station = products::universe_station( universe, "kiruna" ).value();
//   const auto passes = products::find_passes( orbit, station ).value();
#include <cstdint>
#include <expected>
#include <span>
#include <string_view>
#include <vector>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/products/host/orbit.hpp"
#include "lunorbit/products/host/passes.hpp"
#include "lunorbit/products/host/tle.hpp"
#include "lunorbit/products/host/tle_fit.hpp"
#include "lunorbit/time_frames/host/oem.hpp"

namespace lunorbit::products
{

// A universe's station by its name as the passes' station: its geodetic place on its body's ellipsoid (the body's
// shape), its mask constant or by azimuth. Its body is the Earth (NAIF id 399): the orbit's frames are the Earth's.
// The errors at `stations`.
[[nodiscard]] std::expected< Station, Error > universe_station(
    const dynamics::UniverseDescription& universe, std::string_view name );

// An OEM's orbit with the Earth orientation of a universe's model (none in a model without one: then segments in
// ITRF alone, and geometric sights). Every segment is about the Earth. The OEM and the model must outlive the orbit.
[[nodiscard]] std::expected< Orbit, Error > universe_orbit( const time_frames::Oem& oem, const dynamics::Model& model );
std::expected< Orbit, Error > universe_orbit( const time_frames::Oem&& oem, const dynamics::Model& model ) = delete;

// The same of an orbit's own states about the Earth in ICRF; the model has the Earth orientation and outlives it.
[[nodiscard]] std::expected< Orbit, Error > universe_orbit(
    OrbitStateAt state, const std::vector< OrbitStretch >& stretches, const dynamics::Model& model );

// Spec 0023 (3) in a universe: SGP4's elements fitted to the orbit with the model's Earth orientation, which the fit
// needs (TEME is the Earth's).
[[nodiscard]] std::expected< TleFit, Error > universe_tle_fit(
    const Orbit& orbit, const dynamics::Model& model, const TleFitSettings& settings );

// A fit's elements as a TLE at the fit's own epoch (its year and its day to the 1e-8 the format writes), the
// identifiers from `base` (its name, catalogue number, classification, designator, element set and revolution).
[[nodiscard]] std::expected< Tle, Error > fitted_tle( const TleFit& fit, Tle base );

// The axes a TLE's states are given along.
enum class TleFrame : std::uint8_t
{
    Teme, // SGP4's own: the true equator and the mean equinox of date
    Itrf, // spec 0023 (1), (2), the velocity relative to it
    Gcrf, // from ITRF by spec 0011
};

// SGP4's states of a TLE at epochs [km, km/s] (spec 0023): along TEME as SGP4 gives them, or through the model's Earth
// orientation in ITRF or GCRF (`model` may be null for TEME). The errors: SGP4's own (deep space, a decayed orbit) at
// `epochs[k]`, a frame without the Earth orientation.
[[nodiscard]] std::expected< std::vector< Vec6d >, Error > tle_states(
    const Tle& tle, std::span< const Tdb > epochs, TleFrame frame = TleFrame::Teme,
    const dynamics::Model* model = nullptr );

} // namespace lunorbit::products
