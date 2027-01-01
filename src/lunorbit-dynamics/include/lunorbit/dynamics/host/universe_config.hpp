// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Universe documents (`kind: universe`; ADR-0032; spec 0032 section 5.3), tier H: the field tables of the universe's
// types, from which its reader, writer and JSON Schema come. The forces, the span, the parameters and the Earth's
// orientation are the model file's (`model_config.hpp`).
#include <array>
#include <expected>
#include <filesystem>
#include <numbers>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "lunorbit/dynamics/host/model_config.hpp"
#include "lunorbit/dynamics/host/universe.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ConstantSources >
{
    using T = lunorbit::dynamics::ConstantSources;
    static constexpr std::string_view name = "ConstantSources";
    static constexpr std::string_view doc = "The kernels that gave a body's constants, as resolution writes them.";
    static constexpr auto fields = std::tuple{
        field( "gm", &T::gm, "The kernel of its gm." ),
        field( "radius", &T::radius, "The kernel of its radius." ),
        field( "shape", &T::shape, "The kernel of its shape." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::UniverseBody >
{
    using T = lunorbit::dynamics::UniverseBody;
    static constexpr std::string_view name = "Body";
    static constexpr std::string_view key = "name";
    static constexpr std::string_view doc =
        "A body, by its name alone or with the constants that replace the kernels': its NAIF ID, gravitational "
        "parameter, gravity field and shape.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, unique among the bodies; forces and centres refer to the body by it." ),
        field( "naif_id", &T::naif_id, "NAIF ID in the ephemerides and the kernels; none: NAIF's id of the name." ),
        field(
            "gm", &T::gm, "Gravitational parameter; none: BODYnnn_GM of the kernels.", units::gravitational_parameter )
            .positive(),
        field(
            "radius", &T::radius,
            "Reference radius of the gravity field; none: the first of BODYnnn_RADII of the kernels.", units::length )
            .positive(),
        field( "j2", &T::j2, "Unnormalised J2 of the gravity field." ),
        field(
            "shape", &T::shape,
            "Shape, for heights, stations, drag and shadows; none: the spheroid of BODYnnn_RADII of the kernels, where "
            "its first two radii are equal." ),
        field(
            "sources", &T::sources,
            "The kernels that gave its constants: written by resolution, read and ignored (resolution writes them "
            "anew)." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::UniverseThruster >
{
    using T = lunorbit::dynamics::UniverseThruster;
    static constexpr std::string_view name = "Thruster";
    static constexpr std::string_view key = "name";
    static constexpr std::string_view doc = "A thruster: its thrust at the full setting and its specific impulse.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, unique among the spacecraft's thrusters; a thrust term names it." ),
        field( "thrust", &T::thrust, "Thrust at the full setting.", units::force ).positive(),
        field( "specific_impulse", &T::specific_impulse, "Specific impulse.", units::time ).positive(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::UniverseSpacecraft >
{
    using T = lunorbit::dynamics::UniverseSpacecraft;
    static constexpr std::string_view name = "Spacecraft";
    static constexpr std::string_view key = "name";
    static constexpr std::string_view doc =
        "A spacecraft: what does not change along a trajectory. Its mass is a state's (ADR-0032 decision 5).";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, unique among the spacecraft; a trajectory names it." ),
        field( "thrusters", &T::thrusters, "Its thrusters." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::UniverseDynamics >
{
    using T = lunorbit::dynamics::UniverseDynamics;
    static constexpr std::string_view name = "UniverseDynamics";
    static constexpr std::string_view key = "name";
    static constexpr std::string_view doc =
        "A dynamics: force terms about a central body, with the parameters they name; an arc names it.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, unique among the dynamics; an arc names it." ),
        field( "center", &T::center, "The central body, one of the bodies." ),
        field(
            "span", &T::span,
            "Time interval the dynamics covers. Without it, the common coverage of the ephemerides for the third "
            "bodies." ),
        field( "parameters", &T::parameters, "Parameters, by unique name, that the forces name." ).optional(),
        field( "forces", &T::forces, "Force terms, summed in this order." ),
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::AxesType >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::AxesType >{
            .value = lunorbit::dynamics::AxesType::Equator,
            .name = "equator",
            .doc = "A body's equator: z its pole (the Earth's: the CIP), x ICRF's x projected onto it." },
        Choice< lunorbit::dynamics::AxesType >{
            .value = lunorbit::dynamics::AxesType::BodyFixed,
            .name = "body_fixed",
            .doc = "A body's rotating axes (the Earth's: ITRF), its elements those of the inertial state in them." },
        Choice< lunorbit::dynamics::AxesType >{
            .value = lunorbit::dynamics::AxesType::Rotating,
            .name = "rotating",
            .doc = "Axes that turn with two bodies: x from `body` towards `secondary`, z along the second's orbital "
                   "angular momentum about the first (the Earth and the Moon's: the CR3BP's rotating frame)." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::UniverseAxes >
{
    using T = lunorbit::dynamics::UniverseAxes;
    static constexpr std::string_view name = "Axes";
    static constexpr std::string_view key = "name";
    static constexpr std::string_view doc = "Named axes of orbital elements, Cartesian states, a fraction's arcs and "
                                            "node events (spec 0032 sections 7.1, 9.1 "
                                            "and 10.3); 'icrf' needs no entry.";
    static constexpr auto fields = std::tuple{
        field(
            "name", &T::name, "Its name, unique among the axes, not 'icrf'; elements, fractions and events name it." ),
        field( "type", &T::type, "The axes' type." ),
        field( "body", &T::body, "The body whose equator or rotating axes they are, or the first of two bodies'." ),
        field(
            "model", &T::model,
            "Where a body's equator or body-fixed axes come from; required but for the Earth's (ITRF, its equator the "
            "CIP's); none for two bodies' axes." ),
        field( "secondary", &T::secondary, "The second of two bodies' axes (type rotating); none for the others." ),
        field( "epoch", &T::epoch, "The axes fixed at this epoch; none: at the epoch of each use (of date)." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::HorizonPointDescription >
{
    using T = lunorbit::dynamics::HorizonPointDescription;
    static constexpr std::string_view name = "HorizonPoint";
    static constexpr std::string_view doc =
        "A point of a station's horizon (spec 0022 (6)): the lowest elevation it tracks at towards an azimuth.";
    static constexpr auto fields = std::tuple{
        field( "azimuth", &T::azimuth, "From north towards east, 0 to 360 deg.", units::angle )
            .at_least( 0.0 )
            .below( 2.0 * std::numbers::pi ),
        field( "elevation", &T::elevation, "The lowest elevation tracked there.", units::angle )
            .between( -0.5 * std::numbers::pi, 0.5 * std::numbers::pi ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::UniverseStation >
{
    using T = lunorbit::dynamics::UniverseStation;
    static constexpr std::string_view name = "Station";
    static constexpr std::string_view key = "name";
    static constexpr std::string_view doc =
        "A ground station (spec 0032 section 9.3, spec 0022): geodetic on its body's ellipsoid, turning with the "
        "body's body-fixed axes.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, unique among the stations; its functions name it, as STATION.FUNCTION." ),
        field( "body", &T::body, "The body it stands on, one of the universe's; the body's shape is its ellipsoid." ),
        field( "axes", &T::axes, "The body's body-fixed axes it turns with: the universe's, of type body_fixed." ),
        field( "latitude", &T::latitude, "Geodetic latitude.", units::angle )
            .between( -0.5 * std::numbers::pi, 0.5 * std::numbers::pi ),
        field( "longitude", &T::longitude, "Longitude, east.", units::angle ),
        field( "height", &T::height, "Above the body's ellipsoid.", units::length ),
        field( "mask", &T::mask, "The lowest elevation it tracks at; none: 0 deg.", units::angle )
            .optional()
            .between( -0.5 * std::numbers::pi, 0.5 * std::numbers::pi ),
        field(
            "horizon", &T::horizon,
            "The mask by azimuth: points sorted by azimuth, joined by straight lines round through north (spec 0022 "
            "(6)); none: the constant mask." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::UniverseDescription >
{
    using T = lunorbit::dynamics::UniverseDescription;
    static constexpr std::string_view name = "Universe";
    static constexpr std::string_view kind = "universe";
    static constexpr bool kind_required = true;
    static constexpr std::string_view doc =
        "A lunorbit universe: the bodies, the spacecraft and the dynamics a scenario's trajectories fly in.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, for messages and results." ),
        field(
            "constants", &T::constants,
            "NAIF text kernels of the bodies' constants (BODYnnn_GM, BODYnnn_RADII); relative paths resolve against "
            "the directory of this file." )
            .optional(),
        field(
            "ephemerides", &T::ephemerides,
            "SPK files; relative paths resolve against the directory of this file. Later files take precedence." )
            .optional(),
        field(
            "orientations", &T::orientations,
            "Binary PCK files of bodies' orientation (spec 0034: the Moon's principal axes, moon_pa_de440_200625.bpc); "
            "relative paths as for the ephemerides. Later files take precedence." )
            .optional(),
        field(
            "earth_orientation", &T::earth_orientation,
            "The Earth's orientation, needed by spherical_harmonics and drag; relative paths as for the ephemerides." ),
        field( "bodies", &T::bodies, "The bodies." ),
        field( "spacecraft", &T::spacecraft, "The spacecraft." ).optional(),
        field( "dynamics", &T::dynamics, "The dynamics." ),
        field( "axes", &T::axes, "Named axes (a body's equator or its rotating axes), beside 'icrf'." ).optional(),
        field( "stations", &T::stations, "Ground stations, whose look the problem's functions take." ).optional(),
    };
};

namespace lunorbit::dynamics
{

inline constexpr int universe_schema_version = 1;

// A universe from YAML text, every error collected (spec 0032 section 1.5); `file` names it in errors.
[[nodiscard]] std::expected< UniverseDescription, std::vector< Error > > read_universe(
    std::string_view yaml, std::string_view file = {} );

// A universe file read and resolved (`resolve_universe`), relative paths against the file's directory and made absolute
// there (`absolute_paths`), so that its flights build wherever they run; every error collected and located in the
// file.
[[nodiscard]] std::expected< UniverseDescription, std::vector< Error > > load_universe(
    const std::filesystem::path& file );

// The universe's data files' relative paths (kernels, ephemerides, orientations, the Earth's orientation, gravity
// fields, space weather) made absolute against `directory`, itself made absolute against the working directory (none:
// the working directory). A body's `sources` stay as written.
void absolute_paths( UniverseDescription& universe, const std::filesystem::path& directory );

// Block-style YAML that read_universe reads back to the same description, bit for bit.
[[nodiscard]] std::string write_universe( const UniverseDescription& universe );

// The JSON Schema of universe documents (draft 2020-12), generated from the field tables.
[[nodiscard]] std::string universe_schema();

} // namespace lunorbit::dynamics
