// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Model files (spec 0007, "Files and API parity"), tier H: the field tables of the description types, from which
// the YAML reader and writer and the JSON Schema are generated. A file is a serialisation of ModelDescription,
// nothing more: everything in a file is a description field, and every field can be written in a file.
#include <expected>
#include <filesystem>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/host/config/codec.hpp"
#include "lunorbit/host/config/describe.hpp"
#include "lunorbit/host/config/emit.hpp"
#include "lunorbit/host/config/schema.hpp"
#include "lunorbit/host/config/units.hpp"
#include "lunorbit/host/config/yaml.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/host/config.hpp"

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ShapeDescription >
{
    using T = lunorbit::dynamics::ShapeDescription;
    static constexpr std::string_view name = "Shape";
    static constexpr std::string_view doc = "A body's shape: an oblate spheroid about the z-axis of its axes.";
    static constexpr auto fields = std::tuple{
        field( "equatorial_radius", &T::equatorial_radius, "Equatorial radius.", units::length ),
        field( "flattening", &T::flattening, "Flattening (a - b) / a (default 0: a sphere)." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::BodyDescription >
{
    using T = lunorbit::dynamics::BodyDescription;
    static constexpr std::string_view name = "Body";
    static constexpr std::string_view doc = "A body: its NAIF ID, gravitational parameter, gravity field and shape.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Unique name; forces and the centre refer to the body by it." ),
        field( "naif_id", &T::naif_id, "NAIF ID of the body in the ephemeris files." ),
        field( "gm", &T::gm, "Gravitational parameter.", units::gravitational_parameter ),
        field(
            "radius", &T::radius, "Reference radius of the gravity field (zonal_j2, indirect_oblateness).",
            units::length )
            .optional(),
        field( "j2", &T::j2, "Unnormalised J2 of the gravity field." ).optional(),
        field( "shape", &T::shape, "Shape, for altitudes (drag) and shadows." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ParameterDescription >
{
    using T = lunorbit::dynamics::ParameterDescription;
    static constexpr std::string_view name = "Parameter";
    static constexpr std::string_view doc =
        "A model parameter: forces refer to it by name; its value can be changed, or differentiated, per run.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Unique name." ),
        field( "value", &T::value, "Nominal value (default 1)." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::PointMass >
{
    using T = lunorbit::dynamics::PointMass;
    static constexpr std::string_view name = "PointMass";
    static constexpr std::string_view doc = "Point-mass gravity of the centre.";
    static constexpr std::string_view tag = "point_mass";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The centre." ),
        field( "scale", &T::scale, "Parameter that multiplies the acceleration." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ZonalJ2 >
{
    using T = lunorbit::dynamics::ZonalJ2;
    static constexpr std::string_view name = "ZonalJ2";
    static constexpr std::string_view doc = "J2 gravity of the centre; the centre needs a radius.";
    static constexpr std::string_view tag = "zonal_j2";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The centre." ),
        field( "scale", &T::scale, "Parameter that multiplies the acceleration." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ThirdBody >
{
    using T = lunorbit::dynamics::ThirdBody;
    static constexpr std::string_view name = "ThirdBody";
    static constexpr std::string_view doc = "Point-mass perturbation of a third body, from the ephemerides.";
    static constexpr std::string_view tag = "third_body";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The third body; not the centre." ),
        field( "scale", &T::scale, "Parameter that multiplies the acceleration." ).optional(),
        field(
            "indirect_oblateness", &T::indirect_oblateness,
            "Add the acceleration of the centre by the body through the centre's J2." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Choices< lunorbit::dynamics::AxesModel >
{
    static constexpr std::array names{
        Choice< lunorbit::dynamics::AxesModel >{
            .value = lunorbit::dynamics::AxesModel::Itrf,
            .name = "itrf",
            .doc = "The Earth's ITRF (spec 0011), its body-fixed axes' model (the default there)." },
        Choice< lunorbit::dynamics::AxesModel >{
            .value = lunorbit::dynamics::AxesModel::Pa,
            .name = "pa",
            .doc = "The Moon's principal axes (spec 0034): the frame kernel's MOON_PA, a binary PCK's frame among the "
                   "orientations (DE440's with NAIF's moon_de440 kernels); a lunar gravity field's axes." },
        Choice< lunorbit::dynamics::AxesModel >{
            .value = lunorbit::dynamics::AxesModel::Me,
            .name = "me",
            .doc = "The Moon's mean Earth / polar axis frame (spec 0034): the frame kernel's MOON_ME, a fixed "
                   "rotation from the principal axes (875 m on the surface); sites', stations' and maps' axes." },
        Choice< lunorbit::dynamics::AxesModel >{
            .value = lunorbit::dynamics::AxesModel::Iau,
            .name = "iau",
            .doc = "The IAU model of the constants' BODYnnn_POLE_RA, _POLE_DEC and _PM (spec 0008), any body's; the "
                   "Moon's is about 100 m from me, the Earth's 5 arcminutes (20 s of its turn) from ITRF in 2026, for "
                   "epochs "
                   "that no file of Earth orientation reaches." },
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::SphericalHarmonics >
{
    using T = lunorbit::dynamics::SphericalHarmonics;
    static constexpr std::string_view name = "SphericalHarmonics";
    static constexpr std::string_view doc =
        "Spherical-harmonic gravity of the centre in its body-fixed axes, degrees 2 to `degree` (spec 0012): the "
        "Earth's in ITRF, another body's in the axes of its `model` (spec 0035).";
    static constexpr std::string_view tag = "spherical_harmonics";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The centre." ),
        field( "scale", &T::scale, "Parameter that multiplies the acceleration." ).optional(),
        field(
            "field", &T::field,
            "ICGEM .gfc file or PDS SHADR table, fully normalised; relative paths resolve against the directory of "
            "this file." ),
        field( "degree", &T::degree, "Highest degree (2 to 200)." ),
        field( "order", &T::order, "Highest order (at most the degree)." ),
        field(
            "epoch", &T::epoch,
            "Epoch of the time-variable coefficients (gfct with drifts). Without it, the start of the span." ),
        field(
            "model", &T::model,
            "The field's axes: the Earth's ITRF without it (from earth_orientation); another body's pa, me or iau, "
            "from the orientations and constants (the field's file states its frame: GL1800F's is pa)." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ExponentialAtmosphere >
{
    using T = lunorbit::dynamics::ExponentialAtmosphere;
    static constexpr std::string_view name = "ExponentialAtmosphere";
    static constexpr std::string_view doc =
        "Density reference_density exp( -( h - reference_height ) / scale_height ) on the geodetic height h.";
    static constexpr std::string_view tag = "exponential";
    static constexpr auto fields = std::tuple{
        field( "reference_height", &T::reference_height, "Height of the reference density.", units::length ),
        field( "reference_density", &T::reference_density, "Density at the reference height.", units::density ),
        field( "scale_height", &T::scale_height, "Scale height.", units::length ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::Nrlmsise00Atmosphere >
{
    using T = lunorbit::dynamics::Nrlmsise00Atmosphere;
    static constexpr std::string_view name = "Nrlmsise00Atmosphere";
    static constexpr std::string_view doc =
        "NRLMSISE-00's effective mass density for drag (spec 0016), with every switch on and the Ap array (or the "
        "daily Ap).";
    static constexpr std::string_view tag = "nrlmsise00";
    static constexpr auto fields = std::tuple{
        field(
            "space_weather", &T::space_weather,
            "CelesTrak's SW-All.csv; its daily rows must cover the span from four days before its start to a day "
            "after its end. Relative paths resolve against the directory of this file." ),
        field(
            "daily_ap", &T::daily_ap,
            "The magnetic activity from the day's Ap alone (NRL's SW(9) = 1) in place of the 3-hour Ap array (the "
            "default, false)." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::Drag >
{
    using T = lunorbit::dynamics::Drag;
    static constexpr std::string_view name = "Drag";
    static constexpr std::string_view doc =
        "Cannonball drag in the centre's atmosphere, co-rotating with ITRF (spec 0014); the centre (the Earth) "
        "needs a shape, and the model earth_orientation.";
    static constexpr std::string_view tag = "drag";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The centre; the Earth." ),
        field( "scale", &T::scale, "Parameter that multiplies the acceleration (cd: 1 and scale: Cd estimate cd)." )
            .optional(),
        field( "area", &T::area, "Cross-section area.", units::area ),
        field( "mass", &T::mass, "Mass; none where the model has a spacecraft (spec 0027).", units::mass ).optional(),
        field( "cd", &T::cd, "Drag coefficient." ),
        field( "atmosphere", &T::atmosphere, "Density model." ),
        field(
            "mass_parameter", &T::mass_parameter,
            "Parameter that is the spacecraft's mass [kg] (spec 0026): the term acts on mass / its value; on every "
            "drag and radiation pressure term or on none." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::SolarRadiationPressure >
{
    using T = lunorbit::dynamics::SolarRadiationPressure;
    static constexpr std::string_view name = "SolarRadiationPressure";
    static constexpr std::string_view doc =
        "Cannonball solar radiation pressure with a conical shadow (spec 0014); occulters and the Sun need a shape "
        "(their radii).";
    static constexpr std::string_view tag = "solar_radiation_pressure";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The source; the Sun." ),
        field( "scale", &T::scale, "Parameter that multiplies the acceleration (cr: 1 and scale: Cr estimate cr)." )
            .optional(),
        field( "area", &T::area, "Cross-section area.", units::area ),
        field( "mass", &T::mass, "Mass; none where the model has a spacecraft (spec 0027).", units::mass ).optional(),
        field( "cr", &T::cr, "Reflectivity coefficient." ),
        field( "occulters", &T::occulters, "Bodies that cast shadows (at most four); the centre may be one." )
            .optional(),
        field(
            "mass_parameter", &T::mass_parameter,
            "Parameter that is the spacecraft's mass [kg] (spec 0026): the term acts on mass / its value; on every "
            "drag and radiation pressure term or on none." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::Empirical >
{
    using T = lunorbit::dynamics::Empirical;
    static constexpr std::string_view name = "Empirical";
    static constexpr std::string_view doc =
        "Accelerations in the radial, along-track and cross-track directions about the centre (spec 0014): constant, "
        "and once per revolution (a cosine and a sine of the argument of latitude from the ascending node on ICRF's "
        "equator); each component is a parameter whose value is the acceleration in km/s^2.";
    static constexpr std::string_view tag = "empirical";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The centre." ),
        field( "radial", &T::radial, "Parameter of the radial component (km/s^2)." ).optional(),
        field( "along_track", &T::along_track, "Parameter of the along-track component (km/s^2)." ).optional(),
        field( "cross_track", &T::cross_track, "Parameter of the cross-track component (km/s^2)." ).optional(),
        field( "radial_cos", &T::radial_cos, "Parameter of the radial component's cosine amplitude (km/s^2)." )
            .optional(),
        field( "radial_sin", &T::radial_sin, "Parameter of the radial component's sine amplitude (km/s^2)." )
            .optional(),
        field(
            "along_track_cos", &T::along_track_cos,
            "Parameter of the along-track component's cosine amplitude (km/s^2)." )
            .optional(),
        field(
            "along_track_sin", &T::along_track_sin,
            "Parameter of the along-track component's sine amplitude (km/s^2)." )
            .optional(),
        field(
            "cross_track_cos", &T::cross_track_cos,
            "Parameter of the cross-track component's cosine amplitude (km/s^2)." )
            .optional(),
        field(
            "cross_track_sin", &T::cross_track_sin,
            "Parameter of the cross-track component's sine amplitude (km/s^2)." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::Thrust >
{
    using T = lunorbit::dynamics::Thrust;
    static constexpr std::string_view name = "Thrust";
    static constexpr std::string_view doc =
        "A thruster's thrust over the spacecraft's mass, with its mass flow (spec 0027): three components that are "
        "parameters whose values are the thrust in kN, held in the orbital frame (radial, along_track, cross_track: "
        "RTN "
        "about the centre) or fixed in ICRF (x, y, z); not both. With a spacecraft, the term names its thruster and "
        "gives no mass; without one, it gives its specific_impulse and mass.";
    static constexpr std::string_view tag = "thrust";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The centre (the RTN axes are about it)." ),
        field( "radial", &T::radial, "Parameter of the radial component (kN)." ).optional(),
        field( "along_track", &T::along_track, "Parameter of the along-track component (kN)." ).optional(),
        field( "cross_track", &T::cross_track, "Parameter of the cross-track component (kN)." ).optional(),
        field( "x", &T::x, "Parameter of the ICRF x component (kN)." ).optional(),
        field( "y", &T::y, "Parameter of the ICRF y component (kN)." ).optional(),
        field( "z", &T::z, "Parameter of the ICRF z component (kN)." ).optional(),
        field( "thruster", &T::thruster, "The spacecraft's thruster: its specific impulse." ).optional(),
        field( "specific_impulse", &T::specific_impulse, "Specific impulse; none with a spacecraft.", units::time )
            .optional(),
        field( "mass", &T::mass, "Mass; none where the model has a spacecraft.", units::mass ).optional(),
        field(
            "mass_parameter", &T::mass_parameter,
            "Parameter that is the spacecraft's mass [kg] (spec 0026); none where the model has a spacecraft." )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::CircularThreeBody >
{
    using T = lunorbit::dynamics::CircularThreeBody;
    static constexpr std::string_view name = "CircularThreeBody";
    static constexpr std::string_view doc =
        "The circular restricted three-body problem (spec 0032 section 11): the primary and the secondary on circles "
        "about their barycentre, the dynamics' centre, in the plane of ICRF's x and y, the secondary on +x at the "
        "epoch; the dynamics' whole gravity, with thrust alone beside it.";
    static constexpr std::string_view tag = "cr3bp";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The primary." ),
        field( "secondary", &T::secondary, "The secondary." ),
        field( "distance", &T::distance, "The two bodies' distance.", units::length ),
        field( "epoch", &T::epoch, "Where the secondary is on ICRF's +x." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::Bicircular >
{
    using T = lunorbit::dynamics::Bicircular;
    static constexpr std::string_view name = "Bicircular";
    static constexpr std::string_view doc =
        "The bicircular model (spec 0032 section 11): the circular restricted three-body problem's two bodies and the "
        "Sun on a circle about their barycentre in their plane, at the Keplerian rate of the three gm; the dynamics' "
        "whole gravity, with thrust alone beside it.";
    static constexpr std::string_view tag = "bicircular";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The primary." ),
        field( "secondary", &T::secondary, "The secondary." ),
        field( "distance", &T::distance, "The two bodies' distance.", units::length ),
        field( "epoch", &T::epoch, "Where the secondary is on ICRF's +x." ).optional(),
        field( "sun", &T::sun, "The Sun." ),
        field( "sun_distance", &T::sun_distance, "The Sun's distance from the barycentre.", units::length ),
        field(
            "sun_angle", &T::sun_angle, "The Sun's angle from the secondary's direction at the epoch.", units::angle )
            .optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::SolidTides >
{
    using T = lunorbit::dynamics::SolidTides;
    static constexpr std::string_view name = "SolidTides";
    static constexpr std::string_view doc =
        "The solid Earth tides of the IERS Conventions 2010 (spec 0016): the changes of the centre's geopotential "
        "coefficients of degree 2 to 4 raised by the tide-raising bodies; the centre (the Earth) needs the model's "
        "earth_orientation.";
    static constexpr std::string_view tag = "solid_tides";
    static constexpr auto fields = std::tuple{
        field( "body", &T::body, "The centre; the Earth." ),
        field( "scale", &T::scale, "Parameter that multiplies the acceleration." ).optional(),
        field( "bodies", &T::bodies, "The tide-raising bodies (the Moon and the Sun), each a body with a gm." ),
        field(
            "frequency_dependence", &T::frequency_dependence,
            "Step 2: the frequency dependence of the Love numbers k2m (IERS Tables 6.5a-c)." )
            .optional(),
        field( "pole_tide", &T::pole_tide, "The solid Earth pole tide (IERS section 6.4)." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::EarthOrientationDescription >
{
    using T = lunorbit::dynamics::EarthOrientationDescription;
    static constexpr std::string_view name = "EarthOrientation";
    static constexpr std::string_view doc = "The Earth's orientation, ITRF to ICRF (IERS Conventions 2010, spec 0011).";
    static constexpr auto fields = std::tuple{
        field(
            "precession_nutation", &T::precession_nutation,
            "The IERS tables 5.2a, 5.2b and 5.2d (X, Y and s + XY/2 of IAU 2006/2000A), in this order." ),
        field( "eop", &T::eop, "IERS finals2000A file (UT1 - UTC, pole coordinates, dX, dY)." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::SpanDescription >
{
    using T = lunorbit::dynamics::SpanDescription;
    static constexpr std::string_view name = "Span";
    static constexpr std::string_view doc = "Time interval the model covers.";
    static constexpr auto fields = std::tuple{
        field( "start", &T::start, "First epoch." ),
        field( "end", &T::end, "Last epoch." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::DynamicsDescription >
{
    using T = lunorbit::dynamics::DynamicsDescription;
    static constexpr std::string_view name = "Dynamics";
    static constexpr std::string_view doc = "The dynamics of one object about a fixed centre.";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Name, for messages." ).optional(),
        field( "center", &T::center, "The central body." ),
        field(
            "span", &T::span,
            "Time interval the model covers. Without it, the common coverage of the ephemerides for the third "
            "bodies." ),
        field( "forces", &T::forces, "Force terms, summed in this order." ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ThrusterDescription >
{
    using T = lunorbit::dynamics::ThrusterDescription;
    static constexpr std::string_view name = "Thruster";
    static constexpr std::string_view doc = "A thruster of the spacecraft (spec 0027).";
    static constexpr auto fields = std::tuple{
        field( "name", &T::name, "Its name, which a thrust term names." ),
        field( "thrust", &T::thrust, "Nominal thrust at the full setting.", units::force ),
        field( "specific_impulse", &T::specific_impulse, "Specific impulse.", units::time ),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::SpacecraftDescription >
{
    using T = lunorbit::dynamics::SpacecraftDescription;
    static constexpr std::string_view name = "Spacecraft";
    static constexpr std::string_view doc =
        "What belongs to the spacecraft, once for every term (spec 0027): with it, no drag or radiation pressure term "
        "gives a mass or a mass_parameter of its own.";
    static constexpr auto fields = std::tuple{
        field( "mass", &T::mass, "The mass of every term with a mass.", units::mass ),
        field(
            "mass_parameter", &T::mass_parameter,
            "Parameter that is the spacecraft's mass [kg] (spec 0026): every term with a mass acts on mass / its "
            "value." )
            .optional(),
        field( "thrusters", &T::thrusters, "Its thrusters, by unique name (spec 0027)." ).optional(),
    };
};

template<>
struct lunorbit::config::Describe< lunorbit::dynamics::ModelDescription >
{
    using T = lunorbit::dynamics::ModelDescription;
    static constexpr std::string_view name = "Model";
    static constexpr std::string_view kind = "model";
    static constexpr std::string_view doc = "A lunorbit model: ephemerides, bodies, parameters and dynamics.";
    static constexpr auto fields = std::tuple{
        field(
            "ephemerides", &T::ephemerides,
            "SPK files; relative paths resolve against the directory of this file. Later files take precedence." )
            .optional(),
        field( "bodies", &T::bodies, "Bodies, by unique name." ),
        field( "parameters", &T::parameters, "Parameters, by unique name." ).optional(),
        field(
            "earth_orientation", &T::earth_orientation,
            "The Earth's orientation, needed by spherical_harmonics and drag; relative paths as for the ephemerides." ),
        field(
            "orientations", &T::orientations,
            "Binary PCK files of a field's axes about another body (pa, me; spec 0035); relative paths as for the "
            "ephemerides." )
            .optional(),
        field(
            "constants", &T::constants,
            "Text kernels of a field's axes about another body: the frame kernel of pa and me, the IAU constants of "
            "iau; relative paths as for the ephemerides." )
            .optional(),
        field( "spacecraft", &T::spacecraft, "The spacecraft: its mass, once for every term (spec 0027)." ).optional(),
        field( "dynamics", &T::dynamics, "The dynamics." ),
    };
};

namespace lunorbit::dynamics
{

inline constexpr int model_schema_version = 1;

namespace detail::model_config_impl
{

[[nodiscard]] std::expected< ModelDescription, Error > read( std::string_view yaml, config::ReadContext& c );

} // namespace detail::model_config_impl

// A model description from YAML text; `file` names it in errors ("model.yaml:12:9: ...").
[[nodiscard]] std::expected< ModelDescription, Error > read_model( std::string_view yaml, std::string_view file = {} );

// Block-style YAML that read_model reads back to the same description, bit for bit.
[[nodiscard]] std::string write_model( const ModelDescription& description );

// Reads a model file and builds the model; relative ephemeris paths resolve against the file's directory. Build
// errors are located in the file too.
[[nodiscard]] std::expected< Model, Error > load_model( const std::filesystem::path& file );

// The JSON Schema of model files (draft 2020-12), generated from the field tables.
[[nodiscard]] std::string model_schema();

} // namespace lunorbit::dynamics
