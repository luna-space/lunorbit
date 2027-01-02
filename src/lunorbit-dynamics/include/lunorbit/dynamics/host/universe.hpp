// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The universe (ADR-0032 decisions 2 and 5; spec 0032 section 5.3), tier H: what a scenario's trajectories fly in.
// Its bodies (their constants given here or found in NAIF text kernels by `resolve_universe`), its spacecraft (their
// thrusters, no mass: a state carries the mass), and its dynamics, each named; a dynamics is the model file's
// dynamics with its parameters, centred on one of the bodies.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/dynamics/host/model.hpp"
#include "lunorbit/host/config/adjustable.hpp"
#include "lunorbit/host/config/names.hpp"
#include "lunorbit/host/config/suggest.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/host/frame_kernel.hpp"
#include "lunorbit/time_frames/host/pck_kernels.hpp"
#include "lunorbit/time_frames/host/text_kernel.hpp"
#include "lunorbit/time_frames/pck.hpp"

namespace lunorbit::dynamics
{

// NOLINTBEGIN(readability-redundant-member-init)

// Which kernel gave a body's constants (the constants' entries as written); none: given on the body.
struct ConstantSources
{
    std::optional< std::filesystem::path > gm{};
    std::optional< std::filesystem::path > radius{};
    std::optional< std::filesystem::path > shape{};
};

// A body: its name and, where given, its constants; a value given here replaces the kernels'.
struct UniverseBody
{
    std::string name{};
    std::optional< std::int32_t > naif_id{}; // none: NAIF's id of the name (increment 2.4)
    std::optional< double > gm{};            // km^3/s^2
    std::optional< double > radius{};        // reference radius of the gravity field, km
    std::optional< double > j2{};            // unnormalised
    std::optional< ShapeDescription > shape{};
    std::optional< ConstantSources > sources{}; // written by resolve_universe; read and ignored
};

// A thruster: its thrust at the full setting and its specific impulse, either of which an optimisation may change.
struct UniverseThruster
{
    std::string name{};
    config::Adjustable<> thrust{};           // kN inside, as the model's thrust term
    config::Adjustable<> specific_impulse{}; // s
};

// A spacecraft: what does not change along a trajectory (ADR-0032 decision 5).
struct UniverseSpacecraft
{
    std::string name{};
    std::vector< UniverseThruster > thrusters{};
};

// A dynamics: the model file's, with its own parameters, about one of the universe's bodies.
struct UniverseDynamics
{
    std::string name{};
    config::Ref< UniverseBody > center{};
    std::optional< SpanDescription > span{}; // none: the ephemerides' common coverage
    std::vector< ParameterDescription > parameters{};
    std::vector< ForceDescription > forces{}; // summed in this order
};

// The type of named axes (spec 0032 sections 7.1 and 9.1).
enum class AxesType : std::uint8_t
{
    Equator,   // a body's equator: z its pole, x ICRF's x projected onto it
    BodyFixed, // a body's rotating axes: the Earth's ITRF, the Moon's PA or ME, another body's IAU model
    Rotating,  // turning with two bodies: x towards the second, z along its orbit's angular momentum (section 10.3)
};

// Named axes for orbital elements, a fraction's arcs and a node event (spec 0032 sections 7.1, 9.1 and 10.3): a body's
// equator or its rotating axes (their `model`: the Earth's ITRF, the Moon's principal axes or mean Earth frame, a
// body's IAU model; spec 0034 section 2.3), or the axes that turn with two bodies (`body` the first, `secondary` the
// second), of date or fixed at an epoch. `icrf`, ICRF's axes, is not listed.
struct UniverseAxes
{
    std::string name{};
    AxesType type{ AxesType::Equator };
    config::Ref< UniverseBody > body{};
    std::optional< AxesModel > model{}; // a body's equator and body-fixed axes; required but for the Earth's
    std::optional< config::Ref< UniverseBody > > secondary{};                   // rotating axes' second body
    std::optional< time_frames::Epoch< time_frames::TimeScale::TDB > > epoch{}; // none: of date
};

// A point of a station's horizon (spec 0022 (6)): the lowest elevation it tracks at towards an azimuth.
struct HorizonPointDescription
{
    double azimuth{ 0.0 };   // rad, from north towards east, in [0, 2 pi)
    double elevation{ 0.0 }; // rad
};

// A ground station (spec 0032 section 9.3, spec 0022): geodetic on its body's ellipsoid, turning with the body's
// body-fixed axes; its mask constant or by azimuth.
struct UniverseStation
{
    std::string name{};
    config::Ref< UniverseBody > body{};
    config::Ref< UniverseAxes > axes{};
    double latitude{ 0.0 };  // rad, geodetic
    double longitude{ 0.0 }; // rad, east
    double height{ 0.0 };    // km above the ellipsoid
    double mask{ 0.0 };      // rad
    std::vector< HorizonPointDescription > horizon{};
};

struct UniverseDescription
{
    std::string name{};
    std::vector< std::filesystem::path > constants{};    // NAIF text kernels (increment 2.4)
    std::vector< std::filesystem::path > ephemerides{};  // SPK files; later ones take precedence
    std::vector< std::filesystem::path > orientations{}; // binary PCK files (spec 0034); later ones take precedence
    std::optional< EarthOrientationDescription > earth_orientation{};
    std::vector< UniverseBody > bodies{};
    std::vector< UniverseSpacecraft > spacecraft{};
    std::vector< UniverseDynamics > dynamics{};
    std::vector< UniverseAxes > axes{};
    std::vector< UniverseStation > stations{};
};

// The name of ICRF's axes, which every document may name (spec 0032 section 7.1).
inline constexpr std::string_view icrf_axes = "icrf";

// NOLINTEND(readability-redundant-member-init)

namespace detail::universe_impl
{

inline constexpr std::string_view component = "dynamics.universe";

// NAIF's built-in names of the major bodies and the barycentres (NAIF IDs required reading).
struct NaifName
{
    std::string_view name;
    std::int32_t id;
};

inline constexpr std::array naif_names{
    NaifName{ .name = "SOLAR_SYSTEM_BARYCENTER", .id = 0 },
    NaifName{ .name = "SSB", .id = 0 },
    NaifName{ .name = "MERCURY_BARYCENTER", .id = 1 },
    NaifName{ .name = "VENUS_BARYCENTER", .id = 2 },
    NaifName{ .name = "EARTH_MOON_BARYCENTER", .id = 3 },
    NaifName{ .name = "EMB", .id = 3 },
    NaifName{ .name = "EARTH_BARYCENTER", .id = 3 },
    NaifName{ .name = "MARS_BARYCENTER", .id = 4 },
    NaifName{ .name = "JUPITER_BARYCENTER", .id = 5 },
    NaifName{ .name = "SATURN_BARYCENTER", .id = 6 },
    NaifName{ .name = "URANUS_BARYCENTER", .id = 7 },
    NaifName{ .name = "NEPTUNE_BARYCENTER", .id = 8 },
    NaifName{ .name = "PLUTO_BARYCENTER", .id = 9 },
    NaifName{ .name = "SUN", .id = 10 },
    NaifName{ .name = "MERCURY", .id = 199 },
    NaifName{ .name = "VENUS", .id = 299 },
    NaifName{ .name = "EARTH", .id = 399 },
    NaifName{ .name = "MOON", .id = 301 },
    NaifName{ .name = "MARS", .id = 499 },
    NaifName{ .name = "JUPITER", .id = 599 },
    NaifName{ .name = "SATURN", .id = 699 },
    NaifName{ .name = "URANUS", .id = 799 },
    NaifName{ .name = "NEPTUNE", .id = 899 },
    NaifName{ .name = "PLUTO", .id = 999 },
};

// NAIF's id of a name, its letters in any case and '-' for '_' (`Earth`, `earth_moon_barycenter`).
[[nodiscard]] inline std::optional< std::int32_t > naif_id_of( std::string_view name )
{
    std::string upper;
    for ( const char c : name )
    {
        upper += c == '-' ? '_' : static_cast< char >( std::toupper( static_cast< unsigned char >( c ) ) );
    }
    const auto* const it = std::ranges::find( naif_names, upper, &NaifName::name );
    return it == naif_names.end() ? std::nullopt : std::optional{ it->id };
}

// A kernel read, with its entry as written.
struct Kernel
{
    std::filesystem::path written;
    time_frames::TextKernel kernel;
};

// A constant's first number in the first kernel that has it, and that kernel; two kernels that differ: an error.
struct Found
{
    double value;
    std::size_t kernel;
};

[[nodiscard]] inline std::expected< std::optional< Found >, std::string > constant(
    const std::vector< Kernel >& kernels, const std::string& variable )
{
    std::optional< Found > first;
    for ( std::size_t k = 0; k < kernels.size(); ++k )
    {
        const time_frames::KernelValue* v = kernels[k].kernel.find( variable );
        if ( v == nullptr || v->numbers.empty() )
        {
            continue;
        }
        if ( !first )
        {
            first = Found{ .value = v->numbers.front(), .kernel = k };
        }
        else if ( v->numbers.front() != first->value )
        {
            return std::unexpected{ std::format(
                "{} is {} in {} and {} in {}", variable, first->value, kernels[first->kernel].written.string(),
                v->numbers.front(), kernels[k].written.string() ) };
        }
    }
    return first;
}

// A body's shape from its radii a, b and c in the kernels (spec 0042 section 4.8): the spheroid of equatorial radius a
// and flattening ( a - c ) / a, and its first kernel. None where no kernel has them, where they are not a spheroid's
// (a = b >= c > 0), and where two kernels differ: what needs the shape then asks for it.
struct FoundShape
{
    ShapeDescription value;
    std::size_t kernel;
};

[[nodiscard]] inline std::optional< FoundShape > shape_of( const std::vector< Kernel >& kernels, std::int32_t naif_id )
{
    const std::string variable = std::format( "BODY{}_RADII", naif_id );
    std::optional< FoundShape > first;
    for ( std::size_t k = 0; k < kernels.size(); ++k )
    {
        const time_frames::KernelValue* v = kernels[k].kernel.find( variable );
        if ( v == nullptr || v->numbers.empty() )
        {
            continue;
        }
        const std::vector< double >& r = v->numbers;
        if ( r.size() != 3 || r[0] != r[1] || !( r[2] > 0.0 ) || !( r[2] <= r[0] ) || !std::isfinite( r[0] ) )
        {
            return std::nullopt;
        }
        const ShapeDescription shape{ .equatorial_radius = r[0], .flattening = ( r[0] - r[2] ) / r[0] };
        if ( !first )
        {
            first = FoundShape{ .value = shape, .kernel = k };
        }
        else if (
            shape.equatorial_radius != first->value.equatorial_radius || shape.flattening != first->value.flattening )
        {
            return std::nullopt;
        }
    }
    return first;
}

// The bodies a force names, each with its key under the force (`.body`, `.occulters[1]`).
[[nodiscard]] inline std::vector< std::pair< std::string, std::string > > named_bodies( const ForceDescription& force )
{
    std::vector< std::pair< std::string, std::string > > out;
    std::visit(
        [&]( const auto& f )
        {
            out.emplace_back( f.body, ".body" );
            using F = std::remove_cvref_t< decltype( f ) >;
            if constexpr ( std::same_as< F, SolarRadiationPressure > )
            {
                for ( std::size_t k = 0; k < f.occulters.size(); ++k )
                {
                    out.emplace_back( f.occulters[k], std::format( ".occulters[{}]", k ) );
                }
            }
            else if constexpr ( std::same_as< F, SolidTides > )
            {
                for ( std::size_t k = 0; k < f.bodies.size(); ++k )
                {
                    out.emplace_back( f.bodies[k], std::format( ".bodies[{}]", k ) );
                }
            }
            else if constexpr ( std::same_as< F, CircularThreeBody > )
            {
                out.emplace_back( f.secondary, ".secondary" );
            }
            else if constexpr ( std::same_as< F, Bicircular > )
            {
                out.emplace_back( f.secondary, ".secondary" );
                out.emplace_back( f.sun, ".sun" );
            }
        },
        force );
    return out;
}

// A three-body term's secondary; empty for the other force types.
template< class F >
[[nodiscard]] std::string secondary_of( const F& f )
{
    if constexpr ( requires { f.secondary; } )
    {
        return f.secondary;
    }
    return {};
}

// Spec 0032 section 11.2: the dynamics' three-body term (the CR3BP's or the bicircular model's), if it has one.
[[nodiscard]] inline const ForceDescription* three_body_term( const UniverseDynamics& d )
{
    const auto f =
        std::ranges::find_if( d.forces, []( const ForceDescription& g ) { return three_body( force_kind( g ) ); } );
    return f == d.forces.end() ? nullptr : &*f;
}

// Whether a force needs the centre's radius and j2: zonal_j2, and a third body's indirect oblateness.
[[nodiscard]] inline bool needs_oblateness( const ForceDescription& force )
{
    if ( std::holds_alternative< ZonalJ2 >( force ) )
    {
        return true;
    }
    const auto* t = std::get_if< ThirdBody >( &force );
    return t != nullptr && t->indirect_oblateness;
}

[[nodiscard]] inline Error error( std::string path, std::string message )
{
    return Error{ .component = std::string{ component }, .message = std::move( message ), .path = std::move( path ) };
}

// The kernels of the constants, each read, its errors at its entry.
[[nodiscard]] inline std::vector< Kernel > kernels(
    const UniverseDescription& u, const std::filesystem::path& base, std::vector< Error >& errors )
{
    std::vector< Kernel > out;
    for ( std::size_t i = 0; i < u.constants.size(); ++i )
    {
        const std::filesystem::path& written = u.constants[i];
        const auto k =
            time_frames::read_text_kernel( written.is_relative() && !base.empty() ? base / written : written );
        if ( !k )
        {
            errors.push_back( error( std::format( "constants[{}]", i ), k.error().message ) );
            continue;
        }
        out.push_back( Kernel{ .written = written, .kernel = *k } );
    }
    return out;
}

// A body's id and its constants from the kernels where it does not give them; false where that failed.
[[nodiscard]] inline bool resolve_body(
    UniverseBody& b, const std::vector< Kernel >& kernels, std::vector< Error >& errors )
{
    const std::string at = "bodies." + b.name;
    b.sources.reset();
    if ( !b.naif_id )
    {
        b.naif_id = naif_id_of( b.name );
        if ( !b.naif_id )
        {
            errors.push_back( error( at, std::format( "no NAIF id for '{}': give its naif_id", b.name ) ) );
            return false;
        }
    }
    ConstantSources sources{};
    bool ok = true;
    const auto fill = [&]( std::optional< double >& value, std::optional< std::filesystem::path >& source,
                           const std::string& variable )
    {
        if ( value )
        {
            return;
        }
        const auto found = constant( kernels, variable );
        if ( !found )
        {
            errors.push_back( error( at, found.error() ) );
            ok = false;
        }
        else if ( *found )
        {
            value = ( *found )->value;
            source = kernels[( *found )->kernel].written;
        }
    };
    fill( b.gm, sources.gm, std::format( "BODY{}_GM", *b.naif_id ) );
    fill( b.radius, sources.radius, std::format( "BODY{}_RADII", *b.naif_id ) );
    if ( !b.shape )
    {
        if ( const auto found = shape_of( kernels, *b.naif_id ) )
        {
            b.shape = found->value;
            sources.shape = kernels[found->kernel].written;
        }
    }
    if ( sources.gm || sources.radius || sources.shape )
    {
        b.sources = sources;
    }
    return ok;
}

// A station (spec 0032 section 9.3): on a body with its shape, turning with that body's body-fixed axes of date, its
// horizon's points by increasing azimuth.
inline void check_station( const UniverseDescription& u, const UniverseStation& s, std::vector< Error >& errors )
{
    const std::string at = "stations." + s.name;
    const auto b = std::ranges::find( u.bodies, s.body.name, &UniverseBody::name );
    if ( b != u.bodies.end() && !b->shape )
    {
        errors.push_back( error(
            at + ".body", std::format(
                              "the station stands on {}'s ellipsoid: give the body its shape (equatorial_radius and "
                              "flattening), or the universe's constants a kernel with its radii",
                              b->name ) ) );
    }
    const auto a = std::ranges::find( u.axes, s.axes.name, &UniverseAxes::name );
    if ( s.axes.name == icrf_axes ||
         ( a != u.axes.end() && ( a->type != AxesType::BodyFixed || a->body.name != s.body.name || a->epoch ) ) )
    {
        errors.push_back( error(
            at + ".axes", std::format(
                              "a station turns with its body's body-fixed axes of date: name axes of type body_fixed, "
                              "body {} and no epoch",
                              s.body.name ) ) );
    }
    for ( std::size_t k = 1; k < s.horizon.size(); ++k )
    {
        if ( !( s.horizon[k].azimuth > s.horizon[k - 1].azimuth ) )
        {
            errors.push_back( error(
                std::format( "{}.horizon[{}].azimuth", at, k ),
                "the horizon's points go by increasing azimuth, from north towards east" ) );
        }
    }
}

// Spec 0032 section 10.4: NAIF's barycentres are 0 (the solar system's) and 1 to 9 (a planet and its moons').
[[nodiscard]] inline bool barycentre( const UniverseBody& b ) noexcept
{
    return b.naif_id && *b.naif_id >= 0 && *b.naif_id <= 9;
}

// "...: give gm on the body or add a kernel that has BODY301_GM"
[[nodiscard]] inline std::string remedy( const UniverseBody& b, std::string_view constant, std::string_view variable )
{
    return b.naif_id
               ? std::format( "give {} on the body or add a kernel that has BODY{}_{}", constant, *b.naif_id, variable )
               : std::format( "give {} on the body", constant );
}

// The Earth's axes (spec 0032 sections 7.1 and 9.1): ITRF (model itrf, or none) or the CIP's equator (no model), each
// with the universe's Earth orientation; or either by the IAU model as another body's (spec 0040 section 6), for epochs
// that no file of Earth orientation reaches; the error, if any.
[[nodiscard]] inline std::optional< Error > earth_axes_error(
    const UniverseDescription& u, const UniverseAxes& a, const std::string& at )
{
    const bool fixed = a.type == AxesType::BodyFixed;
    if ( a.model == AxesModel::Iau )
    {
        return std::nullopt; // its text PCK is BodyOrientations'
    }
    if ( a.model && ( *a.model != AxesModel::Itrf || !fixed ) )
    {
        return error(
            at + ".model", fixed ? "the Earth's body-fixed axes are ITRF (model itrf, or none) or the IAU model's (iau)"
                                 : "the Earth's equator is the CIP's (no model) or the IAU model's (iau)" );
    }
    if ( !u.earth_orientation )
    {
        return error(
            at + ".body", fixed ? "the Earth's body-fixed axes, ITRF, need the universe's earth_orientation"
                                : "the Earth's equator needs the universe's earth_orientation (its pole the CIP)" );
    }
    return std::nullopt;
}

// Another body's axes than the Earth's (spec 0034 section 2.3): the Moon's model pa, me or iau, another body's iau; pa
// and me with the universe's orientations and constants. Why the model is refused, if it is.
[[nodiscard]] inline std::optional< std::string > body_model_error(
    const UniverseDescription& u, const UniverseAxes& a, const UniverseBody& b )
{
    const bool moon = b.naif_id == std::optional< std::int32_t >{ 301 };
    const std::string what =
        std::format( "the {} of {}", a.type == AxesType::BodyFixed ? "body-fixed axes" : "equator", b.name );
    if ( !a.model )
    {
        return moon
                   ? std::format(
                         "name the model of {}: pa (the principal axes, a gravity field's), me (the mean Earth / "
                         "polar axis frame, sites' and maps') or iau (the IAU model, about 100 m from me)",
                         what )
                   : std::format( "name the model of {}: iau (the IAU model of a text PCK among the constants)", what );
    }
    if ( *a.model == AxesModel::Itrf )
    {
        return std::format( "{}: itrf is the Earth's", what );
    }
    if ( *a.model == AxesModel::Iau )
    {
        return std::nullopt;
    }
    if ( !moon )
    {
        return std::format( "{}: pa and me are the Moon's; another body's model is iau", what );
    }
    if ( u.orientations.empty() || u.constants.empty() )
    {
        return std::string{
            "the Moon's pa and me need the universe's orientations (a binary PCK of its principal axes, such as NAIF's "
            "moon_pa_de440_200625.bpc) and the frame kernel that names them among its constants (moon_de440_250416.tf)"
        };
    }
    return std::nullopt;
}

// Named axes: not `icrf`; the Earth's equator or ITRF with the universe's Earth orientation, or by the IAU model;
// another body's equator or body-fixed axes by their `model` (spec 0034 section 2.3: the Moon's pa, me or iau, another
// body's iau; their files are `BodyOrientations`'); the axes of two bodies with their second, another body (section
// 10.3: their chain is the dynamics' setup's, an error there where the files do not connect them).
inline void check_axes( const UniverseDescription& u, const UniverseAxes& a, std::vector< Error >& errors )
{
    const std::string at = "axes." + a.name;
    if ( a.name == icrf_axes )
    {
        errors.push_back( error( at, "'icrf' is ICRF's axes, which need no entry; name these otherwise" ) );
        return;
    }
    if ( a.type == AxesType::Rotating )
    {
        if ( !a.secondary )
        {
            errors.push_back( error(
                at, "axes that turn with two bodies need the second: name it as `secondary`, the first `body`" ) );
        }
        else if ( a.secondary->name == a.body.name )
        {
            errors.push_back(
                error( at + ".secondary", std::format( "the second body is the first, {}", a.body.name ) ) );
        }
        return;
    }
    if ( a.secondary )
    {
        errors.push_back( error( at + ".secondary", "only axes of type rotating have a second body" ) );
    }
    const auto b = std::ranges::find( u.bodies, a.body.name, &UniverseBody::name );
    if ( b == u.bodies.end() || !b->naif_id )
    {
        return; // the reader's reference error, or the body's own; a description made in code: the trajectory's
    }
    if ( b->naif_id == std::optional< std::int32_t >{ 399 } )
    {
        if ( auto e = earth_axes_error( u, a, at ) )
        {
            errors.push_back( std::move( *e ) );
        }
        return;
    }
    if ( auto message = body_model_error( u, a, *b ) )
    {
        errors.push_back( error( at + ".model", std::move( *message ) ) );
    }
}

// A dynamics' bodies: each one it names exists and has its gm; the centre's radius and j2 where a term needs them.
// A body whose resolution failed (`failed`) has its error already.
class BodyCheck
{
public:
    BodyCheck(
        const std::vector< UniverseBody >& bodies, const std::vector< std::string >& failed,
        std::vector< Error >& errors )
        : bodies_( &bodies )
        , failed_( &failed )
        , errors_( &errors )
    {
    }

    void dynamics( const UniverseDynamics& d ) const
    {
        const std::string at = "dynamics." + d.name;
        const UniverseBody* center = body( d.center.name );
        if ( center == nullptr )
        {
            errors_->push_back( error( at + ".center", unknown( d.center.name ) ) );
            return;
        }
        const bool circles = three_body_term( d ) != nullptr;
        if ( barycentre( *center ) && !circles )
        {
            errors_->push_back( error(
                at + ".center", std::format(
                                    "{} is a barycentre (NAIF {}), with no point mass of its own to be a dynamics' "
                                    "central term: name a "
                                    "body as the centre, the barycentre as a state's or a function's",
                                    center->name, center->naif_id.value_or( 0 ) ) ) );
            return;
        }
        if ( circles && !barycentre( *center ) )
        {
            errors_->push_back( error(
                at + ".center", std::format(
                                    "{} is not a barycentre: a three-body dynamics is about its two bodies' barycentre "
                                    "(NAIF 0 to 9, EMB for the Earth and the Moon)",
                                    center->name ) ) );
            return;
        }
        if ( !center->gm && !settled( *center ) && !circles )
        {
            errors_->push_back( error(
                at + ".center",
                std::format( "the centre {} needs its gm: {}", center->name, remedy( *center, "gm", "GM" ) ) ) );
        }
        for ( std::size_t k = 0; k < d.forces.size(); ++k )
        {
            force( d.forces[k], std::format( "{}.forces[{}]", at, k ), *center );
        }
        if ( const auto second = build_impl::second_oblateness( d.forces ) )
        {
            errors_->push_back(
                error( std::format( "{}.forces[{}]", at, *second ), std::string{ build_impl::oblateness_twice } ) );
        }
    }

private:
    void force( const ForceDescription& f, const std::string& at, const UniverseBody& center ) const
    {
        const char* kind = std::visit(
            []( const auto& g ) { return force_name( kind_of< std::remove_cvref_t< decltype( g ) > >() ); }, f );
        for ( const auto& [name, key] : named_bodies( f ) )
        {
            const UniverseBody* b = body( name );
            if ( b == nullptr )
            {
                errors_->push_back( error( at + key, unknown( name ) ) );
            }
            else if ( !b->gm && b != &center && !settled( *b ) )
            {
                errors_->push_back( error(
                    at, std::format(
                            "the {} term names {}, which needs its gm: {}", kind, name, remedy( *b, "gm", "GM" ) ) ) );
            }
        }
        if ( !needs_oblateness( f ) || settled( center ) )
        {
            return;
        }
        if ( !center.radius )
        {
            errors_->push_back( error(
                at, std::format(
                        "the {} term needs the centre {}'s radius: {}", kind, center.name,
                        remedy( center, "radius", "RADII" ) ) ) );
        }
        if ( !center.j2 )
        {
            errors_->push_back( error(
                at, std::format( "the {} term needs the centre {}'s j2: give j2 on the body", kind, center.name ) ) );
        }
    }

    [[nodiscard]] const UniverseBody* body( const std::string& name ) const
    {
        const auto it = std::ranges::find( *bodies_, name, &UniverseBody::name );
        return it == bodies_->end() ? nullptr : &*it;
    }

    [[nodiscard]] bool settled( const UniverseBody& b ) const
    {
        return std::ranges::find( *failed_, b.name ) != failed_->end();
    }

    [[nodiscard]] std::string unknown( const std::string& name ) const
    {
        std::string list;
        std::vector< std::string > names;
        names.reserve( bodies_->size() );
        for ( const UniverseBody& b : *bodies_ )
        {
            list += list.empty() ? b.name : ", " + b.name;
            names.push_back( b.name );
        }
        return std::format( "unknown body '{}' (defined: {}){}", name, list, config::did_you_mean( name, names ) );
    }

    const std::vector< UniverseBody >* bodies_;
    const std::vector< std::string >* failed_;
    std::vector< Error >* errors_;
};

} // namespace detail::universe_impl

// The universe with every body's NAIF id and its gm and radius from the kernels where the body does not give them
// (each kernel's entry in the body's `sources`), every dynamics' bodies and every named axes checked (spec 0032
// sections 5.3 and 7.1), the body axes' orientations resolved (spec 0034 section 2.3); relative kernel paths resolve
// against `base_directory`. Every error is collected, each with its entry's path.
[[nodiscard]] std::expected< UniverseDescription, std::vector< Error > > resolve_universe(
    UniverseDescription u, const std::filesystem::path& base_directory = {} );

// The universe's orientation files read once and each of its body axes' orientation (`model` pa, me or iau) resolved
// from them and its constants (spec 0034 section 2.3): MOON_PA and MOON_ME through the frame kernel, whose PCK frame
// the files must hold with type-2 segments; the IAU model from BODYnnn_POLE_RA, _POLE_DEC and _PM. Relative paths
// resolve against `base_directory`; the files' errors and each axes' are kept (resolve_universe reports them, a use
// names them).
class BodyOrientations
{
public:
    BodyOrientations() = default;

    explicit BodyOrientations( const UniverseDescription& u, const std::filesystem::path& base_directory = {} );

    // The axes' orientation, or why there is none.
    [[nodiscard]] std::expected< BodyOrientation, std::string > of( std::string_view axes ) const;

    // The files' errors, each at its entry (`orientations[i]`, `constants[i]`), and each axes' (`axes.NAME.model`).
    [[nodiscard]] const std::vector< Error >& errors() const noexcept { return errors_; }

    [[nodiscard]] bool empty() const noexcept { return entries_.empty(); }

private:
    struct Entry
    {
        std::string axes;
        BodyOrientation orientation;
        std::string error;
    };

    std::vector< Entry > entries_;
    std::vector< Error > errors_;
};

namespace detail::universe_impl
{

// "no dynamics named 'x' (defined: a, b); did you mean 'a'?"
template< class T >
[[nodiscard]] Error not_found(
    std::string_view what, std::string_view key, std::string_view name, const std::vector< T >& entries )
{
    std::string list;
    std::vector< std::string > names;
    names.reserve( entries.size() );
    for ( const T& e : entries )
    {
        list += list.empty() ? e.name : ", " + e.name;
        names.push_back( e.name );
    }
    return error(
        std::string{ key },
        std::format(
            "no {} named '{}' ({}){}", what, name, list.empty() ? "none defined" : "defined: " + list,
            config::did_you_mean( name, names ) ) );
}

} // namespace detail::universe_impl

// The model description of one of a resolved universe's dynamics (spec 0032 section 5.3), for build(): the bodies it
// names in the universe's order, its span, parameters and forces, the universe's ephemerides and Earth orientation;
// with a spacecraft, its thrusters and `mass` [kg], the mass at the arc's start, as the model's spacecraft.
[[nodiscard]] std::expected< ModelDescription, Error > model_description(
    const UniverseDescription& universe, std::string_view dynamics,
    std::optional< std::string_view > spacecraft = std::nullopt, double mass = 0.0 );

// The universe's ephemerides read, for `body_states`; relative paths as written or against `base_directory`. The errors
// at `ephemerides[i]`.
[[nodiscard]] std::expected< std::shared_ptr< const time_frames::SpkKernels >, Error > read_ephemerides(
    const UniverseDescription& universe, const std::filesystem::path& base_directory = {} );

// Spec 0034 section 3.1: `body`'s states about `center` at TDB epochs from a resolved universe's ephemerides (spec 0032
// section 9.4's chain, the files read once), in ICRF [km, km/s], one a row; relative paths as written (a model's) or
// against `base_directory`; with `kernels`, those in place of the files (read_ephemerides'). The errors at `body`,
// `center`, `ephemerides[i]` or the epoch's index.
[[nodiscard]] std::expected< std::vector< Vec6d >, Error > body_states(
    const UniverseDescription& universe, std::string_view body, std::string_view center,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::filesystem::path& base_directory = {},
    std::shared_ptr< const time_frames::SpkKernels > kernels = nullptr );

} // namespace lunorbit::dynamics
