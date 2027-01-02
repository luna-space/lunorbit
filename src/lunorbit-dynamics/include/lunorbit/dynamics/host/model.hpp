// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// Model descriptions and build (spec 0007), tier H: a description (plain aggregates, the complete programmatic
// interface; files are its serialisation, host/model_config.hpp) is checked and built once into an immutable
// Model, which owns the ephemerides and the evaluation plan and hands out tier-K views (ModelView,
// ModelDynamics).
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <format>
#include <initializer_list>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "lunorbit/dynamics/drag.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/gravity_field.hpp"
#include "lunorbit/dynamics/host/body_orientation.hpp"
#include "lunorbit/dynamics/host/gravity_field.hpp"
#include "lunorbit/dynamics/host/space_weather.hpp"
#include "lunorbit/dynamics/model.hpp"
#include "lunorbit/dynamics/nrlmsise00_data.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/dynamics/srp.hpp"
#include "lunorbit/dynamics/three_body.hpp"
#include "lunorbit/host/error.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/earth_orientation.hpp"
#include "lunorbit/time_frames/host/format.hpp"
#include "lunorbit/time_frames/host/spk_chains.hpp"
#include "lunorbit/time_frames/host/spk_kernels.hpp"
#include "lunorbit/time_frames/spk.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"

namespace lunorbit::dynamics
{

// Members default to {} explicitly, so that designated initialisers may omit them.
// NOLINTBEGIN(readability-redundant-member-init)

// A body's shape: an oblate spheroid in its axes (spec 0014, "Body shape").
struct ShapeDescription
{
    double equatorial_radius{ 0.0 }; // km
    double flattening{ 0.0 };
};

struct BodyDescription
{
    std::string name{};
    std::int32_t naif_id{ 0 };
    double gm{ 0.0 };     // km^3/s^2
    double radius{ 0.0 }; // reference radius of the gravity field, km (ZonalJ2, indirect_oblateness)
    double j2{ 0.0 };     // unnormalised
    std::optional< ShapeDescription > shape{}; // drag: the centre's; SRP: the Sun's and the occulters' (radii)
};

struct ParameterDescription
{
    std::string name{};
    double value{ 1.0 }; // nominal value
};

// -mu r / |r|^3 of the centre (spec 0001 eq. (2)).
struct PointMass
{
    std::string body{};
    std::string scale{}; // the parameter that multiplies the term; empty: none
};

// J2 of the centre (spec 0001 eq. (3)).
struct ZonalJ2
{
    std::string body{};
    std::string scale{};
};

// A third body (spec 0001 eq. (4)); with indirect_oblateness also ( mu_b / mu_c ) a_J2( s ) of eq. (1).
struct ThirdBody
{
    std::string body{};
    std::string scale{};
    bool indirect_oblateness{ false };
};

// The centre's spherical-harmonic field in its body-fixed axes, degrees 2 .. degree (spec 0012). The Earth's turns with
// ITRF, from the model's earth_orientation; another body's with its `model`'s axes, from the model's orientations and
// constants (spec 0035 section 3).
struct SphericalHarmonics
{
    std::string body{};
    std::string scale{};
    std::filesystem::path field{}; // an ICGEM .gfc file or a PDS SHADR table; relative paths as the ephemerides
    std::int32_t degree{ 0 };
    std::int32_t order{ 0 };
    // Holds the coefficients' yearly rates (gfct with drifts) at this epoch; none: they follow the time.
    std::optional< time_frames::Epoch< time_frames::TimeScale::TDB > > epoch{};
    std::optional< AxesModel > model{}; // the field's axes: none or itrf the Earth's; pa, me or iau another body's
};

// Spec 0014 (4): rho = rho0 exp( -( h - h0 ) / H ) on the geodetic height.
struct ExponentialAtmosphere
{
    double reference_height{ 0.0 };  // km
    double reference_density{ 0.0 }; // kg/km^3
    double scale_height{ 0.0 };      // km
};

// NRLMSISE-00 (spec 0016): the effective mass density for drag with CelesTrak's space weather (SW-All.csv), which
// must cover the span from four days before its start to a day after its end.
struct Nrlmsise00Atmosphere
{
    std::filesystem::path space_weather{}; // relative paths as for the ephemerides
    // The magnetic activity from the day's Ap alone (the Fortran's SW(9) = 1) in place of the 3-hour Ap array (-1, the
    // default), as other flight dynamics software runs the model; spec 0016 revision 4.
    bool daily_ap{ false };
};

// The density models of drag.
using AtmosphereDescription = std::variant< ExponentialAtmosphere, Nrlmsise00Atmosphere >;

// Cannonball drag in the centre's atmosphere, co-rotating with ITRF (spec 0014 (2)-(6)). The centre must be the
// Earth, with a shape and the model's earth_orientation.
struct Drag
{
    std::string body{};
    std::string scale{};
    double area{ 0.0 }; // km^2
    double mass{ 0.0 }; // kg
    double cd{ 0.0 };
    AtmosphereDescription atmosphere{};
    std::string mass_parameter{}; // spec 0026: the parameter that is the spacecraft's mass [kg]; empty: none
};

// Cannonball solar radiation pressure with a conical shadow (spec 0014 (7)-(10)). The body is the source, the Sun
// (NAIF 10); occulters are bodies with a shape (the centre may be one), and then the Sun needs a shape too.
struct SolarRadiationPressure
{
    std::string body{};
    std::string scale{};
    double area{ 0.0 }; // km^2
    double mass{ 0.0 }; // kg
    double cr{ 0.0 };
    std::vector< std::string > occulters{};
    std::string mass_parameter{}; // spec 0026: the parameter that is the spacecraft's mass [kg]; empty: none
};

// Constant accelerations in the radial, along-track and cross-track directions about the centre (spec 0014 (13)).
// Each component names a model parameter whose value is that component in km/s^2; an empty name: no component.
// The parameters are the accelerations themselves, not scales: the term has no scale.
struct Empirical
{
    std::string body{};
    std::string radial{};
    std::string along_track{};
    std::string cross_track{};
    // Spec 0014 (13a), revision 8: the parameters of the once-per-revolution components, the amplitudes of the cosine
    // and of the sine of the argument of latitude (from the ascending node on ICRF's equator).
    std::string radial_cos{};
    std::string radial_sin{};
    std::string along_track_cos{};
    std::string along_track_sin{};
    std::string cross_track_cos{};
    std::string cross_track_sin{};
};

// The solid Earth tides of the centre (spec 0016): the IERS 2010 changes of its geopotential coefficients of degree 2
// to 4 raised by the tide-raising bodies (the Moon and the Sun), with the frequency dependence (Step 2) and the pole
// tide optional. They apply to the centre's spherical-harmonic field (its GM, radius and tide system) or, without
// one, to the centre's gm and radius, tide-free.
struct SolidTides
{
    std::string body{};
    std::string scale{};
    std::vector< std::string > bodies{};
    bool frequency_dependence{ true };
    bool pole_tide{ true };
};

// Spec 0027 (1), (2): a thruster's thrust, three components that are parameters [N]: radial, along_track and
// cross_track held in the orbital frame (RTN about the centre), or x, y and z fixed in ICRF; not both. The specific
// impulse is the spacecraft's thruster's (`thruster`), or the term's own without a spacecraft; the mass as for drag.
struct Thrust
{
    std::string body{};
    std::string radial{};
    std::string along_track{};
    std::string cross_track{};
    std::string x{};
    std::string y{};
    std::string z{};
    std::string thruster{};         // the spacecraft's thruster (spec 0027); empty: the term's specific impulse
    double specific_impulse{ 0.0 }; // s
    double mass{ 0.0 };             // kg
    std::string mass_parameter{};   // spec 0026: the parameter that is the spacecraft's mass [kg]; empty: none
};

// Spec 0032 (1), (2): the circular restricted three-body problem, the dynamics' whole gravity. The primary (`body`) and
// the secondary on circles at `distance` about their barycentre, the dynamics' centre, in the plane of ICRF's x and y,
// the secondary on +x at `epoch` and turning about +z; the bodies' gm the model's.
struct CircularThreeBody
{
    std::string body{}; // the primary
    std::string secondary{};
    double distance{ 0.0 }; // km
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{};
};

// Spec 0032 (3): the bicircular model, the CR3BP's two bodies and the Sun on a circle of `sun_distance` about their
// barycentre in their plane, at `sun_angle` from the secondary's direction at `epoch`.
struct Bicircular
{
    std::string body{}; // the primary
    std::string secondary{};
    double distance{ 0.0 }; // km
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{};
    std::string sun{};
    double sun_distance{ 0.0 }; // km
    double sun_angle{ 0.0 };    // rad
};

using ForceDescription = std::variant<
    PointMass, ZonalJ2, ThirdBody, SphericalHarmonics, Drag, SolarRadiationPressure, Empirical, SolidTides, Thrust,
    CircularThreeBody, Bicircular >;

// The Earth's orientation (spec 0011): the IERS tables 5.2a, 5.2b, 5.2d and an IERS finals2000A file.
struct EarthOrientationDescription
{
    std::vector< std::filesystem::path > precession_nutation{};
    std::filesystem::path eop{};
};

struct SpanDescription
{
    time_frames::Epoch< time_frames::TimeScale::TDB > start{};
    time_frames::Epoch< time_frames::TimeScale::TDB > end{};
};

struct DynamicsDescription
{
    std::string name{};
    std::string center{};
    std::optional< SpanDescription > span{};  // none: the ephemerides' common coverage (spec 0007, "Span")
    std::vector< ForceDescription > forces{}; // summed in this order
};

// Spec 0027 (increment 1): what belongs to the spacecraft, once for every term: its mass (the mass of every term with
// a mass) and the parameter that is that mass (spec 0026). With it, no term gives its own.
// Spec 0027 (increment 2): a thruster of the spacecraft: its nominal thrust and its specific impulse.
struct ThrusterDescription
{
    std::string name{};
    double thrust{ 0.0 };           // N, at the full setting
    double specific_impulse{ 0.0 }; // s
};

struct SpacecraftDescription
{
    double mass{ 0.0 };                             // kg
    std::string mass_parameter{};                   // spec 0026: the parameter that is the spacecraft's mass [kg]
    std::vector< ThrusterDescription > thrusters{}; // spec 0027 increment 2
};

struct ModelDescription
{
    std::vector< std::filesystem::path > ephemerides{}; // SPK files; later ones take precedence
    std::vector< BodyDescription > bodies{};
    std::vector< ParameterDescription > parameters{};
    std::optional< EarthOrientationDescription > earth_orientation{}; // needed by spherical_harmonics and drag
    // Spec 0035 section 3: the binary PCK files and the text kernels (a frame kernel, IAU constants) of a field's axes
    // about another body than the Earth, as the universe's (spec 0034).
    std::vector< std::filesystem::path > orientations{};
    std::vector< std::filesystem::path > constants{};
    std::optional< SpacecraftDescription > spacecraft{}; // spec 0027; none: each term's mass
    DynamicsDescription dynamics{};
};

struct BuildOptions
{
    std::filesystem::path base_directory{}; // relative ephemeris paths resolve against it; empty: the working directory
};
// NOLINTEND(readability-redundant-member-init)

// The kind of a force description type.
template< class F >
[[nodiscard]] constexpr ForceKind kind_of() noexcept
{
    if constexpr ( std::same_as< F, PointMass > )
    {
        return ForceKind::PointMass;
    }
    else if constexpr ( std::same_as< F, ZonalJ2 > )
    {
        return ForceKind::ZonalJ2;
    }
    else if constexpr ( std::same_as< F, SphericalHarmonics > )
    {
        return ForceKind::SphericalHarmonics;
    }
    else if constexpr ( std::same_as< F, Drag > )
    {
        return ForceKind::Drag;
    }
    else if constexpr ( std::same_as< F, SolarRadiationPressure > )
    {
        return ForceKind::SolarRadiationPressure;
    }
    else if constexpr ( std::same_as< F, Thrust > )
    {
        return ForceKind::Thrust;
    }
    else if constexpr ( std::same_as< F, Empirical > )
    {
        return ForceKind::Empirical;
    }
    else if constexpr ( std::same_as< F, SolidTides > )
    {
        return ForceKind::SolidTides;
    }
    else if constexpr ( std::same_as< F, CircularThreeBody > )
    {
        return ForceKind::CR3BP;
    }
    else if constexpr ( std::same_as< F, Bicircular > )
    {
        return ForceKind::Bicircular;
    }
    else
    {
        static_assert( std::same_as< F, ThirdBody > );
        return ForceKind::ThirdBody;
    }
}

[[nodiscard]] inline ForceKind force_kind( const ForceDescription& f )
{
    return std::visit( []< class F >( const F& ) { return kind_of< F >(); }, f );
}

// The name of a force type in files and messages.
[[nodiscard]] constexpr const char* force_name( ForceKind kind ) noexcept
{
    switch ( kind )
    {
    case ForceKind::PointMass:
        return "point_mass";
    case ForceKind::ZonalJ2:
        return "zonal_j2";
    case ForceKind::ThirdBody:
        return "third_body";
    case ForceKind::SphericalHarmonics:
        return "spherical_harmonics";
    case ForceKind::Drag:
        return "drag";
    case ForceKind::SolarRadiationPressure:
        return "solar_radiation_pressure";
    case ForceKind::Empirical:
        return "empirical";
    case ForceKind::SolidTides:
        return "solid_tides";
    case ForceKind::Thrust:
        return "thrust";
    case ForceKind::CR3BP:
        return "cr3bp";
    case ForceKind::Bicircular:
        return "bicircular";
    }
    return "unknown";
}

// Spec 0032 section 11.2: whether a force kind is a three-body model's, the dynamics' whole gravity.
[[nodiscard]] constexpr bool three_body( ForceKind kind ) noexcept
{
    return kind == ForceKind::CR3BP || kind == ForceKind::Bicircular;
}

class Model;
[[nodiscard]] std::expected< Model, Error > build( ModelDescription description, const BuildOptions& options = {} );

// A built model: immutable, move-only, safe to share between threads (ADR-0007). Views and dynamics refer to its
// storage and are valid while it lives.
class Model
{
public:
    Model( const Model& ) = delete;
    Model& operator=( const Model& ) = delete;
    Model( Model&& ) noexcept = default;
    Model& operator=( Model&& ) noexcept = default;
    ~Model() = default;

    [[nodiscard]] ModelView view() const noexcept
    {
        return ModelView{ .chains = { .images = kernels_.images(),
                                      .segments = kernels_.segments(),
                                      .blocks = blocks_,
                                      .links = links_ },
                          .pairs = pairs_,
                          .terms = terms_,
                          .start = span_.start,
                          .end = span_.end,
                          .bounded = bounded_,
                          .fields = field_views_,
                          .earth_orientation = orientation_in_dynamics_ ? earth_orientation_.view()
                                                                        : time_frames::EarthOrientationTable{},
                          .center_axes = center_axes(),
                          .rotation_rate = rotation_rate_,
                          .contact_term = contact_term_,
                          .tide_term = tide_term_,
                          .nrlmsise00 = atmosphere_term_ >= 0 ? nrlmsise00_coefficients() : nrlmsise00::Coefficients{},
                          .space_weather = space_weather_.view(),
                          .atmosphere_term = atmosphere_term_,
                          .mass_parameter = mass_parameter_,
                          .thrust = thrust_ };
    }

    // NRLMSISE-00's coefficients: views of the generated tables (static storage, one copy per program).
    [[nodiscard]] static nrlmsise00::Coefficients nrlmsise00_coefficients() noexcept
    {
        return {
            .parm7 = nrlmsise00::parm7, .ptm = nrlmsise00::ptm, .pdm = nrlmsise00::pdm, .pavgm = nrlmsise00::pavgm
        };
    }

    // The space weather over the span (spec 0016); empty without an NRLMSISE-00 term.
    [[nodiscard]] const SpaceWeather& space_weather() const noexcept { return space_weather_; }

    // The dynamics with the nominal parameter values.
    [[nodiscard]] ModelDynamics< double > dynamics() const noexcept
    {
        return ModelDynamics< double >{ .model = view(), .p = nominal_ };
    }

    // The dynamics with parameter values p (in index order, one per parameter; p must outlive the result).
    template< class Tp >
    [[nodiscard]] std::expected< ModelDynamics< Tp >, Error > dynamics( std::span< const Tp > p ) const
    {
        if ( p.size() != nominal_.size() )
        {
            return std::unexpected{ Error{
                .component = "dynamics.model",
                .message = std::format( "{} parameter values for {} parameters", p.size(), nominal_.size() ) } };
        }
        return ModelDynamics< Tp >{ .model = view(), .p = p };
    }

    // Spec 0026 (2): the dynamics with the mass as the state's seventh component, at the nominal parameter values or
    // at p (which must outlive the result).
    [[nodiscard]] MassModelDynamics< double > mass_dynamics() const noexcept
    {
        return MassModelDynamics< double >{ .model = view(), .p = nominal_, .flow = 0.0 };
    }

    template< class Tp >
    [[nodiscard]] std::expected< MassModelDynamics< Tp >, Error > mass_dynamics( std::span< const Tp > p ) const
    {
        if ( p.size() != nominal_.size() )
        {
            return std::unexpected{ Error{
                .component = "dynamics.model",
                .message = std::format( "{} parameter values for {} parameters", p.size(), nominal_.size() ) } };
        }
        return MassModelDynamics< Tp >{ .model = view(), .p = p, .flow = 0.0 };
    }

    // Nominal parameter values, in index order (the description's order).
    [[nodiscard]] std::span< const double > parameters() const noexcept { return nominal_; }

    [[nodiscard]] std::optional< std::size_t > parameter_index( std::string_view name ) const noexcept
    {
        for ( std::size_t k = 0; k < description_.parameters.size(); ++k )
        {
            if ( description_.parameters[k].name == name )
            {
                return k;
            }
        }
        return std::nullopt;
    }

    // Values of all parameters in index order, for dynamics( p ): the named ones as given (any scalar type, such
    // as duals with global columns), the others at their nominal values. Unknown and repeated names are errors.
    template< class Tp >
    [[nodiscard]] std::expected< std::vector< Tp >, Error > parameter_values(
        std::initializer_list< std::pair< std::string_view, Tp > > named ) const
    {
        std::vector< Tp > out;
        out.reserve( nominal_.size() );
        for ( const double v : nominal_ )
        {
            out.push_back( Tp{ v } );
        }
        std::vector< bool > set( nominal_.size(), false );
        for ( const auto& [name, value] : named )
        {
            const auto k = parameter_index( name );
            if ( !k )
            {
                return std::unexpected{ Error{ .component = "dynamics.model",
                                               .message = std::format( "unknown parameter '{}'", name ) } };
            }
            if ( set[*k] )
            {
                return std::unexpected{ Error{ .component = "dynamics.model",
                                               .message = std::format( "parameter '{}' given twice", name ) } };
            }
            set[*k] = true;
            out[*k] = value;
        }
        return out;
    }

    // The Earth orientation table over the span (spec 0011), built whenever the description has earth_orientation,
    // for measurements in ITRF (spec 0015) as well as the terms; count 0: none.
    [[nodiscard]] time_frames::EarthOrientationTable earth_orientation() const noexcept
    {
        return earth_orientation_.view();
    }

    // Spec 0035 (2): the centre's axes of its fields about another body than the Earth (Itrf: none).
    [[nodiscard]] CenterOrientation center_axes() const noexcept
    {
        if ( !center_orientation_ )
        {
            return {};
        }
        if ( center_orientation_->iau )
        {
            return CenterOrientation{ .source = CenterAxes::Iau, .iau = center_orientation_->iau.get() };
        }
        return CenterOrientation{ .source = CenterAxes::Pck,
                                  .pck = center_orientation_->files->table(),
                                  .frame = center_orientation_->frame };
    }

    // The span the model covers: the description's, or the one resolved from the ephemerides; none for a model
    // without a span and without point pairs, which covers every epoch.
    [[nodiscard]] std::optional< SpanDescription > span() const noexcept
    {
        return bounded_ ? std::optional< SpanDescription >{ span_ } : std::nullopt;
    }

    [[nodiscard]] const ModelDescription& description() const noexcept { return description_; }

    [[nodiscard]] const time_frames::SpkKernels& kernels() const noexcept { return kernels_; }

private:
    friend std::expected< Model, Error > build( ModelDescription description, const BuildOptions& options );
    Model() = default;

    ModelDescription description_;
    time_frames::SpkKernels kernels_;
    std::vector< time_frames::ChainBlock > blocks_;
    std::vector< time_frames::ChainLink > links_;
    std::vector< time_frames::PointPair > pairs_;
    std::vector< ForceTerm > terms_;
    std::vector< double > nominal_;
    SpanDescription span_;
    bool bounded_{ true };
    std::vector< GravityField > fields_;          // spherical-harmonic fields, by term
    std::vector< GravityFieldView > field_views_; // views of fields_ (their buffers do not move with the Model)
    time_frames::EarthOrientation earth_orientation_;
    bool orientation_in_dynamics_{ false };               // a term needs the table (spherical_harmonics, drag)
    std::optional< BodyOrientation > center_orientation_; // spec 0035: the centre's axes, another body's fields'
    bool rotation_rate_{ false };                         // a term needs the Earth's angular velocity (drag)
    std::int32_t contact_term_{ -1 };    // the SRP term with occulters, whose contacts end steps (spec 0014)
    std::int32_t mass_parameter_{ -1 };  // spec 0027 (3): the model's mass parameter; -1: none
    bool thrust_{ false };               // spec 0027 (3): a thrust term
    std::int32_t tide_term_{ -1 };       // the solid-tides term (spec 0016)
    std::int32_t atmosphere_term_{ -1 }; // the drag term in NRLMSISE-00 (spec 0016)
    SpaceWeather space_weather_;         // its space weather over the span

    // The terms that change the evaluation: drag (the Earth's angular velocity), SRP with occulters (contacts end
    // steps), the solid tides (their state per evaluation).
    void mark_terms()
    {
        rotation_rate_ = std::ranges::any_of( terms_, []( const ForceTerm& t ) { return t.kind == ForceKind::Drag; } );
        for ( std::size_t i = 0; i < terms_.size(); ++i )
        {
            if ( terms_[i].kind == ForceKind::SolarRadiationPressure && terms_[i].srp.occulter_count > 0 )
            {
                contact_term_ = static_cast< std::int32_t >( i );
            }
            if ( terms_[i].mass >= 0 )
            {
                mass_parameter_ = terms_[i].mass; // spec 0026: every term with a mass names the same one
            }
            thrust_ = thrust_ || terms_[i].kind == ForceKind::Thrust;
            if ( terms_[i].kind == ForceKind::SolidTides )
            {
                tide_term_ = static_cast< std::int32_t >( i );
            }
            if ( terms_[i].kind == ForceKind::Drag && terms_[i].drag.atmosphere == AtmosphereKind::Nrlmsise00 )
            {
                atmosphere_term_ = static_cast< std::int32_t >( i );
            }
        }
    }
};

namespace detail::build_impl
{

inline std::unexpected< Error > fail( std::string path, std::string message )
{
    return std::unexpected{ Error{
        .component = "dynamics.model", .message = std::move( message ), .path = std::move( path ) } };
}

template< class T >
std::optional< std::size_t > find_name( const std::vector< T >& list, std::string_view name )
{
    for ( std::size_t k = 0; k < list.size(); ++k )
    {
        if ( list[k].name == name )
        {
            return k;
        }
    }
    return std::nullopt;
}

inline std::expected< void, Error > check_bodies( const std::vector< BodyDescription >& bodies )
{
    for ( std::size_t i = 0; i < bodies.size(); ++i )
    {
        const BodyDescription& b = bodies[i];
        const std::string at = std::format( "bodies[{}]", i );
        if ( b.name.empty() )
        {
            return fail( at + ".name", "empty name" );
        }
        if ( find_name( bodies, b.name ) != i )
        {
            return fail( at + ".name", std::format( "duplicate name '{}'", b.name ) );
        }
        for ( std::size_t k = 0; k < i; ++k )
        {
            if ( bodies[k].naif_id == b.naif_id )
            {
                return fail(
                    at + ".naif_id", std::format( "NAIF ID {} already used by '{}'", b.naif_id, bodies[k].name ) );
            }
        }
        const bool gm_valid = std::isfinite( b.gm ) && b.gm > 0.0; // NaN: no
        if ( !gm_valid )
        {
            return fail( at + ".gm", std::format( "gm must be positive and finite, got {} km^3/s^2", b.gm ) );
        }
        const bool radius_valid = std::isfinite( b.radius ) && b.radius >= 0.0;
        if ( !radius_valid )
        {
            return fail( at + ".radius", "radius must be non-negative and finite" );
        }
        if ( !std::isfinite( b.j2 ) )
        {
            return fail( at + ".j2", "j2 must be finite" );
        }
        const bool shape_valid =
            !b.shape || ( std::isfinite( b.shape->equatorial_radius ) && b.shape->equatorial_radius > 0.0 &&
                          b.shape->flattening >= 0.0 && b.shape->flattening < 1.0 );
        if ( !shape_valid )
        {
            return fail( at + ".shape", "need equatorial_radius > 0 and 0 <= flattening < 1" );
        }
    }
    return {};
}

inline std::expected< void, Error > check_parameters( const std::vector< ParameterDescription >& parameters )
{
    for ( std::size_t i = 0; i < parameters.size(); ++i )
    {
        const ParameterDescription& p = parameters[i];
        const std::string at = std::format( "parameters[{}]", i );
        if ( p.name.empty() )
        {
            return fail( at + ".name", "empty name" );
        }
        if ( find_name( parameters, p.name ) != i )
        {
            return fail( at + ".name", std::format( "duplicate name '{}'", p.name ) );
        }
        if ( !std::isfinite( p.value ) )
        {
            return fail( at + ".value", "value must be finite" );
        }
    }
    return {};
}

// The fields every force type has.
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct ForceFields
{
    ForceKind kind{ ForceKind::PointMass };
    std::string_view body{};
    std::string_view scale{};
    std::string_view mass_parameter{}; // spec 0026
    bool indirect_oblateness{ false };
    std::optional< AxesModel > model{}; // SphericalHarmonics: the field's axes (spec 0035)
};
// NOLINTEND(readability-redundant-member-init)

[[nodiscard]] inline ForceFields fields( const ForceDescription& f )
{
    return std::visit(
        []< class F >( const F& x )
        {
            ForceFields out{ .kind = kind_of< F >(), .body = x.body };
            if constexpr ( requires { x.scale; } )
            {
                out.scale = x.scale;
            }
            if constexpr ( requires { x.mass_parameter; } )
            {
                out.mass_parameter = x.mass_parameter;
            }
            if constexpr ( std::same_as< F, ThirdBody > )
            {
                out.indirect_oblateness = x.indirect_oblateness;
            }
            if constexpr ( std::same_as< F, SphericalHarmonics > )
            {
                out.model = x.model;
            }
            return out;
        },
        f );
}

// Spec 0035 section 3: a spherical_harmonics term in another body's axes than the Earth's ITRF.
[[nodiscard]] inline bool body_axes( const ForceFields& f ) noexcept
{
    return f.kind == ForceKind::SphericalHarmonics && f.model.value_or( AxesModel::Itrf ) != AxesModel::Itrf;
}

// The names of a force term resolved to indices.
struct ForceNames
{
    std::size_t body{ 0 };
    std::int32_t scale{ -1 };
    std::int32_t mass{ -1 }; // spec 0026: the mass parameter of a term with a mass
    std::array< std::int32_t, empirical_components > components{ -1, -1, -1 }; // Empirical: its parameters
    std::array< std::int32_t, empirical_components > cosines{ -1, -1, -1 };    // Empirical (13a): the cosines'
    std::array< std::int32_t, empirical_components > sines{ -1, -1, -1 };      // and the sines'
};

// All names of a description resolved to indices.
struct Names
{
    std::size_t center{ 0 };
    std::vector< ForceNames > forces{}; // NOLINT(readability-redundant-member-init)
};

[[nodiscard]] inline bool positive( double x ) noexcept
{
    return std::isfinite( x ) && x > 0.0; // NaN: no
}

// Spec 0014, "Drag": the values and the centre's shape.
inline std::expected< void, Error > check_drag( const Drag& drag, const BodyDescription& center, const std::string& at )
{
    if ( !center.shape )
    {
        return fail( at, std::format( "drag needs a shape for the centre '{}'", center.name ) );
    }
    if ( !positive( drag.area ) )
    {
        return fail( at + ".area", "area must be positive" );
    }
    if ( !positive( drag.mass ) )
    {
        return fail( at + ".mass", "mass must be positive" );
    }
    if ( !positive( drag.cd ) )
    {
        return fail( at + ".cd", "cd must be positive" );
    }
    if ( const auto* msis = std::get_if< Nrlmsise00Atmosphere >( &drag.atmosphere ) )
    {
        if ( msis->space_weather.empty() )
        {
            return fail( at + ".atmosphere.space_weather", "nrlmsise00 needs a space_weather file" );
        }
        return {};
    }
    const auto& atmosphere = std::get< ExponentialAtmosphere >( drag.atmosphere );
    if ( !std::isfinite( atmosphere.reference_height ) )
    {
        return fail( at + ".atmosphere.reference_height", "reference_height must be finite" );
    }
    if ( !positive( atmosphere.reference_density ) )
    {
        return fail( at + ".atmosphere.reference_density", "reference_density must be positive" );
    }
    if ( !positive( atmosphere.scale_height ) )
    {
        return fail( at + ".atmosphere.scale_height", "scale_height must be positive" );
    }
    return {};
}

// Spec 0014, "Solar radiation pressure": the source, the values and the occulters.
inline std::expected< void, Error > check_srp(
    const SolarRadiationPressure& srp, const ModelDescription& d, const BodyDescription& sun, const std::string& at )
{
    if ( sun.naif_id != 10 )
    {
        return fail(
            at + ".body", std::format( "solar_radiation_pressure needs the Sun (NAIF 10), got '{}'", sun.name ) );
    }
    if ( !positive( srp.area ) )
    {
        return fail( at + ".area", "area must be positive" );
    }
    if ( !positive( srp.mass ) )
    {
        return fail( at + ".mass", "mass must be positive" );
    }
    if ( !positive( srp.cr ) )
    {
        return fail( at + ".cr", "cr must be positive" );
    }
    if ( srp.occulters.size() > max_occulters )
    {
        return fail( at + ".occulters", std::format( "more than {} occulters", max_occulters ) );
    }
    if ( !srp.occulters.empty() && !sun.shape )
    {
        return fail( at + ".body", "occulters need a shape for the Sun (its radius)" );
    }
    for ( std::size_t k = 0; k < srp.occulters.size(); ++k )
    {
        const std::string where = std::format( "{}.occulters[{}]", at, k );
        const auto o = find_name( d.bodies, srp.occulters[k] );
        if ( !o )
        {
            return fail( where, std::format( "unknown body '{}'", srp.occulters[k] ) );
        }
        if ( std::ranges::find( srp.occulters, srp.occulters[k] ) !=
             srp.occulters.begin() + static_cast< std::ptrdiff_t >( k ) )
        {
            return fail( where, std::format( "occulter '{}' given twice", srp.occulters[k] ) );
        }
        if ( d.bodies[*o].name == sun.name )
        {
            return fail( where, "the Sun cannot occult itself" );
        }
        if ( !d.bodies[*o].shape )
        {
            return fail( where, std::format( "occulter '{}' needs a shape (its radius)", srp.occulters[k] ) );
        }
    }
    return {};
}

// Spec 0027 (1): the thrust's components (RTN or ICRF, not both) into names.components; its specific impulse and
// mass.
inline std::expected< void, Error > check_thrust(
    const Thrust& t, const ModelDescription& d, ForceNames& names, const std::string& at )
{
    const bool rtn = !t.radial.empty() || !t.along_track.empty() || !t.cross_track.empty();
    const bool icrf = !t.x.empty() || !t.y.empty() || !t.z.empty();
    if ( rtn == icrf )
    {
        return fail(
            at, rtn ? "thrust has components in RTN and in ICRF: one frame"
                    : "thrust needs components: radial, along_track and cross_track (RTN), or x, y and z (ICRF)" );
    }
    const std::array< std::pair< std::string_view, const std::string* >, 3 > components =
        rtn ? std::array< std::pair< std::string_view, const std::string* >, 3 >{ { { "radial", &t.radial },
                                                                                    { "along_track", &t.along_track },
                                                                                    { "cross_track",
                                                                                      &t.cross_track } } }
            : std::array< std::pair< std::string_view, const std::string* >, 3 >{
                  { { "x", &t.x }, { "y", &t.y }, { "z", &t.z } }
              };
    for ( std::size_t k = 0; k < components.size(); ++k )
    {
        const auto& [field, name] = components[k];
        if ( name->empty() )
        {
            continue;
        }
        const auto index = find_name( d.parameters, *name );
        if ( !index )
        {
            return fail( std::format( "{}.{}", at, field ), std::format( "unknown parameter '{}'", *name ) );
        }
        names.components[k] = static_cast< std::int32_t >( *index );
    }
    if ( !positive( t.specific_impulse ) )
    {
        return fail(
            at + ".specific_impulse", "thrust needs a positive specific_impulse (or a spacecraft's thruster)" );
    }
    if ( !positive( t.mass ) )
    {
        return fail( at + ".mass", "mass must be positive" );
    }
    return {};
}

// Spec 0014, "Empirical accelerations": the components' parameters, into names.components.
inline std::expected< void, Error > check_empirical(
    const Empirical& e, const ModelDescription& d, ForceNames& names, const std::string& at )
{
    struct Component
    {
        std::string_view field;
        const std::string* name;
        std::int32_t* index;
    };
    const std::array< Component, 3 * empirical_components > components{
        { { .field = "radial", .name = &e.radial, .index = names.components.data() },
          { .field = "along_track", .name = &e.along_track, .index = &names.components[1] },
          { .field = "cross_track", .name = &e.cross_track, .index = &names.components[2] },
          { .field = "radial_cos", .name = &e.radial_cos, .index = names.cosines.data() },
          { .field = "along_track_cos", .name = &e.along_track_cos, .index = &names.cosines[1] },
          { .field = "cross_track_cos", .name = &e.cross_track_cos, .index = &names.cosines[2] },
          { .field = "radial_sin", .name = &e.radial_sin, .index = names.sines.data() },
          { .field = "along_track_sin", .name = &e.along_track_sin, .index = &names.sines[1] },
          { .field = "cross_track_sin", .name = &e.cross_track_sin, .index = &names.sines[2] } }
    };
    bool any = false;
    for ( const Component& c : components )
    {
        if ( c.name->empty() )
        {
            continue;
        }
        const auto index = find_name( d.parameters, *c.name );
        if ( !index )
        {
            return fail( std::format( "{}.{}", at, c.field ), std::format( "unknown parameter '{}'", *c.name ) );
        }
        *c.index = static_cast< std::int32_t >( *index );
        any = true;
    }
    if ( !any )
    {
        return fail(
            at, "empirical needs at least one of radial, along_track and cross_track, or of their _cos and _sin" );
    }
    return {};
}

// Spec 0016: the tide-raising bodies (known, not the centre, with a gm, at most max_tide_bodies, each once); one
// solid_tides term per model; without a field on the centre, the centre's radius.
inline std::expected< void, Error > check_tides(
    const SolidTides& tides, const ModelDescription& d, std::size_t i, const BodyDescription& center,
    const std::string& at )
{
    if ( tides.bodies.empty() || tides.bodies.size() > max_tide_bodies )
    {
        return fail( at + ".bodies", std::format( "solid_tides needs 1 to {} tide-raising bodies", max_tide_bodies ) );
    }
    for ( std::size_t k = 0; k < tides.bodies.size(); ++k )
    {
        const std::string where = std::format( "{}.bodies[{}]", at, k );
        const auto b = find_name( d.bodies, tides.bodies[k] );
        if ( !b )
        {
            return fail( where, std::format( "unknown body '{}'", tides.bodies[k] ) );
        }
        if ( d.bodies[*b].name == center.name )
        {
            return fail( where, "the centre raises no tide on itself" );
        }
        if ( !positive( d.bodies[*b].gm ) )
        {
            return fail( where, std::format( "'{}' needs a gm", tides.bodies[k] ) );
        }
        if ( std::count( tides.bodies.begin(), tides.bodies.end(), tides.bodies[k] ) > 1 )
        {
            return fail( where, std::format( "'{}' listed twice", tides.bodies[k] ) );
        }
    }
    for ( std::size_t j = 0; j < i; ++j )
    {
        if ( std::holds_alternative< SolidTides >( d.dynamics.forces[j] ) )
        {
            return fail( at, std::format( "a second solid_tides term (the first is dynamics.forces[{}])", j ) );
        }
    }
    const bool field = std::ranges::any_of(
        d.dynamics.forces,
        []( const ForceDescription& f ) { return std::holds_alternative< SphericalHarmonics >( f ); } );
    if ( !field && !positive( center.radius ) )
    {
        return fail( at, std::format( "the centre '{}' needs a radius (no spherical_harmonics field)", center.name ) );
    }
    return {};
}

// A body of a three-body term: known, not the centre (the barycentre) and not `other`.
inline std::expected< void, Error > check_circle_body(
    const ModelDescription& d, const std::string& name, const std::string& other, const BodyDescription& center,
    const std::string& at )
{
    if ( !find_name( d.bodies, name ) )
    {
        return fail( at, std::format( "unknown body '{}'", name ) );
    }
    if ( name == center.name )
    {
        return fail( at, std::format( "'{}' is the centre, the bodies' barycentre", name ) );
    }
    if ( name == other )
    {
        return fail( at, std::format( "'{}' named twice", name ) );
    }
    return {};
}

// Spec 0032 (1), (3): a three-body term's secondary, distance and, in the bicircular model, the Sun's circle.
template< class F >
inline std::expected< void, Error > check_circles(
    const ModelDescription& d, const F& t, const BodyDescription& center, const std::string& at )
{
    if ( auto ok = check_circle_body( d, t.secondary, t.body, center, at + ".secondary" ); !ok )
    {
        return ok;
    }
    if ( !positive( t.distance ) )
    {
        return fail( at + ".distance", "distance must be positive" );
    }
    if constexpr ( std::same_as< F, Bicircular > )
    {
        if ( t.sun == t.secondary )
        {
            return fail( at + ".sun", std::format( "'{}' named twice", t.sun ) );
        }
        if ( auto ok = check_circle_body( d, t.sun, t.body, center, at + ".sun" ); !ok )
        {
            return ok;
        }
        if ( !positive( t.sun_distance ) || t.sun_distance <= t.distance )
        {
            return fail( at + ".sun_distance", "sun_distance must be greater than distance" );
        }
        if ( !std::isfinite( t.sun_angle ) )
        {
            return fail( at + ".sun_angle", "sun_angle must be finite" );
        }
    }
    return {};
}

// Spec 0032 section 11.2: a dynamics with a three-body term has it as its whole gravity, about a barycentre (NAIF 0 to
// 9, the two bodies'), with thrust alone beside it.
inline std::expected< void, Error > check_three_body_dynamics(
    const ModelDescription& d, const BodyDescription& center )
{
    const auto& forces = d.dynamics.forces;
    const auto first =
        std::ranges::find_if( forces, []( const ForceDescription& f ) { return three_body( force_kind( f ) ); } );
    if ( first == forces.end() )
    {
        return {};
    }
    const auto i = static_cast< std::size_t >( first - forces.begin() );
    const char* name = force_name( force_kind( *first ) );
    if ( center.naif_id < 0 || center.naif_id > 9 )
    {
        return fail(
            "dynamics.center",
            std::format(
                "the {} term (dynamics.forces[{}]) needs the two bodies' barycentre (NAIF 0 to 9) as "
                "the centre; '{}' is NAIF {}",
                name, i, center.name, center.naif_id ) );
    }
    for ( std::size_t j = 0; j < forces.size(); ++j )
    {
        const ForceKind other = force_kind( forces[j] );
        if ( j != i && other != ForceKind::Thrust )
        {
            return fail(
                std::format( "dynamics.forces[{}]", j ),
                std::format(
                    "{} beside the {} term (dynamics.forces[{}]), which is the dynamics' whole gravity: only thrust "
                    "may join it",
                    force_name( other ), name, i ) );
        }
    }
    const std::string at = std::format( "dynamics.forces[{}]", i );
    return std::visit(
        [&]< class F >( const F& t ) -> std::expected< void, Error >
        {
            if constexpr ( std::same_as< F, CircularThreeBody > || std::same_as< F, Bicircular > )
            {
                if ( t.body == center.name )
                {
                    return fail( at + ".body", std::format( "'{}' is the centre, the bodies' barycentre", t.body ) );
                }
                return check_circles( d, t, center, at );
            }
            return {};
        },
        *first );
}

// The values of the force types that have them (drag, SRP, solid tides, spherical harmonics).
inline std::expected< void, Error > check_values(
    const ModelDescription& d, std::size_t i, const BodyDescription& center, const BodyDescription& body,
    const std::string& at )
{
    if ( const auto* drag = std::get_if< Drag >( &d.dynamics.forces[i] ) )
    {
        return check_drag( *drag, center, at );
    }
    if ( const auto* srp = std::get_if< SolarRadiationPressure >( &d.dynamics.forces[i] ) )
    {
        return check_srp( *srp, d, body, at );
    }
    if ( const auto* tides = std::get_if< SolidTides >( &d.dynamics.forces[i] ) )
    {
        return check_tides( *tides, d, i, center, at );
    }
    if ( const auto* sh = std::get_if< SphericalHarmonics >( &d.dynamics.forces[i] ) )
    {
        if ( sh->degree < 2 || std::cmp_greater( sh->degree, max_field_degree ) || sh->order < 0 ||
             sh->order > sh->degree )
        {
            return fail(
                at, std::format(
                        "degree {} and order {}: need 2 <= degree <= {}, 0 <= order <= degree", sh->degree, sh->order,
                        max_field_degree ) );
        }
    }
    return {};
}

// Spec 0026: a model names at most one parameter as the spacecraft's mass, on every term with a mass or on none, and
// those terms' masses agree (one spacecraft).
inline std::expected< void, Error > check_mass_parameter( const ModelDescription& d, const Names& names )
{
    std::int32_t mass = -1;
    double reference = 0.0;
    std::size_t with = 0;
    std::size_t terms = 0;
    for ( std::size_t i = 0; i < d.dynamics.forces.size(); ++i )
    {
        const std::string at = std::format( "dynamics.forces[{}]", i );
        const auto own = std::visit(
            []< class F >( const F& f ) -> double
            {
                if constexpr (
                    std::same_as< F, Drag > || std::same_as< F, SolarRadiationPressure > || std::same_as< F, Thrust > )
                {
                    return f.mass;
                }
                return 0.0;
            },
            d.dynamics.forces[i] );
        const std::int32_t named = names.forces[i].mass;
        if ( own == 0.0 )
        {
            continue;
        }
        ++terms;
        if ( named < 0 )
        {
            continue;
        }
        ++with;
        if ( mass >= 0 && named != mass )
        {
            return fail( at + ".mass_parameter", "one spacecraft has one mass: every term names the same parameter" );
        }
        if ( reference != 0.0 && own != reference )
        {
            return fail(
                at + ".mass", std::format( "{} kg, another term {} kg: one spacecraft has one mass", own, reference ) );
        }
        mass = named;
        reference = own;
    }
    if ( with != 0 && with != terms )
    {
        return fail( "dynamics.forces", "a mass_parameter on every drag and radiation pressure term, or on none" );
    }
    return {};
}

// The components of an empirical or a thrust term, into names.components.
inline std::expected< void, Error > check_components(
    const ModelDescription& d, std::size_t i, ForceNames& names, const std::string& at )
{
    if ( const auto* empirical = std::get_if< Empirical >( &d.dynamics.forces[i] ) )
    {
        return check_empirical( *empirical, d, names, at );
    }
    if ( const auto* thrust = std::get_if< Thrust >( &d.dynamics.forces[i] ) )
    {
        return check_thrust( *thrust, d, names, at );
    }
    return {};
}

// Spec 0035 section 3: a field about another body turns with its model's axes (pa and me the Moon's), the Earth's with
// ITRF, as drag and the solid tides do, from the model's earth_orientation.
inline std::expected< void, Error > check_center_axes(
    const ModelDescription& d, const ForceFields& f, const BodyDescription& center, const std::string& at )
{
    const AxesModel model = f.model.value_or( AxesModel::Itrf );
    const bool body_field = body_axes( f );
    const bool on_earth = ( f.kind == ForceKind::SphericalHarmonics && !body_field ) || f.kind == ForceKind::Drag ||
                          f.kind == ForceKind::SolidTides;
    if ( on_earth && center.naif_id != 399 )
    {
        return fail(
            at + ".body", f.kind == ForceKind::SphericalHarmonics
                              ? std::format(
                                    "spherical_harmonics about '{}' needs the field's axes, model pa, me or iau (itrf, "
                                    "the default, is the Earth's)",
                                    center.name )
                              : std::format( "{} needs the Earth (NAIF 399) as the centre", force_name( f.kind ) ) );
    }
    if ( body_field && model != AxesModel::Iau && center.naif_id != 301 )
    {
        return fail(
            at + ".model",
            std::format( "pa and me are the Moon's axes; the centre '{}' is NAIF {}", center.name, center.naif_id ) );
    }
    if ( on_earth && !d.earth_orientation )
    {
        return fail( at, std::format( "{} needs the model's earth_orientation", force_name( f.kind ) ) );
    }
    return {};
}

// The checks of one force term that need only the description.
inline std::expected< ForceNames, Error > check_force(
    const ModelDescription& d, std::size_t i, const BodyDescription& center )
{
    const ForceFields f = fields( d.dynamics.forces[i] );
    const std::string at = std::format( "dynamics.forces[{}]", i );
    const auto body = find_name( d.bodies, f.body );
    if ( !body )
    {
        return fail( at + ".body", std::format( "unknown body '{}'", f.body ) );
    }
    ForceNames names{ .body = *body };
    if ( !f.scale.empty() )
    {
        const auto scale = find_name( d.parameters, f.scale );
        if ( !scale )
        {
            return fail( at + ".scale", std::format( "unknown parameter '{}'", f.scale ) );
        }
        names.scale = static_cast< std::int32_t >( *scale );
    }
    if ( !f.mass_parameter.empty() )
    {
        const auto mass = find_name( d.parameters, f.mass_parameter );
        if ( !mass )
        {
            return fail( at + ".mass_parameter", std::format( "unknown parameter '{}'", f.mass_parameter ) );
        }
        names.mass = static_cast< std::int32_t >( *mass );
    }
    if ( three_body( f.kind ) )
    {
        return names; // check_three_body_dynamics()
    }
    const bool on_center = d.bodies[*body].name == center.name;
    if ( f.kind == ForceKind::ThirdBody && on_center )
    {
        return fail( at + ".body", std::format( "third_body '{}' is the centre", f.body ) );
    }
    const bool anywhere = f.kind == ForceKind::ThirdBody || f.kind == ForceKind::SolarRadiationPressure;
    if ( !anywhere && !on_center )
    {
        return fail(
            at + ".body",
            std::format( "{} body '{}' is not the centre '{}'", force_name( f.kind ), f.body, center.name ) );
    }
    const bool needs_radius = f.kind == ForceKind::ZonalJ2 || f.indirect_oblateness;
    if ( needs_radius && center.radius <= 0.0 )
    {
        return fail( at, std::format( "the centre '{}' needs a radius", center.name ) );
    }
    if ( auto ok = check_center_axes( d, f, center, at ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( auto ok = check_values( d, i, center, d.bodies[*body], at ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( auto ok = check_components( d, i, names, at ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    return names;
}

// The second of two terms that both hold the centre's oblateness, which the dynamics would count twice: zonal_j2, and a
// field of harmonics from its second degree on (spec 0042 section 4.13 (2)). Its index; none: no such pair.
[[nodiscard]] inline std::optional< std::size_t > second_oblateness( std::span< const ForceDescription > forces )
{
    std::optional< std::size_t > zonal;
    std::optional< std::size_t > field;
    for ( std::size_t i = 0; i < forces.size(); ++i )
    {
        if ( std::holds_alternative< ZonalJ2 >( forces[i] ) && !zonal )
        {
            zonal = i;
        }
        if ( std::holds_alternative< SphericalHarmonics >( forces[i] ) && !field )
        {
            field = i;
        }
    }
    return zonal && field ? std::optional{ std::max( *zonal, *field ) } : std::nullopt;
}

inline constexpr std::string_view oblateness_twice =
    "zonal_j2 beside spherical_harmonics: the field's second degree holds the oblateness already, and the two count it "
    "twice; leave zonal_j2 out";

// Validates the description and resolves its names (build steps 1 and 3).
inline std::expected< Names, Error > check( const ModelDescription& d )
{
    if ( auto ok = check_bodies( d.bodies ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( auto ok = check_parameters( d.parameters ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    const auto center = find_name( d.bodies, d.dynamics.center );
    if ( !center )
    {
        return fail( "dynamics.center", std::format( "unknown body '{}'", d.dynamics.center ) );
    }
    if ( d.dynamics.span && d.dynamics.span->end <= d.dynamics.span->start )
    {
        return fail(
            "dynamics.span",
            std::format( "start {} is not before end {}", d.dynamics.span->start, d.dynamics.span->end ) );
    }
    if ( d.dynamics.forces.empty() )
    {
        return fail( "dynamics.forces", "no force terms" );
    }
    if ( auto ok = check_three_body_dynamics( d, d.bodies[*center] ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( const auto second = second_oblateness( d.dynamics.forces ) )
    {
        return fail( std::format( "dynamics.forces[{}]", *second ), std::string{ oblateness_twice } );
    }
    Names names{ .center = *center };
    bool srp = false;
    for ( std::size_t i = 0; i < d.dynamics.forces.size(); ++i )
    {
        if ( std::holds_alternative< SolarRadiationPressure >( d.dynamics.forces[i] ) )
        {
            if ( srp )
            {
                return fail( std::format( "dynamics.forces[{}]", i ), "at most one solar_radiation_pressure term" );
            }
            srp = true;
        }
        const auto force = check_force( d, i, d.bodies[*center] );
        if ( !force )
        {
            return std::unexpected{ force.error() };
        }
        names.forces.push_back( *force );
    }
    if ( auto ok = check_mass_parameter( d, names ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    return names;
}

using Interval = std::pair< double, double >;

// The common part of two sorted lists of disjoint intervals; only intervals of positive length.
[[nodiscard]] inline std::vector< Interval > intersect(
    const std::vector< Interval >& a, const std::vector< Interval >& b )
{
    std::vector< Interval > out;
    std::size_t i = 0;
    std::size_t j = 0;
    while ( i < a.size() && j < b.size() )
    {
        const double lo = std::max( a[i].first, b[j].first );
        const double hi = std::min( a[i].second, b[j].second );
        if ( lo < hi )
        {
            out.emplace_back( lo, hi );
        }
        if ( a[i].second < b[j].second )
        {
            ++i;
        }
        else
        {
            ++j;
        }
    }
    return out;
}

// The epoch whose ET (spk_et) is et, exactly: SPK boundaries are doubles, and the span check compares spk_et.
[[nodiscard]] inline std::expected< time_frames::Epoch< time_frames::TimeScale::TDB >, Error > epoch_at_et( double et )
{
    const auto e = time_frames::epoch_from_spk_time( et );
    if ( !e || time_frames::spk_et( *e, 0.0 ) != et )
    {
        return fail( "dynamics.span", std::format( "ET {} s has no exact epoch", et ) );
    }
    return *e;
}

// The pairs the terms need (third bodies; the Sun and the occulters of SRP), without repeats: the target's NAIF ID
// and body index, and the path of its first use (for messages).
// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit them
struct PairNeed
{
    std::int32_t target{ 0 };
    std::size_t body{ 0 };
    std::string path{};
};
// NOLINTEND(readability-redundant-member-init)

// Build step 4 without a span: the intersection of the pairs' coverages, which must be one interval.
[[nodiscard]] inline std::expected< std::optional< SpanDescription >, Error > coverage_span(
    const ModelDescription& d, const std::vector< PairNeed >& needs, const BodyDescription& center,
    std::span< const time_frames::SpkSegment > table )
{
    if ( needs.empty() )
    {
        return std::nullopt;
    }
    std::vector< Interval > common;
    std::string bodies;
    for ( std::size_t k = 0; k < needs.size(); ++k )
    {
        const std::vector< Interval > c = time_frames::pair_coverage( table, needs[k].target, center.naif_id );
        common = k == 0 ? c : intersect( common, c );
        bodies += std::format( "{}'{}'", k == 0 ? "" : ", ", d.bodies[needs[k].body].name );
    }
    if ( common.empty() )
    {
        return fail(
            "dynamics.span",
            std::format(
                "no span given, and the ephemerides have no common coverage of {} w.r.t. '{}'", bodies, center.name ) );
    }
    if ( common.size() > 1 )
    {
        return fail(
            "dynamics.span", std::format(
                                 "no span given, and the ephemerides cover {} w.r.t. '{}' in {} separate intervals; "
                                 "give a span",
                                 bodies, center.name, common.size() ) );
    }
    const auto start = epoch_at_et( common.front().first );
    const auto end = epoch_at_et( common.front().second );
    if ( !start || !end )
    {
        return std::unexpected{ start ? end.error() : start.error() };
    }
    return SpanDescription{ .start = *start, .end = *end };
}

// The bodies one force term needs as point pairs, with the paths of their entries: a third body's or the SRP
// source's body, the SRP occulters, the tide-raising bodies.
[[nodiscard]] inline std::vector< std::pair< std::size_t, std::string > > force_bodies(
    const ModelDescription& d, const Names& names, std::size_t i )
{
    std::vector< std::pair< std::size_t, std::string > > out;
    const std::string at = std::format( "dynamics.forces[{}]", i );
    const ForceKind kind = force_kind( d.dynamics.forces[i] );
    if ( kind == ForceKind::ThirdBody || kind == ForceKind::SolarRadiationPressure )
    {
        out.emplace_back( names.forces[i].body, at + ".body" );
    }
    const auto add_list = [&]( const std::vector< std::string >& list, const char* key )
    {
        for ( std::size_t k = 0; k < list.size(); ++k )
        {
            // check() found every name.
            out.emplace_back( find_name( d.bodies, list[k] ).value_or( 0 ), std::format( "{}.{}[{}]", at, key, k ) );
        }
    };
    if ( const auto* srp = std::get_if< SolarRadiationPressure >( &d.dynamics.forces[i] ) )
    {
        add_list( srp->occulters, "occulters" );
    }
    if ( const auto* tides = std::get_if< SolidTides >( &d.dynamics.forces[i] ) )
    {
        add_list( tides->bodies, "bodies" );
    }
    return out;
}

// The point pairs the terms need, in order of first use; at most max_point_pairs.
[[nodiscard]] inline std::expected< std::vector< PairNeed >, Error > pair_needs(
    const ModelDescription& d, const Names& names )
{
    std::vector< PairNeed > needs;
    const BodyDescription& center = d.bodies[names.center];
    const auto add = [&]( std::size_t body, std::string path ) -> std::expected< void, Error >
    {
        const std::int32_t target = d.bodies[body].naif_id;
        if ( target == center.naif_id ||
             std::ranges::any_of( needs, [&]( const PairNeed& n ) { return n.target == target; } ) )
        {
            return {};
        }
        if ( needs.size() == max_point_pairs )
        {
            return fail( std::move( path ), std::format( "more than {} point pairs", max_point_pairs ) );
        }
        needs.push_back( { .target = target, .body = body, .path = std::move( path ) } );
        return {};
    };
    for ( std::size_t i = 0; i < d.dynamics.forces.size(); ++i )
    {
        for ( auto& [body, path] : force_bodies( d, names, i ) )
        {
            if ( auto ok = add( body, std::move( path ) ); !ok )
            {
                return std::unexpected{ ok.error() };
            }
        }
    }
    return needs;
}

// The index of the pair of a body (-1: the centre).
[[nodiscard]] inline std::int32_t pair_index( const std::vector< PairNeed >& needs, std::int32_t naif_id )
{
    for ( std::size_t j = 0; j < needs.size(); ++j )
    {
        if ( needs[j].target == naif_id )
        {
            return static_cast< std::int32_t >( j );
        }
    }
    return -1;
}

// A drag term's data: c_D A / m, the density model and the centre's shape (check() requires one).
[[nodiscard]] inline DragData drag_data( const Drag& drag, const BodyDescription& center )
{
    const ShapeDescription shape = center.shape.value_or( ShapeDescription{} );
    DragData out{ .ballistic = drag.cd * drag.area / drag.mass,
                  .shape = { .equatorial_radius = shape.equatorial_radius, .flattening = shape.flattening } };
    if ( const auto* exponential = std::get_if< ExponentialAtmosphere >( &drag.atmosphere ) )
    {
        out.density = { .reference_height = exponential->reference_height,
                        .reference_density = exponential->reference_density,
                        .scale_height = exponential->scale_height };
    }
    else
    {
        out.atmosphere = AtmosphereKind::Nrlmsise00;
        out.daily_ap = std::get< Nrlmsise00Atmosphere >( drag.atmosphere ).daily_ap;
    }
    return out;
}

// Spec 0014 (7)-(10): an SRP term's c_R A / m, the Sun and the occulters as point pairs.
[[nodiscard]] inline SrpData srp_data(
    const SolarRadiationPressure& srp, const ModelDescription& d, const BodyDescription& body,
    const std::vector< PairNeed >& needs )
{
    SrpData out{ .ballistic = srp.cr * srp.area / srp.mass,
                 .source_radius = body.shape ? body.shape->equatorial_radius : 0.0,
                 .source = pair_index( needs, body.naif_id ),
                 .occulter_count = static_cast< std::int32_t >( srp.occulters.size() ) };
    for ( std::size_t k = 0; k < srp.occulters.size(); ++k )
    {
        const BodyDescription& o = d.bodies[find_name( d.bodies, srp.occulters[k] ).value_or( 0 )];
        out.occulters[k] =
            Occulter{ .pair = pair_index( needs, o.naif_id ), .radius = o.shape ? o.shape->equatorial_radius : 0.0 };
    }
    return out;
}

// Spec 0032 (1), (3): a three-body term's circles from the bodies' gm (check() found every name).
inline void term_three_body(
    const ModelDescription& d, const ForceDescription& f, const BodyDescription& primary, ForceTerm& term )
{
    const auto gm = [&]( const std::string& name ) { return d.bodies[find_name( d.bodies, name ).value_or( 0 )].gm; };
    if ( const auto* t = std::get_if< CircularThreeBody >( &f ) )
    {
        term.three_body = circular_bodies( primary.gm, gm( t->secondary ), t->distance );
        term.three_body_epoch = t->epoch;
    }
    if ( const auto* t = std::get_if< Bicircular >( &f ) )
    {
        term.three_body = bicircular_bodies(
            primary.gm, gm( t->secondary ), t->distance, gm( t->sun ), t->sun_distance, t->sun_angle );
        term.three_body_epoch = t->epoch;
    }
}

// Build step 5: the term records in description order.
[[nodiscard]] inline std::vector< ForceTerm > terms(
    const ModelDescription& d, const Names& names, const std::vector< PairNeed >& needs )
{
    const BodyDescription& center = d.bodies[names.center];
    std::vector< ForceTerm > out;
    out.reserve( d.dynamics.forces.size() );
    const EarthField field{ .mu = center.gm, .radius = center.radius, .j2 = center.j2 };
    std::int32_t gravity = 0;
    for ( std::size_t i = 0; i < d.dynamics.forces.size(); ++i )
    {
        const ForceFields f = fields( d.dynamics.forces[i] );
        const BodyDescription& body = d.bodies[names.forces[i].body];
        ForceTerm term{ .field = field,
                        .scale = names.forces[i].scale,
                        .mass = names.forces[i].mass,
                        .kind = f.kind,
                        .indirect_oblateness = f.indirect_oblateness };
        if ( f.kind == ForceKind::SphericalHarmonics )
        {
            term.gravity = gravity++;
        }
        if ( const auto* drag = std::get_if< Drag >( &d.dynamics.forces[i] ) )
        {
            term.drag = drag_data( *drag, center );
            term.reference_mass = drag->mass;
        }
        if ( const auto* srp = std::get_if< SolarRadiationPressure >( &d.dynamics.forces[i] ) )
        {
            term.reference_mass = srp->mass;
            term.srp = srp_data( *srp, d, body, needs );
        }
        if ( f.kind == ForceKind::ThirdBody )
        {
            term.mu = body.gm;
            term.pair = pair_index( needs, body.naif_id );
        }
        if ( const auto* tides = std::get_if< SolidTides >( &d.dynamics.forces[i] ) )
        {
            // The field's GM, radius and tide system: tide_field() after the fields are loaded.
            term.tides = TideData{ .gm = center.gm,
                                   .radius = center.radius,
                                   .body_count = static_cast< std::int32_t >( tides->bodies.size() ),
                                   .frequency_dependence = tides->frequency_dependence,
                                   .pole_tide = tides->pole_tide };
            for ( std::size_t k = 0; k < tides->bodies.size(); ++k )
            {
                const BodyDescription& b = d.bodies[find_name( d.bodies, tides->bodies[k] ).value_or( 0 )];
                term.tides.pairs[k] = pair_index( needs, b.naif_id );
                term.tides.mu[k] = b.gm; // divided by the field's GM in tide_field()
            }
        }
        term_three_body( d, d.dynamics.forces[i], body, term );
        if ( const auto* thrust = std::get_if< Thrust >( &d.dynamics.forces[i] ) )
        {
            term.reference_mass = thrust->mass;
            term.thrust = ThrustData{ .parameters = names.forces[i].components,
                                      .specific_impulse = thrust->specific_impulse,
                                      .inertial = !thrust->x.empty() || !thrust->y.empty() || !thrust->z.empty() };
        }
        term.empirical.parameters = names.forces[i].components;
        term.empirical.cosine = names.forces[i].cosines;
        term.empirical.sine = names.forces[i].sines;
        out.push_back( term );
    }
    return out;
}

[[nodiscard]] inline std::filesystem::path resolve( const std::filesystem::path& file, const BuildOptions& options )
{
    return file.is_relative() && !options.base_directory.empty() ? options.base_directory / file : file;
}

// The terms that need the Earth orientation table (spec 0011): the Earth's spherical_harmonics, drag and solid_tides.
[[nodiscard]] inline bool needs_orientation( const ModelDescription& d )
{
    return std::ranges::any_of(
        d.dynamics.forces,
        []( const ForceDescription& f )
        {
            const ForceKind k = force_kind( f );
            return ( k == ForceKind::SphericalHarmonics && !body_axes( fields( f ) ) ) || k == ForceKind::Drag ||
                   k == ForceKind::SolidTides;
        } );
}

// Spec 0035 section 3: the centre's axes for its fields about another body than the Earth (the constants merged, a
// later kernel's value in place of an earlier one's; the orientation files for pa and me, which must cover the span at
// both ends), or none without such a field.
[[nodiscard]] std::expected< std::optional< BodyOrientation >, Error > load_center_axes(
    const ModelDescription& d, const BuildOptions& options, const SpanDescription& span, bool bounded );

// Spec 0016, "The field it applies to": the tide term's GM, radius and Step 3 from the centre's spherical-harmonic
// field (the first), else the centre's gm and radius, tide-free; then mu_j = GM_j / GM_f.
inline std::expected< void, Error > tide_field(
    const std::vector< GravityField >& fields, std::vector< ForceTerm >& terms )
{
    for ( std::size_t i = 0; i < terms.size(); ++i )
    {
        if ( terms[i].kind != ForceKind::SolidTides )
        {
            continue;
        }
        TideData& t = terms[i].tides;
        if ( !fields.empty() )
        {
            const GravityField& f = fields.front();
            if ( f.tide_system != "tide_free" && f.tide_system != "zero_tide" )
            {
                return fail(
                    std::format( "dynamics.forces[{}]", i ),
                    std::format(
                        "solid_tides needs the field's tide system, tide_free or zero_tide; '{}' declares '{}'", f.name,
                        f.tide_system ) );
            }
            t.gm = f.gm;
            t.radius = f.radius;
            t.zero_tide = f.tide_system == "zero_tide";
        }
        for ( std::int32_t k = 0; k < t.body_count; ++k )
        {
            t.mu[static_cast< std::size_t >( k )] /= t.gm;
        }
    }
    return {};
}

// The Earth orientation table over the span, when the description has earth_orientation (check() has made sure that
// it has when a term needs it); measurements in ITRF use it too (spec 0015).
[[nodiscard]] inline std::expected< void, Error > load_orientation(
    const ModelDescription& d, const BuildOptions& options, const SpanDescription& span,
    time_frames::EarthOrientation& orientation )
{
    if ( !d.earth_orientation )
    {
        return {};
    }
    const EarthOrientationDescription& eo = *d.earth_orientation;
    if ( eo.precession_nutation.size() != 3 )
    {
        return fail( "earth_orientation.precession_nutation", "needs the three IERS tables 5.2a, 5.2b, 5.2d" );
    }
    const auto series = time_frames::read_cip_series(
        resolve( eo.precession_nutation[0], options ), resolve( eo.precession_nutation[1], options ),
        resolve( eo.precession_nutation[2], options ) );
    if ( !series )
    {
        return fail( "earth_orientation.precession_nutation", series.error().message );
    }
    const auto eop = time_frames::read_finals2000a( resolve( eo.eop, options ) );
    if ( !eop )
    {
        return fail( "earth_orientation.eop", eop.error().message );
    }
    auto table = time_frames::build_earth_orientation(
        *series, *eop, time_frames::LeapSecondTable::iers(), span.start, span.end );
    if ( !table && !d.dynamics.span )
    {
        return fail(
            "dynamics.span", std::format(
                                 "needed with an earth_orientation, which is read for the span alone: without one for "
                                 "the ephemerides', {} to {} ({})",
                                 span.start, span.end, table.error().message ) );
    }
    if ( !table )
    {
        return fail( "earth_orientation", table.error().message );
    }
    orientation = std::move( *table );
    return {};
}

// Build step for NRLMSISE-00 (spec 0016, "Space weather"): the file's rows over the span, from four days before its
// start (the 57 hours of 3-hour ap, and a day for UT1 - TDB) to a day after its end. One NRLMSISE-00 term per model.
[[nodiscard]] inline std::expected< void, Error > load_space_weather(
    const ModelDescription& d, const BuildOptions& options, const SpanDescription& span, bool bounded,
    SpaceWeather& out )
{
    bool found = false;
    for ( std::size_t i = 0; i < d.dynamics.forces.size(); ++i )
    {
        const auto* drag = std::get_if< Drag >( &d.dynamics.forces[i] );
        const auto* msis = drag != nullptr ? std::get_if< Nrlmsise00Atmosphere >( &drag->atmosphere ) : nullptr;
        if ( msis == nullptr )
        {
            continue;
        }
        const std::string at = std::format( "dynamics.forces[{}].atmosphere", i );
        if ( found )
        {
            return fail( at, "one nrlmsise00 atmosphere per model" );
        }
        found = true;
        if ( !bounded )
        {
            return fail( at, "nrlmsise00 needs the model's span" );
        }
        const auto sw = read_space_weather( resolve( msis->space_weather, options ) );
        if ( !sw )
        {
            return fail( at + ".space_weather", sw.error().message );
        }
        const auto day = []( const time_frames::Epoch< time_frames::TimeScale::TDB >& t )
        { return static_cast< std::int64_t >( std::floor( t.offset().split().whole / 86400.0 ) ); };
        auto cut = space_weather_within( *sw, day( span.start ) - space_weather_days_before - 1, day( span.end ) + 1 );
        if ( !cut )
        {
            return fail( at + ".space_weather", cut.error().message );
        }
        out = std::move( *cut );
    }
    return {};
}

// Build step for spherical_harmonics (spec 0012): the fields truncated, held at their epochs or with their yearly rates
// followed from the span's start.
[[nodiscard]] inline std::expected< void, Error > load_fields(
    const ModelDescription& d, const BuildOptions& options, const SpanDescription& span,
    std::vector< GravityField >& fields )
{
    for ( std::size_t i = 0; i < d.dynamics.forces.size(); ++i )
    {
        const auto* sh = std::get_if< SphericalHarmonics >( &d.dynamics.forces[i] );
        if ( sh == nullptr )
        {
            continue;
        }
        const std::string at = std::format( "dynamics.forces[{}]", i );
        const auto file =
            read_field( resolve( sh->field, options ), static_cast< std::size_t >( std::max( sh->degree, 2 ) ) );
        if ( !file )
        {
            return fail( at + ".field", file.error().message );
        }
        const auto degree = static_cast< std::size_t >( sh->degree );
        const auto order = static_cast< std::size_t >( sh->order );
        auto field = sh->epoch ? build_gravity_field( *file, degree, order, sh->epoch->offset().to_seconds() / 86400.0 )
                               : build_gravity_field_in_time( *file, degree, order, span.start );
        if ( !field )
        {
            return fail( at, field.error().message );
        }
        fields.push_back( std::move( *field ) );
    }
    return {};
}

// Spec 0027 (increment 2): a thrust term's specific impulse from the spacecraft's thruster it names, which the
// normal form keeps in the term; without a spacecraft the term gives its own.
inline std::expected< void, Error > spacecraft_thruster(
    Thrust& f, const std::optional< SpacecraftDescription >& spacecraft, const std::string& at )
{
    if ( !spacecraft )
    {
        if ( !f.thruster.empty() )
        {
            return fail(
                at + ".thruster", std::format( "thruster '{}': the model has no spacecraft to have it", f.thruster ) );
        }
        return {};
    }
    if ( f.specific_impulse != 0.0 )
    {
        return fail(
            at + ".specific_impulse", "thrust gives a specific_impulse beside the spacecraft: name its thruster" );
    }
    const auto found = std::ranges::find( spacecraft->thrusters, f.thruster, &ThrusterDescription::name );
    if ( found == spacecraft->thrusters.end() )
    {
        return fail(
            at + ".thruster", f.thruster.empty() ? std::string{ "thrust needs a thruster of the spacecraft" }
                                                 : std::format( "the spacecraft has no thruster '{}'", f.thruster ) );
    }
    f.specific_impulse = found->specific_impulse;
    f.thruster.clear();
    return {};
}

// Spec 0027 (increment 2): the spacecraft's thrusters, each named once, with a positive thrust and specific impulse.
inline std::expected< void, Error > check_thrusters( const SpacecraftDescription& s )
{
    for ( std::size_t k = 0; k < s.thrusters.size(); ++k )
    {
        const ThrusterDescription& t = s.thrusters[k];
        const std::string at = std::format( "spacecraft.thrusters[{}]", k );
        if ( t.name.empty() )
        {
            return fail( at + ".name", "a thruster needs a name" );
        }
        if ( std::ranges::find( s.thrusters, t.name, &ThrusterDescription::name ) !=
             s.thrusters.begin() + static_cast< std::ptrdiff_t >( k ) )
        {
            return fail( at + ".name", std::format( "duplicate name '{}'", t.name ) );
        }
        if ( !positive( t.thrust ) )
        {
            return fail( at + ".thrust", "thrust must be positive" );
        }
        if ( !positive( t.specific_impulse ) )
        {
            return fail( at + ".specific_impulse", "specific_impulse must be positive" );
        }
    }
    return {};
}

// Spec 0027 (increment 1): one term's mass from the spacecraft, or its own. With the block a term gives no mass of its
// own; without it a term with a mass needs one.
template< class F >
std::expected< void, Error > spacecraft_term(
    F& f, const std::optional< SpacecraftDescription >& spacecraft, const std::string& at )
{
    if constexpr ( std::same_as< F, Thrust > )
    {
        if ( auto ok = spacecraft_thruster( f, spacecraft, at ); !ok )
        {
            return ok;
        }
    }
    if constexpr ( std::same_as< F, Drag > || std::same_as< F, SolarRadiationPressure > || std::same_as< F, Thrust > )
    {
        const std::string_view term = force_name( kind_of< F >() );
        if ( !spacecraft )
        {
            if ( f.mass == 0.0 )
            {
                return fail( at + ".mass", std::format( "{} needs a mass: the term's or the spacecraft's", term ) );
            }
            return {};
        }
        if ( f.mass != 0.0 )
        {
            return fail(
                at + ".mass",
                std::format( "{} gives a mass beside the spacecraft's: give it once, in spacecraft", term ) );
        }
        if ( !f.mass_parameter.empty() )
        {
            return fail(
                at + ".mass_parameter",
                std::format( "{} names a mass parameter beside the spacecraft: give it once, in spacecraft", term ) );
        }
        f.mass = spacecraft->mass;
        f.mass_parameter = spacecraft->mass_parameter;
    }
    return {};
}

// Spec 0027 (increment 1): the spacecraft's mass into each term with a mass, and the block cleared, so that the rest
// of the build, and the model's description, see the terms as a model without the block (the same data, bit for
// bit).
inline std::expected< void, Error > apply_spacecraft( ModelDescription& d )
{
    if ( d.spacecraft )
    {
        const SpacecraftDescription& s = *d.spacecraft;
        if ( !positive( s.mass ) )
        {
            return fail( "spacecraft.mass", "mass must be positive" );
        }
        if ( !s.mass_parameter.empty() &&
             std::ranges::find( d.parameters, s.mass_parameter, &ParameterDescription::name ) == d.parameters.end() )
        {
            return fail( "spacecraft.mass_parameter", std::format( "unknown parameter '{}'", s.mass_parameter ) );
        }
        if ( auto ok = check_thrusters( s ); !ok )
        {
            return ok;
        }
    }
    for ( std::size_t i = 0; i < d.dynamics.forces.size(); ++i )
    {
        const std::string at = std::format( "dynamics.forces[{}]", i );
        const auto applied =
            std::visit( [&]( auto& f ) { return spacecraft_term( f, d.spacecraft, at ); }, d.dynamics.forces[i] );
        if ( !applied )
        {
            return applied;
        }
    }
    d.spacecraft.reset();
    return {};
}

} // namespace detail::build_impl

// Spec 0007, "Build": validate, load the ephemerides, resolve names, the span and the chains, emit the terms in
// order. Errors name the entry in Error::path (`dynamics.forces[2].body`). A spacecraft block is first read into the
// terms (spec 0027), and the model's description is that form.
[[nodiscard]] std::expected< Model, Error > build( ModelDescription description, const BuildOptions& options );

// Spec 0032 section 11.3: a three-body model's bodies on their circles (its term's circles and epoch) by name: the
// primary, the secondary, the dynamics' centre (their barycentre) and the bicircular model's Sun.
struct CircularMotion
{
    std::string dynamics;
    CircularBodies bodies{};
    time_frames::Epoch< time_frames::TimeScale::TDB > epoch{}; // NOLINT(readability-redundant-member-init): designated
    std::string primary;
    std::string secondary;
    std::string center;
    std::string sun; // empty: the CR3BP

    // The body of that name on its circle; none where the model does not move it.
    [[nodiscard]] std::optional< CircularBody > which( std::string_view name ) const noexcept
    {
        if ( name == primary )
        {
            return CircularBody::Primary;
        }
        if ( name == secondary )
        {
            return CircularBody::Secondary;
        }
        if ( name == center )
        {
            return CircularBody::Barycentre;
        }
        if ( !sun.empty() && name == sun )
        {
            return CircularBody::Sun;
        }
        return std::nullopt;
    }

    // Why a body has no state in the model.
    [[nodiscard]] std::string refusal( std::string_view name ) const
    {
        return std::format(
            "the three-body dynamics {} moves {}, {}{}{} and {} alone, not {}", dynamics, primary, secondary,
            sun.empty() ? "" : ", ", sun, center, name );
    }
};

// The model's circles where it is a three-body model (its one three-body term), none otherwise.
[[nodiscard]] inline std::optional< CircularMotion > circular_motion( const Model& model )
{
    const ModelDescription& d = model.description();
    const auto f = std::ranges::find_if(
        d.dynamics.forces, []( const ForceDescription& x ) { return three_body( force_kind( x ) ); } );
    if ( f == d.dynamics.forces.end() )
    {
        return std::nullopt;
    }
    std::string primary;
    std::string secondary;
    std::string sun;
    if ( const auto* t = std::get_if< CircularThreeBody >( &*f ) )
    {
        primary = t->body;
        secondary = t->secondary;
    }
    if ( const auto* t = std::get_if< Bicircular >( &*f ) )
    {
        primary = t->body;
        secondary = t->secondary;
        sun = t->sun;
    }
    const ModelView view = model.view();
    const auto term = std::ranges::find_if( view.terms, []( const ForceTerm& t ) { return three_body( t.kind ); } );
    return CircularMotion{ .dynamics = d.dynamics.name,
                           .bodies = term->three_body,
                           .epoch = term->three_body_epoch,
                           .primary = std::move( primary ),
                           .secondary = std::move( secondary ),
                           .center = d.dynamics.center,
                           .sun = std::move( sun ) };
}

} // namespace lunorbit::dynamics
