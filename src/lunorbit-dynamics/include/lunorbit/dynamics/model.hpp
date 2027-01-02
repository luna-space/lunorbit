// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// The evaluation plan of a model (spec 0007), tier K: flat arrays of force terms and point pairs, evaluated with
// one switch per term, no name lookups, no searches, no allocation. Built on the host by build() (host/model.hpp)
// or, on board and on the GPU, from static or device arrays.
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>

#include "lunorbit/config.hpp"
#include "lunorbit/dynamics/drag.hpp"
#include "lunorbit/dynamics/empirical.hpp"
#include "lunorbit/dynamics/gravity_field.hpp"
#include "lunorbit/dynamics/nrlmsise00.hpp"
#include "lunorbit/dynamics/slice_dynamics.hpp"
#include "lunorbit/dynamics/solid_tides.hpp"
#include "lunorbit/dynamics/space_weather.hpp"
#include "lunorbit/dynamics/srp.hpp"
#include "lunorbit/dynamics/three_body.hpp"
#include "lunorbit/dynamics/thrust.hpp"
#include "lunorbit/expected.hpp"
#include "lunorbit/math/eigen.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/axes.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/earth_orientation.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/pck.hpp"
#include "lunorbit/time_frames/spk_chain.hpp"

namespace lunorbit::dynamics
{

enum class ModelErrorKind : std::uint8_t
{
    Ok,
    OutOfSpan,        // the epoch is outside the model's span
    Ephemeris,        // an ephemeris evaluation failed (detail in ModelError::ephemeris)
    EarthOrientation, // the Earth orientation table does not cover the epoch (spec 0011)
    SpaceWeather,     // the space weather table does not cover the epoch (spec 0016)
    Orientation,      // the orientation files do not cover the epoch: the centre's axes (spec 0035)
};

// The error of a model's dynamics and of event functions on the same model (spec 0007, "Errors").
struct ModelError
{
    ModelErrorKind kind{ ModelErrorKind::Ok };
    time_frames::DafError ephemeris{ time_frames::DafError::Ok };
};

[[nodiscard]] LUNORBIT_HD constexpr const char* describe( const ModelError& e ) noexcept
{
    switch ( e.kind )
    {
    case ModelErrorKind::Ok:
        return "ok";
    case ModelErrorKind::OutOfSpan:
        return "epoch outside the model's span";
    case ModelErrorKind::Ephemeris:
        return describe( e.ephemeris );
    case ModelErrorKind::EarthOrientation:
        return "epoch outside the Earth orientation table";
    case ModelErrorKind::SpaceWeather:
        return "epoch outside the space weather table";
    case ModelErrorKind::Orientation:
        return "epoch outside the orientation files of the centre's axes";
    }
    return "unknown model error";
}

// The closed set of built-in force terms (spec 0007, "Force terms").
enum class ForceKind : std::uint8_t
{
    PointMass,              // -mu r / |r|^3 (spec 0001 eq. (2))
    ZonalJ2,                // spec 0001 eq. (3)
    ThirdBody,              // spec 0001 eq. (4); with indirect_oblateness the term ( mu_b / mu_c ) a_J2( s ) of eq. (1)
    SphericalHarmonics,     // the centre's field in its body-fixed axes, degrees 2 .. N (spec 0012)
    Drag,                   // the centre's atmosphere, co-rotating with ITRF (spec 0014 (2)-(6))
    SolarRadiationPressure, // cannonball with a conical shadow (spec 0014 (7)-(10))
    Empirical,              // constant radial, along-track and cross-track components (spec 0014 (13))
    SolidTides,             // the field of the solid Earth tides' coefficient changes (spec 0016)
    Thrust,                 // a thruster's thrust in RTN or ICRF, over the mass (spec 0027 (1))
    CR3BP,                  // the CR3BP's two bodies on circles about the centre, their barycentre (spec 0032 (2))
    Bicircular,             // the CR3BP's and the Sun on its circle (spec 0032 (3))
};

struct ForceTerm
{
    EarthField field{};           // PointMass: mu; ZonalJ2 and the indirect term: the central body's mu, radius, J2
    double mu{ 0.0 };             // ThirdBody: the body's gravitational parameter [km^3/s^2]
    std::int32_t pair{ -1 };      // ThirdBody: index of the point pair (body relative to the centre)
    std::int32_t gravity{ -1 };   // SphericalHarmonics: index of the field in ModelView::fields
    std::int32_t scale{ -1 };     // index of the parameter that multiplies the term; -1: none
    std::int32_t mass{ -1 };      // spec 0026: index of the parameter that is the spacecraft's mass; -1: none
    double reference_mass{ 0.0 }; // spec 0026: the mass the term's c A / m was built with [kg]
    DragData drag{};              // Drag: c_D A / m, the density model and the centre's shape
    SrpData srp{};                // SolarRadiationPressure: c_R A / m, the Sun and the occulters
    EmpiricalData empirical{};    // Empirical: the parameters of its components
    TideData tides{};             // SolidTides: the field, the tide-raising bodies, the steps
    ThrustData thrust{};          // Thrust: the components' parameters, the frame, the specific impulse
    CircularBodies three_body{};  // CR3BP and Bicircular: the circles (spec 0032 (1), (3))
    // CR3BP and Bicircular: t0, θ = 0 (explicit {} so that designated initialisers may omit it).
    time_frames::Epoch< time_frames::TimeScale::TDB > three_body_epoch{}; // NOLINT(readability-redundant-member-init)
    ForceKind kind{ ForceKind::PointMass };
    bool indirect_oblateness{ false };
};

// Largest number of point pairs one evaluation holds on the stack.
inline constexpr std::size_t max_point_pairs = 16;

// Spec 0035 (2): the centre's body-fixed axes, those of its fields. Itrf: the Earth's, from the Earth orientation table
// (spec 0011); Pck: a binary PCK's frame turned by a frame kernel's fixed rotation (the Moon's PA or ME, spec 0034
// (1), (2)); Iau: a body's IAU model (spec 0008).
enum class CenterAxes : std::uint8_t
{
    Itrf,
    Pck,
    Iau,
};

// NOLINTBEGIN(readability-redundant-member-init): explicit {} so that designated initialisers may omit members
struct CenterOrientation
{
    CenterAxes source{ CenterAxes::Itrf };
    time_frames::PckTable pck{};                       // Pck: the orientation files' segments
    time_frames::PckFrame frame{};                     // and the frame in them
    const time_frames::IauOrientation* iau{ nullptr }; // Iau (its owner beside the view)
};
// NOLINTEND(readability-redundant-member-init)

// The evaluation plan: views of the model's arrays (spec 0007, "Evaluation interface"). Explicit {} so that
// designated initialisers may omit members.
// NOLINTBEGIN(readability-redundant-member-init)
struct ModelView
{
    time_frames::ChainTable chains{};
    std::span< const time_frames::PointPair > pairs{};
    std::span< const ForceTerm > terms{};
    time_frames::Epoch< time_frames::TimeScale::TDB > start{};
    time_frames::Epoch< time_frames::TimeScale::TDB > end{};
    bool bounded{ true }; // false: no span check (a model without a span and without point pairs)
    std::span< const GravityFieldView > fields{};           // spherical-harmonic fields (spec 0012)
    time_frames::EarthOrientationTable earth_orientation{}; // ITRF -> ICRF (spec 0011); empty: none
    CenterOrientation center_axes{}; // the centre's axes where its fields are another body's than the Earth's
    bool rotation_rate{ false };     // the terms need the Earth's angular velocity (drag, spec 0014 (5))
    std::int32_t contact_term{ -1 }; // the SRP term whose occulters' contacts end steps (spec 0014); -1: none
    std::int32_t tide_term{ -1 };    // the solid-tides term (spec 0016); -1: none
    // NRLMSISE-00 (spec 0016): its coefficients and the space weather; the drag term that uses them (-1: none).
    nrlmsise00::Coefficients nrlmsise00{};
    SpaceWeatherTable space_weather{};
    std::int32_t atmosphere_term{ -1 };
    // Spec 0027 (3): the model's mass parameter (-1: none) and whether it has a thrust term, whose flow makes the mass
    // a line in time over each segment.
    std::int32_t mass_parameter{ -1 };
    bool thrust{ false };
};
// NOLINTEND(readability-redundant-member-init)

namespace detail::model_impl
{

// mu_b ( d / |d|^3 - s / |s|^3 ), d = s - r: eq. (4) without the indirect oblateness term.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > third_body_point_mass(
    const Vec3< T >& r, const Vec3< T >& s, double mu_b ) noexcept
{
    const Vec3< T > d = s - r;
    const T d2 = squared_norm( d );
    const T kd = 1.0 / ( d2 * sqrt( d2 ) );
    const T s2 = squared_norm( s );
    const T ks = 1.0 / ( s2 * sqrt( s2 ) );
    return mu_b * ( kd * d - ks * s );
}

// Spec 0014 (7)-(9): the Sun and the occulters from the point pairs (-1: the centre, at the origin), the shadow as
// the product of the occulters' factors.
template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > pair_or_centre(
    std::int32_t pair, const std::array< Vec3< T >, max_point_pairs >& s ) noexcept
{
    return pair < 0 ? Vec3< T >{ T{ 0.0 }, T{ 0.0 }, T{ 0.0 } } : s[static_cast< std::size_t >( pair )];
}

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3< T > srp_term(
    const SrpData& d, const Vec3< T >& r, const std::array< Vec3< T >, max_point_pairs >& s ) noexcept
{
    const Vec3< T > s_sun = pair_or_centre( d.source, s );
    const Vec3< T > u = s_sun - r;
    T nu{ 1.0 };
    for ( std::int32_t k = 0; k < d.occulter_count; ++k )
    {
        const Occulter& o = d.occulters[static_cast< std::size_t >( k )];
        nu = nu * shadow_factor( u, Vec3< T >{ pair_or_centre( o.pair, s ) - r }, d.source_radius, o.radius );
    }
    return srp_acceleration( r, s_sun, nu, d );
}

// The rotation from the centre's body-fixed axes to ICRF and its rate at the evaluation epoch, once per evaluation:
// ITRF (spec 0011) or another body's axes (spec 0035 (2)); the rate only when the time offset carries derivatives
// (epoch partials, spec 0012 (12)) or a term needs the Earth's angular velocity w = R_dot R^T (drag, spec 0014 (5)).
struct CenterRotation
{
    Mat3d r{ Mat3d::Identity() };
    Mat3d r_dot{ Mat3d::Zero() };
    Mat3d w{ Mat3d::Zero() };
};

template< math::Real T >
[[nodiscard]] LUNORBIT_HD Vec3d primal_vector( const Vec3< T >& r ) noexcept
{
    return Vec3d{ math::primal( r[0] ), math::primal( r[1] ), math::primal( r[2] ) };
}

[[nodiscard]] LUNORBIT_HD inline Vec3d transposed_product( const Mat3d& m, const Vec3d& x ) noexcept
{
    return time_frames::detail::axes_impl::product( Mat3d{ m.transpose() }, x );
}

// Spec 0012 (10)-(12): the field term in ICRF. For double states the field is evaluated as it is; for dual
// states (and dual time offsets) through the derivative boundary: the field and its gradient in double at the
// primal position, then a.d = ( R G Rt ) r.d + ( R_dot a_b + R G R_dot_t r ) dt.d. The recursion never runs in
// duals, so its cost does not depend on the number of columns. `years`: rate_years at the evaluation, for a field whose
// coefficients' rates are followed in time; their own acceleration is then a part of the epoch column too (14).
template< math::Real T, math::Real Dt >
[[nodiscard]] LUNORBIT_HD Vec3< T > field_term(
    const GravityFieldView& f, const CenterRotation& rot, const Vec3< T >& r, const Dt& dt,
    double years = 0.0 ) noexcept
{
    using time_frames::detail::axes_impl::product;
    if constexpr ( std::same_as< T, double > )
    {
        return product( rot.r, field_acceleration( f, transposed_product( rot.r, r ), years ) );
    }
    else
    {
        static_assert( std::same_as< math::PrimalOf< T >, double >, "first-order duals of double only" );
        const Vec3d r0 = primal_vector( r );
        const Vec3d rb = transposed_product( rot.r, r0 );
        const FieldAccelerationGradient ag = field_acceleration_gradient( f, rb, years );
        const Vec3d a = product( rot.r, ag.a );
        const Mat3d j = product( product( rot.r, ag.g ), Mat3d{ rot.r.transpose() } );
        Vec3< T > out;
        for ( int i = 0; i < 3; ++i )
        {
            T ai{ a[i] };
            for ( int k = 0; k < 3; ++k )
            {
                ai += j( i, k ) * ( r[k] - T{ r0[k] } );
            }
            out[i] = ai;
        }
        if constexpr ( !std::same_as< Dt, double > )
        {
            Vec3d rate =
                product( rot.r_dot, ag.a ) + product( product( rot.r, ag.g ), transposed_product( rot.r_dot, r0 ) );
            if ( f.rate_degree > 0 )
            {
                const double year = seconds_per_year; // nvcc: no reference to a namespace's constant
                rate += product( rot.r, ag.rate ) / year;
            }
            const T dt_part = T{ dt } - T{ math::primal( dt ) };
            for ( int i = 0; i < 3; ++i )
            {
                out[i] += rate[i] * dt_part;
            }
        }
        return out;
    }
}

// The solid tides of an evaluation (spec 0016): the field of the coefficient changes, and with a dual time offset the
// field of their rates (accelerations only), computed once before the terms.
struct TideState
{
    TideField values{};
    TideField rates{};
};

// The values of an evaluation that depend on its epoch only, computed once before the terms: the solid tides
// (null without a tide term) and NRLMSISE-00's inputs (with an NRLMSISE-00 drag term).
struct EpochState
{
    const TideState* tides{ nullptr };
    SpaceWeatherInputs atmosphere{};
    // The evaluation's reference epoch (spec 0032 (1)); explicit {} so that designated initialisers may omit it.
    time_frames::Epoch< time_frames::TimeScale::TDB > t_ref{}; // NOLINT(readability-redundant-member-init)
};

// Spec 0016 (9), (10): the tides' field in ICRF through spec 0012's derivative boundary, plus R a_b( rates ) dt.d.
template< math::Real T, math::Real Dt >
[[nodiscard]] LUNORBIT_HD Vec3< T > tide_term(
    const TideState* state, const CenterRotation& rot, const Vec3< T >& r, const Dt& dt ) noexcept
{
    if ( state == nullptr ) // not reached: a model with a tide term computes its state
    {
        return Vec3< T >{ T{ 0.0 }, T{ 0.0 }, T{ 0.0 } };
    }
    const TideState& tides = *state;
    Vec3< T > out = field_term( tides.values.view(), rot, r, dt );
    if constexpr ( !std::same_as< Dt, double > )
    {
        using time_frames::detail::axes_impl::product;
        const Vec3d rb = transposed_product( rot.r, primal_vector( r ) );
        const Vec3d rate = product( rot.r, field_acceleration( tides.rates.view(), rb ) );
        const T dt_part = T{ dt } - T{ math::primal( dt ) };
        for ( int i = 0; i < 3; ++i )
        {
            out[i] += rate[i] * dt_part;
        }
    }
    return out;
}

// Spec 0016 (11), (14): drag in NRLMSISE-00's atmosphere at the evaluation's inputs w. For double states the
// density as it is; for dual states through a derivative boundary: rho and its gradient g with respect to r_ITRF and
// the time, from one evaluation in a dual of four columns at the primal values, then
// rho.d = g^T R^T r.d + ( g^T R_dot^T r0 + rho_t ) dt.d (the UT1 seconds advance with dt).
template< math::Real T, math::Real Dt >
[[nodiscard]] LUNORBIT_HD Vec3< T > nrlmsise00_drag_term(
    const DragData& d, const ModelView& m, const SpaceWeatherInputs& w, const CenterRotation& rot, const Vec3< T >& r,
    const Vec3< T >& v, const Dt& dt ) noexcept
{
    using detail::drag_impl::rotated_back;
    if constexpr ( std::same_as< T, double > )
    {
        const T rho = nrlmsise00_density( m.nrlmsise00, w, rotated_back( rot.r, r ), w.seconds, d.shape, d.daily_ap );
        return drag_with_density( rho, r, v, rot.w, d );
    }
    else
    {
        static_assert( std::same_as< math::PrimalOf< T >, double >, "first-order duals of double only" );
        using D4 = math::Dual< double, math::Static< 4 > >;
        const Vec3d r0 = primal_vector( r );
        const Vec3d rb0 = rotated_back( rot.r, r0 ); // as the double evaluation
        const Vec3< D4 > rb4{ D4::variable( rb0[0], 0 ), D4::variable( rb0[1], 1 ), D4::variable( rb0[2], 2 ) };
        const D4 rho4 = nrlmsise00_density( m.nrlmsise00, w, rb4, D4::variable( w.seconds, 3 ), d.shape, d.daily_ap );
        const Vec3< T > rb = rotated_back( rot.r, r );
        T rho{ rho4.v };
        rho += rho4.d[0] * ( rb[0] - T{ rb0[0] } );
        rho += rho4.d[1] * ( rb[1] - T{ rb0[1] } );
        rho += rho4.d[2] * ( rb[2] - T{ rb0[2] } );
        if constexpr ( !std::same_as< Dt, double > )
        {
            const Vec3d rate = rotated_back( rot.r_dot, r0 );
            const double rho_t = rho4.d[3] + ( rho4.d[0] * rate[0] + rho4.d[1] * rate[1] + rho4.d[2] * rate[2] );
            rho += rho_t * ( T{ dt } - T{ math::primal( dt ) } );
        }
        return drag_with_density( rho, r, v, rot.w, d );
    }
}

// The term's acceleration without its parameter scale, at position r and velocity v; s: the point pairs; p: the
// parameters (the components of an empirical term); e: the evaluation's epoch values.
template< math::Real T, math::Real Dt, class Tp >
[[nodiscard]] LUNORBIT_HD Vec3< T > nominal_acceleration(
    const ForceTerm& term, const ModelView& m, const CenterRotation& rot, const EpochState& e, const Dt& dt,
    const Vec3< T >& r, const Vec3< T >& v, const std::array< Vec3< T >, max_point_pairs >& s,
    std::span< const Tp > p ) noexcept
{
    switch ( term.kind )
    {
    case ForceKind::PointMass:
        return point_mass_acceleration( r, term.field.mu );
    case ForceKind::ZonalJ2:
        return j2_acceleration( r, term.field );
    case ForceKind::SphericalHarmonics:
    {
        const GravityFieldView& field = m.fields[static_cast< std::size_t >( term.gravity )];
        return field_term( field, rot, r, dt, rate_years( field, e.t_ref, math::primal( dt ) ) );
    }
    case ForceKind::Drag:
        return term.drag.atmosphere == AtmosphereKind::Nrlmsise00
                   ? nrlmsise00_drag_term( term.drag, m, e.atmosphere, rot, r, v, dt )
                   : drag_acceleration( r, v, rot.r, rot.w, term.drag );
    case ForceKind::SolarRadiationPressure:
        return srp_term( term.srp, r, s );
    case ForceKind::Empirical:
        return empirical_acceleration( r, v, term.empirical, p );
    case ForceKind::SolidTides:
        return tide_term( e.tides, rot, r, dt );
    case ForceKind::Thrust:
        // Spec 0027 (1): F [kN] over the reference mass [kg], in km/s^2; term_acceleration puts the mass in.
        return ( 1.0 / term.reference_mass ) * thrust_force( r, v, term.thrust, p );
    case ForceKind::CR3BP:
    case ForceKind::Bicircular:
        // Spec 0032 (1) to (3): the seconds from the bodies' epoch, the dual offset carrying the epoch's partials.
        return three_body_acceleration(
            term.three_body, r, T{ ( e.t_ref - term.three_body_epoch ).to_seconds() } + T{ dt } );
    case ForceKind::ThirdBody:
        break;
    }
    const Vec3< T >& sb = s[static_cast< std::size_t >( term.pair )];
    return term.indirect_oblateness ? third_body_acceleration( r, sb, term.mu, term.field )
                                    : third_body_point_mass( r, sb, term.mu );
}

// p_k a_term, and for a term with a mass parameter ( m_ref / p_mass ) p_k a_term (spec 0026 (1)); 1.0 * a == a and
// m_ref / m_ref == 1.0 exactly, so a scale and a mass at their nominal values change nothing. `mass`: the state's
// mass (spec 0026 (2)), which every term with a mass acts on in place of a mass parameter; null: none.
template< math::Real T, math::Real Dt, class Tp >
[[nodiscard]] LUNORBIT_HD Vec3< T > term_acceleration(
    const ForceTerm& term, const ModelView& m, const CenterRotation& rot, const EpochState& e, const Dt& dt,
    const Vec3< T >& r, const Vec3< T >& v, const std::array< Vec3< T >, max_point_pairs >& s, std::span< const Tp > p,
    const T* mass = nullptr ) noexcept
{
    Vec3< T > a = nominal_acceleration( term, m, rot, e, dt, r, v, s, p );
    if ( term.scale >= 0 )
    {
        a = p[static_cast< std::size_t >( term.scale )] * a;
    }
    if ( mass != nullptr && term.reference_mass > 0.0 )
    {
        a = ( term.reference_mass / *mass ) * a;
    }
    else if ( term.mass >= 0 )
    {
        a = ( term.reference_mass / p[static_cast< std::size_t >( term.mass )] ) * a;
    }
    return a;
}

// Spec 0035 (2): the rows Q from ICRF to the centre's body axes at t_ref + dt, from the PCK frame or the IAU model.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< Mat3< Dt >, ModelError > body_rows(
    const CenterOrientation& o, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    if ( o.source == CenterAxes::Iau )
    {
        return time_frames::iau_rotation( *o.iau, t_ref, dt );
    }
    const auto q = time_frames::pck_frame_rotation( o.pck, o.frame, t_ref, dt );
    if ( !q )
    {
        return Unexpected{ ModelError{ .kind = ModelErrorKind::Orientation } };
    }
    return *q;
}

// Spec 0035 (1), (2): R = Q^T, its rate from a dual in the offset (spec 0034 34.1); the value parts of the dual rows
// are bitwise the double ones.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< CenterRotation, ModelError > body_rotation(
    const ModelView& m, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    CenterRotation rot;
    if constexpr ( std::same_as< Dt, double > )
    {
        if ( !m.rotation_rate )
        {
            const auto q = body_rows( m.center_axes, t_ref, dt );
            if ( !q )
            {
                return Unexpected{ q.error() };
            }
            rot.r = q->transpose();
            return rot;
        }
    }
    using D = math::Dual< double, math::Static< 1 > >;
    const auto q = body_rows( m.center_axes, t_ref, D::variable( math::primal( dt ), 0 ) );
    if ( !q )
    {
        return Unexpected{ q.error() };
    }
    for ( int i = 0; i < 3; ++i )
    {
        for ( int j = 0; j < 3; ++j )
        {
            rot.r( j, i ) = ( *q )( i, j ).v;
            rot.r_dot( j, i ) = ( *q )( i, j ).d[0];
        }
    }
    if ( m.rotation_rate )
    {
        rot.w = time_frames::detail::axes_impl::product( rot.r_dot, Mat3d{ rot.r.transpose() } );
    }
    return rot;
}

// The rotation of the evaluation: the centre's body axes (spec 0035), ITRF, or the identity without either.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< CenterRotation, ModelError > center_rotation(
    const ModelView& m, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    if ( m.center_axes.source != CenterAxes::Itrf )
    {
        return body_rotation( m, t_ref, dt );
    }
    CenterRotation rot;
    if ( m.earth_orientation.count == 0 )
    {
        return rot;
    }
    if constexpr ( std::same_as< Dt, double > )
    {
        if ( !m.rotation_rate )
        {
            const auto r = time_frames::icrf_from_itrf( m.earth_orientation, t_ref, dt );
            if ( !r )
            {
                return Unexpected{ ModelError{ .kind = ModelErrorKind::EarthOrientation } };
            }
            rot.r = *r;
            return rot;
        }
    }
    // The value parts of the dual rotation are bitwise those of the double one.
    const auto x = time_frames::itrf_to_icrf( m.earth_orientation, t_ref, math::primal( dt ) );
    if ( !x )
    {
        return Unexpected{ ModelError{ .kind = ModelErrorKind::EarthOrientation } };
    }
    rot.r = x->r;
    rot.r_dot = x->r_dot;
    if ( m.rotation_rate )
    {
        rot.w = time_frames::detail::axes_impl::product( x->r_dot, Mat3d{ x->r.transpose() } );
    }
    return rot;
}

} // namespace detail::model_impl

// Parameter values are plain doubles, or the scalar type of the state (duals with the same columns).
template< class Tp, class T >
concept ParameterScalar = std::same_as< Tp, double > || std::same_as< Tp, T >;

namespace detail::model_impl
{

// The positions of the point pairs at t_ref + dt, in Dt promoted to T, after the span check. The span check uses
// the ET formula of the pair blocks (spk_et), so an epoch inside the span always finds its blocks.
template< math::Real T, math::Real Dt >
    requires std::constructible_from< T, Dt >
[[nodiscard]] LUNORBIT_HD Expected< std::array< Vec3< T >, max_point_pairs >, ModelError > pair_positions(
    const ModelView& m, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    const double t = time_frames::spk_et( t_ref, primal( dt ) );
    const bool inside = t >= time_frames::spk_et( m.start, 0.0 ) && t <= time_frames::spk_et( m.end, 0.0 ); // NaN: no
    if ( m.bounded && !inside )
    {
        return Unexpected{ ModelError{ .kind = ModelErrorKind::OutOfSpan } };
    }
    std::array< Vec3< T >, max_point_pairs > s{};
    time_frames::SharedSegments< Dt > shared{};
    for ( std::size_t j = 0; j < m.pairs.size(); ++j )
    {
        const auto sj = time_frames::pair_position( m.chains, m.pairs[j], t_ref, dt, shared );
        if ( !sj )
        {
            return Unexpected{ ModelError{ .kind = ModelErrorKind::Ephemeris, .ephemeris = sj.error() } };
        }
        s[j] = Vec3< T >{ T{ ( *sj )[0] }, T{ ( *sj )[1] }, T{ ( *sj )[2] } };
    }
    return s;
}

// Spec 0016 (1)-(8) at the evaluation epoch, for a model with a tide term: the tide-raising bodies in ITRF and the
// Earth's rotation values, then the coefficient changes and their field; with a dual time offset, all of it in a
// first-order dual in time for the coefficients' rates (the bodies' velocities from the ephemeris, R_dot, the rates of
// the sidereal time and the Delaunay arguments). The value parts equal those of the double evaluation.
template< math::Real T, math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< TideState, ModelError > tide_state(
    const ModelView& m, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
    const std::array< Vec3< T >, max_point_pairs >& s, const CenterRotation& rot ) noexcept
{
    TideState out;
    const TideData& d = m.terms[static_cast< std::size_t >( m.tide_term )].tides;
    const auto fail = []( ModelErrorKind kind ) { return Unexpected{ ModelError{ .kind = kind } }; };
    if constexpr ( std::same_as< Dt, double > )
    {
        std::array< Vec3d, max_tide_bodies > bodies{};
        for ( std::int32_t j = 0; j < d.body_count; ++j )
        {
            const auto k = static_cast< std::size_t >( j );
            bodies[k] = transposed_product( rot.r, primal_vector( s[static_cast< std::size_t >( d.pairs[k] )] ) );
        }
        const auto earth = time_frames::sidereal_values( m.earth_orientation, t_ref, dt );
        if ( !earth )
        {
            return fail( ModelErrorKind::EarthOrientation );
        }
        const auto k = tide_coefficients< double >( d, bodies, *earth );
        out.values = tide_field( d, k.c, k.s, true );
    }
    else
    {
        using D = math::Dual< double, math::Static< 1 > >;
        const D t1 = D::variable( math::primal( dt ), 0 );
        const auto rotation = time_frames::icrf_from_itrf( m.earth_orientation, t_ref, t1 );
        const auto earth = time_frames::sidereal_values( m.earth_orientation, t_ref, t1 );
        if ( !rotation || !earth )
        {
            return fail( ModelErrorKind::EarthOrientation );
        }
        std::array< Vec3< D >, max_tide_bodies > bodies{};
        time_frames::SharedSegments< D > shared{};
        for ( std::int32_t j = 0; j < d.body_count; ++j )
        {
            const auto k = static_cast< std::size_t >( j );
            const auto sj = time_frames::pair_position(
                m.chains, m.pairs[static_cast< std::size_t >( d.pairs[k] )], t_ref, t1, shared );
            if ( !sj )
            {
                return Unexpected{ ModelError{ .kind = ModelErrorKind::Ephemeris, .ephemeris = sj.error() } };
            }
            for ( int i = 0; i < 3; ++i )
            {
                bodies[k][i] = ( *rotation )( 0, i ) * ( *sj )[0] + ( *rotation )( 1, i ) * ( *sj )[1] +
                               ( *rotation )( 2, i ) * ( *sj )[2];
            }
        }
        const auto k = tide_coefficients< D >( d, bodies, *earth );
        std::array< double, tide_coefficient_count > c{};
        std::array< double, tide_coefficient_count > sn{};
        std::array< double, tide_coefficient_count > c_rate{};
        std::array< double, tide_coefficient_count > s_rate{};
        for ( std::size_t i = 0; i < tide_coefficient_count; ++i )
        {
            c[i] = k.c[i].v;
            sn[i] = k.s[i].v;
            c_rate[i] = k.c[i].d[0];
            s_rate[i] = k.s[i].d[0];
        }
        out.values = tide_field( d, c, sn, true );
        out.rates = tide_field( d, c_rate, s_rate, false );
    }
    return out;
}

// Spec 0016 (12), (13): NRLMSISE-00's inputs at t_ref + dt: its UT1 day (from UT1 - TDB of the Earth orientation
// table) and the space weather there.
template< math::Real Dt >
[[nodiscard]] LUNORBIT_HD Expected< SpaceWeatherInputs, ModelError > atmosphere_inputs(
    const ModelView& m, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt ) noexcept
{
    const auto eo = time_frames::earth_orientation_values( m.earth_orientation, t_ref, math::primal( dt ) );
    if ( !eo )
    {
        return Unexpected{ ModelError{ .kind = ModelErrorKind::EarthOrientation } };
    }
    // UT1 seconds from 2000-01-01T00:00 UT1: the TDB seconds from 2000-01-01T00:00 TDB plus UT1 - TDB.
    constexpr double day = 86400.0;
    const time_frames::SplitSeconds u = t_ref.offset().split();
    double days = std::floor( u.whole / day );
    double seconds = ( u.whole - days * day ) + ( ( u.fraction + math::primal( dt ) ) + eo->ut1_minus_tdb );
    const double k = std::floor( seconds / day );
    days += k;
    seconds -= k * day;
    if ( seconds >= day ) // rounded up from just below a day
    {
        days += 1.0;
        seconds = 0.0;
    }
    const auto w = space_weather_inputs( m.space_weather, static_cast< std::int64_t >( days ), seconds );
    if ( !w )
    {
        return Unexpected{ ModelError{ .kind = ModelErrorKind::SpaceWeather } };
    }
    return *w;
}

} // namespace detail::model_impl

// Eqs. (2)-(4) of spec 0007 (with the velocity, spec 0014 (1)): the pair positions in Dt (promoted to T), then the
// terms in order.
template< math::Real T, math::Real Dt, class Tp >
    requires std::constructible_from< T, Dt > && ParameterScalar< Tp, T >
[[nodiscard]] LUNORBIT_HD Expected< Vec3< T >, ModelError > acceleration(
    const ModelView& m, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
    const Vec3< T >& r, const Vec3< T >& v, std::span< const Tp > p, const T* mass = nullptr ) noexcept
{
    const auto s = detail::model_impl::pair_positions< T >( m, t_ref, dt );
    if ( !s )
    {
        return Unexpected{ s.error() };
    }
    const auto rot = detail::model_impl::center_rotation( m, t_ref, dt );
    if ( !rot )
    {
        return Unexpected{ rot.error() };
    }
    detail::model_impl::EpochState e{ .t_ref = t_ref };
    if ( m.atmosphere_term >= 0 )
    {
        const auto w = detail::model_impl::atmosphere_inputs( m, t_ref, dt );
        if ( !w )
        {
            return Unexpected{ w.error() };
        }
        e.atmosphere = *w;
    }
    const auto sum = [&]()
    {
        Vec3< T > a = detail::model_impl::term_acceleration( m.terms[0], m, *rot, e, dt, r, v, *s, p, mass );
        for ( std::size_t i = 1; i < m.terms.size(); ++i )
        {
            a += detail::model_impl::term_acceleration( m.terms[i], m, *rot, e, dt, r, v, *s, p, mass );
        }
        return a;
    };
    if ( m.tide_term < 0 )
    {
        return sum(); // no tide state on models without tides
    }
    const auto tides = detail::model_impl::tide_state( m, t_ref, dt, *s, *rot );
    if ( !tides )
    {
        return Unexpected{ tides.error() };
    }
    e.tides = &*tides;
    return sum();
}

// The shadow contacts of the model's contact term (spec 0014, "Contacts"): for each occulter its outer and inner
// contact functions, then 1 (never zero) for the unused slots and for a model without contacts.
inline constexpr std::size_t max_contacts = 2 * max_occulters;

template< math::Real T, math::Real Dt >
    requires std::constructible_from< T, Dt >
[[nodiscard]] LUNORBIT_HD Expected< std::array< T, max_contacts >, ModelError > contact_values(
    const ModelView& m, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
    const Vec3< T >& r ) noexcept
{
    std::array< T, max_contacts > g{};
    for ( auto& gj : g )
    {
        gj = T{ 1.0 };
    }
    if ( m.contact_term < 0 )
    {
        return g;
    }
    const auto s = detail::model_impl::pair_positions< T >( m, t_ref, dt );
    if ( !s )
    {
        return Unexpected{ s.error() };
    }
    const SrpData& d = m.terms[static_cast< std::size_t >( m.contact_term )].srp;
    const Vec3< T > u = detail::model_impl::pair_or_centre( d.source, *s ) - r;
    for ( std::int32_t k = 0; k < d.occulter_count; ++k )
    {
        const Occulter& o = d.occulters[static_cast< std::size_t >( k )];
        const Contacts< T > c =
            contacts( u, Vec3< T >{ detail::model_impl::pair_or_centre( o.pair, *s ) - r }, d.source_radius, o.radius );
        const auto j = 2 * static_cast< std::size_t >( k );
        g[j] = c.outer;
        g[j + 1] = c.inner;
    }
    return g;
}

// Spec 0014 (9) to (11): the shadow factor nu at r of the model's contact term (its radiation pressure term with
// occulters), the product of its occulters' factors; 1 where the model has none. For the flights of a design with
// eclipses (spec 0028 (76)), whose contacts end the steps as the term's do.
template< math::Real T, math::Real Dt >
    requires std::constructible_from< T, Dt >
[[nodiscard]] LUNORBIT_HD Expected< T, ModelError > shadow_value(
    const ModelView& m, const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
    const Vec3< T >& r ) noexcept
{
    T nu{ 1.0 };
    if ( m.contact_term < 0 )
    {
        return nu;
    }
    const auto s = detail::model_impl::pair_positions< T >( m, t_ref, dt );
    if ( !s )
    {
        return Unexpected{ s.error() };
    }
    const SrpData& d = m.terms[static_cast< std::size_t >( m.contact_term )].srp;
    const Vec3< T > u = detail::model_impl::pair_or_centre( d.source, *s ) - r;
    for ( std::int32_t k = 0; k < d.occulter_count; ++k )
    {
        const Occulter& o = d.occulters[static_cast< std::size_t >( k )];
        nu = nu * shadow_factor(
                      u, Vec3< T >{ detail::model_impl::pair_or_centre( o.pair, *s ) - r }, d.source_radius, o.radius );
    }
    return nu;
}

// The mode of a model as a switched model: none, its switches (the shadow contacts) do not change f.
struct ContactMode
{
};

// A model as dynamics for the integrator (spec 0003 (8)): x = ( r, v ), x' = ( v, a ). The parameter values p
// (double, or duals for their derivatives) are captured. It is also a switched model (events.hpp) whose switching
// functions are the shadow contacts (spec 0014): f is continuous across them, so the mode never changes, and the
// integrators only end steps there (dop853_integrate_contacts).
template< class Tp = double >
struct ModelDynamics
{
    using Error = ModelError;
    using Mode = ContactMode;
    static constexpr std::size_t switch_count = max_contacts;
    static constexpr bool continuous_switches = true;

    ModelView model{};
    std::span< const Tp > p{}; // NOLINT(readability-redundant-member-init): designated initialisers omit it
    // Spec 0027 (3): the start of the segment the dynamics integrate, from which a model with a thrust term takes its
    // mass as m( t ) = p_mass + flow ( t - mass_start - mass_offset ); without mass_in_time the mass is the
    // parameter's.
    // NOLINTNEXTLINE(readability-redundant-member-init): designated initialisers omit it
    time_frames::Epoch< time_frames::TimeScale::TDB > mass_start{};
    // Spec 0027 revision 4: an epoch run's initial-epoch offset (value 0, its derivative the epoch's), by which the
    // segment's start moves with the arc's: an epoch partial keeps p_mass the mass at the start.
    // NOLINTNEXTLINE(readability-redundant-member-init): designated initialisers omit it
    Tp mass_offset{};
    bool mass_in_time{ false };
    // Spec 0032 section 6.4: the mass's rate [kg/s] where the thrust is outside the model (a trajectory's arc flown
    // with its law): with mass_in_time and `external_rate`, a model without a thrust term takes its mass as
    // m( t ) = p_mass + mass_rate ( t - mass_start - mass_offset ) too, so that its drag and radiation pressure see
    // the falling mass.
    double mass_rate{ 0.0 };
    bool external_rate{ false };

    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt > && ParameterScalar< Tp, T >
    [[nodiscard]] LUNORBIT_HD Expected< Vec< T, 6 >, ModelError > operator()(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
        const Vec< T, 6 >& x ) const noexcept
    {
        const Vec3< T > r{ x.template head< 3 >() };
        const Vec3< T > v{ x.template tail< 3 >() };
        // One initialisation, not an assignment: nvcc warns of an assignment's discarded [[nodiscard]] result.
        const Expected< Vec3< T >, ModelError > a = [&]() -> Expected< Vec3< T >, ModelError >
        {
            if ( mass_in_time && ( model.thrust || external_rate ) && model.mass_parameter >= 0 )
            {
                // Spec 0027 (3): the mass falls linearly over the segment; every term with a mass acts on it.
                const T elapsed = T{ ( t_ref - mass_start ).to_seconds() } + T{ dt } - T{ mass_offset };
                const T rate = model.thrust ? T{ model_flow( model, p ) } : T{ mass_rate };
                const T mass = T{ p[static_cast< std::size_t >( model.mass_parameter )] } + rate * elapsed;
                return acceleration( model, t_ref, dt, r, v, p, &mass );
            }
            return acceleration( model, t_ref, dt, r, v, p );
        }();
        if ( !a )
        {
            return Unexpected{ a.error() };
        }
        Vec< T, 6 > dx;
        dx.template head< 3 >() = x.template tail< 3 >();
        dx.template tail< 3 >() = *a;
        return dx;
    }

    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt > && ParameterScalar< Tp, T >
    [[nodiscard]] LUNORBIT_HD Expected< Vec< T, 6 >, ModelError > operator()(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt, const Vec< T, 6 >& x,
        const Mode& /*mode*/ ) const noexcept
    {
        return ( *this )( t_ref, dt, x );
    }

    [[nodiscard]] LUNORBIT_HD bool has_contacts() const noexcept { return model.contact_term >= 0; }

    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt >
    [[nodiscard]] LUNORBIT_HD Expected< std::array< T, switch_count >, ModelError > switching(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
        const Vec< T, 6 >& x ) const noexcept
    {
        return contact_values( model, t_ref, dt, Vec3< T >{ x.template head< 3 >() } );
    }

    // Spec 0028 (76): the shadow factor at the state x (1 without a contact term).
    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt >
    [[nodiscard]] LUNORBIT_HD Expected< T, ModelError > shadow(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
        const Vec< T, 6 >& x ) const noexcept
    {
        return shadow_value( model, t_ref, dt, Vec3< T >{ x.template head< 3 >() } );
    }

    [[nodiscard]] LUNORBIT_HD Mode next_mode( const Mode& m, std::size_t /*j*/, bool /*rising*/ ) const noexcept
    {
        return m;
    }
};

// Spec 0026 (2): a model as dynamics with the mass as the state's seventh component, x = ( r, v, m ),
// Spec 0027 (2): the model's mass flow, the sum over its thrust terms, from the parameters p [kg/s].
template< class Tp >
[[nodiscard]] LUNORBIT_HD Tp model_flow( const ModelView& m, std::span< const Tp > p ) noexcept
{
    Tp flow{ 0.0 };
    for ( const ForceTerm& term : m.terms )
    {
        if ( term.kind == ForceKind::Thrust )
        {
            flow += thrust_flow( term.thrust, p );
        }
    }
    return flow;
}

// x' = ( v, a( m ), flow ): every term with a mass acts on m (in place of a mass parameter). The mass flows under the
// thrust terms (spec 0027 (2)), plus `flow`, a constant rate [kg/s] for tests (0: none; spec 0026 revision 2). The
// shadow contacts switch as in ModelDynamics.
template< class Tp = double >
struct MassModelDynamics
{
    using Error = ModelError;
    using Mode = ContactMode;
    static constexpr std::size_t switch_count = max_contacts;
    static constexpr bool continuous_switches = true;

    ModelView model{};
    std::span< const Tp > p{}; // NOLINT(readability-redundant-member-init): designated initialisers omit it
    double flow{ 0.0 };        // dm / dt [kg/s]

    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt > && ParameterScalar< Tp, T >
    [[nodiscard]] LUNORBIT_HD Expected< Vec< T, 7 >, ModelError > operator()(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
        const Vec< T, 7 >& x ) const noexcept
    {
        const T mass = x[6];
        const auto a = acceleration(
            model, t_ref, dt, Vec3< T >{ x.template head< 3 >() }, Vec3< T >{ x.template segment< 3 >( 3 ) }, p,
            &mass );
        if ( !a )
        {
            return Unexpected{ a.error() };
        }
        Vec< T, 7 > dx;
        dx.template head< 3 >() = x.template segment< 3 >( 3 );
        dx.template segment< 3 >( 3 ) = *a;
        dx[6] = T{ flow } + T{ model_flow( model, p ) }; // spec 0027 (2)
        return dx;
    }

    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt > && ParameterScalar< Tp, T >
    [[nodiscard]] LUNORBIT_HD Expected< Vec< T, 7 >, ModelError > operator()(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt, const Vec< T, 7 >& x,
        const Mode& /*mode*/ ) const noexcept
    {
        return ( *this )( t_ref, dt, x );
    }

    [[nodiscard]] LUNORBIT_HD bool has_contacts() const noexcept { return model.contact_term >= 0; }

    template< math::Real T, math::Real Dt >
        requires std::constructible_from< T, Dt >
    [[nodiscard]] LUNORBIT_HD Expected< std::array< T, switch_count >, ModelError > switching(
        const time_frames::Epoch< time_frames::TimeScale::TDB >& t_ref, const Dt& dt,
        const Vec< T, 7 >& x ) const noexcept
    {
        return contact_values( model, t_ref, dt, Vec3< T >{ x.template head< 3 >() } );
    }

    [[nodiscard]] LUNORBIT_HD Mode next_mode( const Mode& m, std::size_t /*j*/, bool /*rising*/ ) const noexcept
    {
        return m;
    }
};

} // namespace lunorbit::dynamics
