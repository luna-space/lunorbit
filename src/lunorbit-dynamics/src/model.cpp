// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/model.hpp.
#include "lunorbit/dynamics/host/model.hpp"

#include <memory>

#include "lunorbit/time_frames/host/text_kernel.hpp"

namespace lunorbit::dynamics
{

namespace detail::build_impl
{

namespace
{

[[nodiscard]] std::string_view model_name( AxesModel m ) noexcept
{
    switch ( m )
    {
    case AxesModel::Itrf:
        return "itrf";
    case AxesModel::Pa:
        return "pa";
    case AxesModel::Me:
        return "me";
    case AxesModel::Iau:
        return "iau";
    }
    return "?";
}

// A spherical_harmonics term's axes (itrf without its model).
[[nodiscard]] AxesModel field_axes( const ForceDescription& f )
{
    return fields( f ).model.value_or( AxesModel::Itrf );
}

} // namespace

std::expected< std::optional< BodyOrientation >, Error > load_center_axes(
    const ModelDescription& d, const BuildOptions& options, const SpanDescription& span, bool bounded )
{
    std::optional< std::size_t > first;
    for ( std::size_t i = 0; i < d.dynamics.forces.size(); ++i )
    {
        const ForceFields f = fields( d.dynamics.forces[i] );
        if ( !body_axes( f ) )
        {
            continue;
        }
        if ( !first )
        {
            first = i;
            continue;
        }
        const AxesModel before = field_axes( d.dynamics.forces[*first] );
        if ( field_axes( d.dynamics.forces[i] ) != before )
        {
            return fail(
                std::format( "dynamics.forces[{}].model", i ),
                std::format(
                    "the centre's fields turn with one model's axes: {}, where forces[{}] has {}",
                    model_name( field_axes( d.dynamics.forces[i] ) ), *first, model_name( before ) ) );
        }
    }
    if ( !first )
    {
        return std::optional< BodyOrientation >{};
    }
    const std::string at = std::format( "dynamics.forces[{}].model", *first );
    const AxesModel model = field_axes( d.dynamics.forces[*first] );
    time_frames::TextKernel constants;
    for ( std::size_t k = 0; k < d.constants.size(); ++k )
    {
        auto kernel = time_frames::read_text_kernel( resolve( d.constants[k], options ) );
        if ( !kernel )
        {
            return fail( std::format( "constants[{}]", k ), kernel.error().message );
        }
        for ( auto& [key, value] : kernel->values )
        {
            constants.values[key] = std::move( value );
        }
    }
    if ( model == AxesModel::Iau )
    {
        const BodyDescription& center = *std::ranges::find( d.bodies, d.dynamics.center, &BodyDescription::name );
        auto o = iau_body_orientation( center.name, center.naif_id, constants );
        if ( !o )
        {
            return fail( at, std::move( o.error() ) );
        }
        return std::optional< BodyOrientation >{ std::move( *o ) };
    }
    auto files = std::make_shared< time_frames::PckKernels >();
    for ( std::size_t k = 0; k < d.orientations.size(); ++k )
    {
        if ( auto ok = files->load_file( resolve( d.orientations[k], options ) ); !ok )
        {
            return fail( std::format( "orientations[{}]", k ), ok.error().message );
        }
    }
    auto o = pck_orientation( model, constants, files );
    if ( !o )
    {
        return fail( at, std::move( o.error() ) );
    }
    const time_frames::PckTable table = files->table();
    if ( bounded && ( !time_frames::pck_frame_rotation( table, o->frame, span.start, 0.0 ) ||
                      !time_frames::pck_frame_rotation( table, o->frame, span.end, 0.0 ) ) )
    {
        return fail(
            at, std::format(
                    "the orientation files do not cover the model's span: {} to {} (the binary PCK frame {})",
                    span.start, span.end, o->frame.pck ) );
    }
    return std::optional< BodyOrientation >{ std::move( *o ) };
}

} // namespace detail::build_impl

std::expected< Model, Error > build( ModelDescription description, const BuildOptions& options )
{
    using detail::build_impl::fail;
    if ( const auto applied = detail::build_impl::apply_spacecraft( description ); !applied )
    {
        return std::unexpected{ applied.error() };
    }
    const auto names = detail::build_impl::check( description );
    if ( !names )
    {
        return std::unexpected{ names.error() };
    }
    Model m;
    m.description_ = std::move( description );
    const ModelDescription& d = m.description_;

    for ( std::size_t i = 0; i < d.ephemerides.size(); ++i )
    {
        const std::filesystem::path& file = d.ephemerides[i];
        const bool relative = file.is_relative() && !options.base_directory.empty();
        if ( auto ok = m.kernels_.load_file( relative ? options.base_directory / file : file ); !ok )
        {
            return fail( std::format( "ephemerides[{}]", i ), ok.error().message );
        }
    }

    const BodyDescription& center = d.bodies[names->center];
    const auto pair_needs = detail::build_impl::pair_needs( d, *names );
    if ( !pair_needs )
    {
        return std::unexpected{ pair_needs.error() };
    }
    const std::vector< detail::build_impl::PairNeed >& needs = *pair_needs;

    if ( d.dynamics.span )
    {
        m.span_ = *d.dynamics.span;
    }
    else
    {
        const auto span = detail::build_impl::coverage_span( d, needs, center, m.kernels_.segments() );
        if ( !span )
        {
            return std::unexpected{ span.error() };
        }
        m.bounded_ = span->has_value();
        m.span_ = span->value_or( SpanDescription{} );
    }
    const double et0 = time_frames::spk_et( m.span_.start, 0.0 );
    const double et1 = time_frames::spk_et( m.span_.end, 0.0 );

    for ( const auto& need : needs )
    {
        const BodyDescription& body = d.bodies[need.body];
        const auto pair = time_frames::resolve_point_pair(
            m.kernels_.segments(), body.naif_id, center.naif_id, et0, et1, m.blocks_, m.links_ );
        if ( !pair )
        {
            return fail(
                need.path, std::format(
                               "no ephemeris for '{}' w.r.t. '{}' over the span: {}", body.name, center.name,
                               pair.error().message ) );
        }
        m.pairs_.push_back( *pair );
    }

    if ( auto ok = detail::build_impl::load_orientation( d, options, m.span_, m.earth_orientation_ ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    if ( auto ok = detail::build_impl::load_fields( d, options, m.span_, m.fields_ ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    for ( const GravityField& f : m.fields_ )
    {
        m.field_views_.push_back( f.view() );
    }
    auto axes = detail::build_impl::load_center_axes( d, options, m.span_, m.bounded_ );
    if ( !axes )
    {
        return std::unexpected{ axes.error() };
    }
    m.center_orientation_ = std::move( *axes );
    if ( auto ok = detail::build_impl::load_space_weather( d, options, m.span_, m.bounded_, m.space_weather_ ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    m.terms_ = detail::build_impl::terms( d, *names, needs );
    if ( auto ok = detail::build_impl::tide_field( m.fields_, m.terms_ ); !ok )
    {
        return std::unexpected{ ok.error() };
    }
    m.orientation_in_dynamics_ = detail::build_impl::needs_orientation( d );
    m.mark_terms();
    for ( const ParameterDescription& p : d.parameters )
    {
        m.nominal_.push_back( p.value );
    }
    return m;
}

} // namespace lunorbit::dynamics
