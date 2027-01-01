// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
// Compiled once (ADR-0033): the definitions declared in lunorbit/dynamics/host/universe.hpp.
#include "lunorbit/dynamics/host/universe.hpp"

#include "lunorbit/dynamics/host/body_chain.hpp"

namespace lunorbit::dynamics
{

std::expected< UniverseDescription, std::vector< Error > > resolve_universe(
    UniverseDescription u, const std::filesystem::path& base_directory )
{
    namespace impl = detail::universe_impl;
    std::vector< Error > errors;
    const std::vector< impl::Kernel > kernels = impl::kernels( u, base_directory, errors );
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    std::vector< std::string > failed;
    for ( UniverseBody& b : u.bodies )
    {
        if ( !impl::resolve_body( b, kernels, errors ) )
        {
            failed.push_back( b.name );
        }
    }
    for ( const UniverseDynamics& d : u.dynamics )
    {
        impl::BodyCheck( u.bodies, failed, errors ).dynamics( d );
    }
    for ( const UniverseAxes& a : u.axes )
    {
        impl::check_axes( u, a, errors );
    }
    for ( const UniverseStation& s : u.stations )
    {
        impl::check_station( u, s, errors );
    }
    if ( errors.empty() )
    {
        const BodyOrientations orientations( u, base_directory );
        errors.insert( errors.end(), orientations.errors().begin(), orientations.errors().end() );
    }
    if ( !errors.empty() )
    {
        return std::unexpected{ std::move( errors ) };
    }
    return u;
}

namespace
{

// The axes' model where it is a body's orientation: pa, me or iau (not the Earth's itrf, not two bodies' axes).
[[nodiscard]] std::optional< AxesModel > body_model( const UniverseAxes& a )
{
    if ( a.type == AxesType::Rotating || !a.model || *a.model == AxesModel::Itrf )
    {
        return std::nullopt;
    }
    return a.model;
}

// The IAU model of the axes' body from the constants (spec 0008), or why there is none.
[[nodiscard]] std::expected< BodyOrientation, std::string > iau_of(
    const UniverseDescription& u, const UniverseAxes& a, const time_frames::TextKernel& constants )
{
    const auto b = std::ranges::find( u.bodies, a.body.name, &UniverseBody::name );
    const std::optional< std::int32_t > id = b != u.bodies.end() ? b->naif_id : std::nullopt;
    if ( !id )
    {
        return std::unexpected{ std::format( "{}'s NAIF id: the universe resolved gives it", a.body.name ) };
    }
    return iau_body_orientation( a.body.name, *id, constants );
}

} // namespace

BodyOrientations::BodyOrientations( const UniverseDescription& u, const std::filesystem::path& base_directory )
{
    namespace impl = detail::universe_impl;
    if ( std::ranges::none_of( u.axes, []( const UniverseAxes& a ) { return body_model( a ).has_value(); } ) )
    {
        return;
    }
    // The constants merged, a later kernel's value in place of an earlier one's.
    time_frames::TextKernel constants;
    for ( const impl::Kernel& k : impl::kernels( u, base_directory, errors_ ) )
    {
        for ( const auto& [key, value] : k.kernel.values )
        {
            constants.values[key] = value;
        }
    }
    // The orientation files, read once where pa or me is used.
    std::shared_ptr< const time_frames::PckKernels > files;
    if ( std::ranges::any_of(
             u.axes,
             []( const UniverseAxes& a ) { return body_model( a ).value_or( AxesModel::Iau ) != AxesModel::Iau; } ) )
    {
        auto loaded = std::make_shared< time_frames::PckKernels >();
        for ( std::size_t i = 0; i < u.orientations.size(); ++i )
        {
            const std::filesystem::path& written = u.orientations[i];
            const std::filesystem::path path =
                written.is_relative() && !base_directory.empty() ? base_directory / written : written;
            if ( auto r = loaded->load_file( path ); !r )
            {
                errors_.push_back(
                    impl::error( std::format( "orientations[{}]", i ), std::move( r.error().message ) ) );
            }
        }
        files = std::move( loaded );
    }
    for ( const UniverseAxes& a : u.axes )
    {
        const std::optional< AxesModel > model = body_model( a );
        if ( !model )
        {
            continue;
        }
        auto o = *model == AxesModel::Iau ? iau_of( u, a, constants ) : pck_orientation( *model, constants, files );
        Entry e{ .axes = a.name, .orientation = {}, .error = {} };
        if ( o )
        {
            e.orientation = std::move( *o );
        }
        else
        {
            e.error = std::move( o.error() );
            errors_.push_back( impl::error( "axes." + a.name + ".model", e.error ) );
        }
        entries_.push_back( std::move( e ) );
    }
}

std::expected< BodyOrientation, std::string > BodyOrientations::of( std::string_view axes ) const
{
    const auto e = std::ranges::find( entries_, axes, &Entry::axes );
    if ( e == entries_.end() )
    {
        return std::unexpected{ std::format(
            "the axes {} have no body's orientation (model pa, me or iau; the universe resolved)", axes ) };
    }
    if ( !e->error.empty() )
    {
        return std::unexpected{ e->error };
    }
    return e->orientation;
}

std::expected< ModelDescription, Error > model_description(
    const UniverseDescription& universe, std::string_view dynamics, std::optional< std::string_view > spacecraft,
    double mass )
{
    namespace impl = detail::universe_impl;
    const auto d = std::ranges::find( universe.dynamics, dynamics, &UniverseDynamics::name );
    if ( d == universe.dynamics.end() )
    {
        return std::unexpected{ impl::not_found( "dynamics", "dynamics", dynamics, universe.dynamics ) };
    }
    ModelDescription m{
        .ephemerides = universe.ephemerides,
        .parameters = d->parameters,
        .earth_orientation = universe.earth_orientation,
        .orientations = universe.orientations,
        .constants = universe.constants,
        .dynamics =
            DynamicsDescription{ .name = d->name, .center = d->center.name, .span = d->span, .forces = d->forces },
    };
    std::vector< std::string > used{ d->center.name };
    for ( const ForceDescription& f : d->forces )
    {
        for ( auto& named : impl::named_bodies( f ) )
        {
            used.push_back( std::move( named.first ) );
        }
    }
    // Spec 0032 section 11.2: a three-body dynamics' centre, the two bodies' barycentre, has their gm where no kernel
    // gives its own (the model's bodies all have one; the term does not read it).
    double center_gm = 0.0;
    if ( const ForceDescription* circles = impl::three_body_term( *d ) )
    {
        std::visit(
            [&]( const auto& f )
            {
                for ( const UniverseBody& b : universe.bodies )
                {
                    if ( b.name == f.body || b.name == impl::secondary_of( f ) )
                    {
                        center_gm += b.gm.value_or( 0.0 );
                    }
                }
            },
            *circles );
    }
    for ( const UniverseBody& b : universe.bodies )
    {
        if ( std::ranges::find( used, b.name ) != used.end() )
        {
            m.bodies.push_back(
                BodyDescription{ .name = b.name,
                                 .naif_id = b.naif_id.value_or( 0 ),
                                 .gm = b.gm.value_or( b.name == d->center.name ? center_gm : 0.0 ),
                                 .radius = b.radius.value_or( 0.0 ),
                                 .j2 = b.j2.value_or( 0.0 ),
                                 .shape = b.shape } );
        }
    }
    if ( spacecraft )
    {
        const auto s = std::ranges::find( universe.spacecraft, *spacecraft, &UniverseSpacecraft::name );
        if ( s == universe.spacecraft.end() )
        {
            return std::unexpected{ impl::not_found( "spacecraft", "spacecraft", *spacecraft, universe.spacecraft ) };
        }
        SpacecraftDescription craft{ .mass = mass };
        for ( const UniverseThruster& t : s->thrusters )
        {
            craft.thrusters.push_back(
                ThrusterDescription{
                    .name = t.name, .thrust = t.thrust.value, .specific_impulse = t.specific_impulse.value } );
        }
        m.spacecraft = std::move( craft );
    }
    return m;
}

std::expected< std::shared_ptr< const time_frames::SpkKernels >, Error > read_ephemerides(
    const UniverseDescription& universe, const std::filesystem::path& base_directory )
{
    namespace impl = detail::universe_impl;
    auto kernels = std::make_shared< time_frames::SpkKernels >();
    for ( std::size_t i = 0; i < universe.ephemerides.size(); ++i )
    {
        const std::filesystem::path& written = universe.ephemerides[i];
        const std::filesystem::path path =
            written.is_relative() && !base_directory.empty() ? base_directory / written : written;
        if ( auto r = kernels->load_file( path ); !r )
        {
            return std::unexpected{ impl::error( std::format( "ephemerides[{}]", i ), r.error().message ) };
        }
    }
    return kernels;
}

std::expected< std::vector< Vec6d >, Error > body_states(
    const UniverseDescription& universe, std::string_view body, std::string_view center,
    std::span< const time_frames::Epoch< time_frames::TimeScale::TDB > > epochs,
    const std::filesystem::path& base_directory, std::shared_ptr< const time_frames::SpkKernels > kernels )
{
    namespace impl = detail::universe_impl;
    const auto id = [&]( std::string_view name, const char* key ) -> std::expected< std::int32_t, Error >
    {
        const auto b = std::ranges::find( universe.bodies, name, &UniverseBody::name );
        if ( b == universe.bodies.end() )
        {
            return std::unexpected{ impl::not_found( "body", key, name, universe.bodies ) };
        }
        if ( !b->naif_id )
        {
            return std::unexpected{ impl::error(
                key, std::format( "{}'s NAIF id: the universe resolved gives it", name ) ) };
        }
        return *b->naif_id;
    };
    const auto target = id( body, "body" );
    if ( !target )
    {
        return std::unexpected{ target.error() };
    }
    const auto origin = id( center, "center" );
    if ( !origin )
    {
        return std::unexpected{ origin.error() };
    }
    if ( !kernels )
    {
        auto read = read_ephemerides( universe, base_directory );
        if ( !read )
        {
            return std::unexpected{ read.error() };
        }
        kernels = std::move( *read );
    }
    auto chain =
        BodyChain::resolve( std::move( kernels ), *target, *origin, std::string{ body }, std::string{ center } );
    if ( !chain )
    {
        return std::unexpected{ impl::error( "ephemerides", std::move( chain.error() ) ) };
    }
    std::vector< Vec6d > out;
    out.reserve( epochs.size() );
    for ( std::size_t k = 0; k < epochs.size(); ++k )
    {
        auto s = chain->state( epochs[k], 0.0 );
        if ( !s )
        {
            return std::unexpected{ impl::error( std::format( "epochs[{}]", k ), std::move( s.error() ) ) };
        }
        out.push_back( *s );
    }
    return out;
}

} // namespace lunorbit::dynamics
