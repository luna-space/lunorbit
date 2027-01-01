// SPDX-License-Identifier: MPL-2.0
// This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0. If a copy of the MPL was
// not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
#pragma once
// A set of loaded SPK kernels (spec 0002): file loading, segment table in load order, state queries.
// Tier H (ADR-0025): owns the images; immutable after loading, so concurrent const queries are safe
// (ADR-0007). Evaluation itself is the tier-K code in spk.hpp.

#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <fstream>
#include <memory>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "lunorbit/host/error.hpp"
#include "lunorbit/math/real.hpp"
#include "lunorbit/time_frames/daf.hpp"
#include "lunorbit/time_frames/epoch.hpp"
#include "lunorbit/time_frames/host/epoch_text.hpp"
#include "lunorbit/time_frames/spk.hpp"

namespace lunorbit::time_frames
{

// A binary kernel file's bytes (an SPK or a binary PCK), the errors in `component`.
[[nodiscard]] inline std::expected< std::vector< std::byte >, Error > read_kernel_file(
    const std::filesystem::path& path, const char* component )
{
    std::ifstream in{ path, std::ios::binary | std::ios::ate };
    if ( !in )
    {
        return std::unexpected{ Error{ .component = component, .message = "cannot open " + path.string() } };
    }
    const std::streamsize size{ in.tellg() };
    std::vector< std::byte > bytes( static_cast< std::size_t >( size ) ); // ( n ): n bytes
    in.seekg( 0 );
    if ( !in.read( reinterpret_cast< char* >( bytes.data() ), size ) ) // NOLINT(*-reinterpret-cast)
    {
        return std::unexpected{ Error{ .component = component, .message = "cannot read " + path.string() } };
    }
    return bytes;
}

class SpkKernels
{
public:
    // Loads a kernel file; later loads take precedence over earlier ones (SPICE rules, spec 0002).
    std::expected< void, Error > load_file( const std::filesystem::path& path )
    {
        auto bytes = read_kernel_file( path, component );
        if ( !bytes )
        {
            return std::unexpected{ bytes.error() };
        }
        return load_image( std::move( *bytes ), path.string() );
    }

    // Loads a kernel from memory (e.g. an uploaded or converted image).
    std::expected< void, Error > load_image( std::vector< std::byte > bytes, std::string name )
    {
        auto owned{ std::make_unique< std::vector< std::byte > >( std::move( bytes ) ) };
        const auto image{ DafImage::open( *owned ) };
        if ( !image )
        {
            return std::unexpected{ Error{ .component = component,
                                           .message = name + ": " + describe( image.error() ) } };
        }
        const auto count{ read_spk_segments( *image, {} ) };
        if ( !count )
        {
            return std::unexpected{ Error{ .component = component,
                                           .message = name + ": " + describe( count.error() ) } };
        }
        const auto index{ static_cast< std::uint16_t >( images_.size() ) };
        const std::size_t first{ table_.size() };
        table_.resize( first + *count );
        const auto read{ read_spk_segments( *image, std::span{ table_ }.subspan( first ), index ) };
        if ( !read )
        {
            table_.resize( first );
            return std::unexpected{ Error{ .component = component,
                                           .message = name + ": " + describe( read.error() ) } };
        }
        buffers_.push_back( std::move( owned ) );
        images_.push_back( *image );
        names_.push_back( std::move( name ) );
        return {};
    }

    // State of target relative to center at the TDB epoch t_ref + dt seconds (km, km/s).
    template< lunorbit::math::Real T >
    std::expected< SpkState< T >, Error > state(
        std::int32_t target, std::int32_t center, const Epoch< TimeScale::TDB >& t_ref, const T& dt ) const
    {
        const auto s{ spk_state( std::span{ images_ }, std::span{ table_ }, target, center, t_ref, dt ) };
        if ( !s )
        {
            return std::unexpected{ Error{ .component = component,
                                           .message = std::string{ describe( s.error() ) } + " for target " +
                                                      std::to_string( target ) + " w.r.t. " + std::to_string( center ) +
                                                      " at " + format_epoch( t_ref ) + " + " +
                                                      std::to_string( primal( dt ) ) + " s" } };
        }
        return *s;
    }

    [[nodiscard]] std::span< const SpkSegment > segments() const noexcept { return table_; }

    [[nodiscard]] std::span< const DafImage > images() const noexcept { return images_; }

    [[nodiscard]] const std::string& name( std::size_t image ) const { return names_[image]; }

private:
    static constexpr const char* component{ "time_frames.spk" };

    std::vector< std::unique_ptr< std::vector< std::byte > > > buffers_; // stable addresses for the views
    std::vector< DafImage > images_;
    std::vector< SpkSegment > table_;
    std::vector< std::string > names_;
};

} // namespace lunorbit::time_frames
